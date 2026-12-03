import json
import math
from fractions import Fraction

import numpy as np
from qiskit import QuantumCircuit
from qiskit_aer.noise import NoiseModel, depolarizing_error, thermal_relaxation_error

SHOTS = 2048
SEED = 42


# Memuat daftar sampel uji RSA dari berkas JSON eksternal
def load_rsa_samples(filepath: str = "rsa_samples.json") -> list:
    with open(filepath, "r", encoding="utf-8") as f:
        return json.load(f)


def inverse_qft(n: int) -> QuantumCircuit:
    qc = QuantumCircuit(n)
    for qubit in range(n // 2):
        qc.swap(qubit, n - qubit - 1)

    for j in range(n):
        for m in range(j):
            qc.cp(-math.pi / float(2 ** (j - m)), m, j)
        qc.h(j)

    qc.name = "QFT†"
    return qc


# Membangun model noise sistem kuantum terbuka (relaksasi termal T1/T2 + depolarisasi)
def build_open_system_noise(scale: float = 1.0) -> NoiseModel:
    noise_model = NoiseModel()
    if scale <= 0:
        return noise_model

    t1 = 100e3 / scale   # nanodetik
    t2 = 80e3 / scale    # nanodetik (memenuhi T2 <= 2*T1)
    t_1q = 50.0          # durasi gerbang 1-qubit (ns)
    t_2q = 300.0         # durasi gerbang 2-qubit CX (ns)
    p1 = min(0.0005 * scale, 0.25)
    p2 = min(0.005 * scale, 0.25)

    err_1q = thermal_relaxation_error(t1, t2, t_1q).compose(depolarizing_error(p1, 1))
    err_2q_tr = thermal_relaxation_error(t1, t2, t_2q).tensor(
        thermal_relaxation_error(t1, t2, t_2q)
    )
    err_2q = err_2q_tr.compose(depolarizing_error(p2, 2))

    noise_model.add_all_qubit_quantum_error(err_1q, ["u", "rz", "sx", "x"])
    noise_model.add_all_qubit_quantum_error(err_2q, ["cx"])
    return noise_model


# Menghitung peluang bit-flip efektif per langkah QPE dari jumlah gerbang transpiled
def compute_step_flip_prob(u_per_step: float, cx_per_step: float, noise_scale: float) -> float:
    if noise_scale <= 0.0:
        return 0.0
    t2 = 80e3 / noise_scale
    p1 = min(0.0005 * noise_scale, 0.25)
    p2 = min(0.005 * noise_scale, 0.25)
    t_step = u_per_step * 50.0 + cx_per_step * 300.0
    fid_step = ((1.0 - p1) ** u_per_step) * ((1.0 - p2) ** cx_per_step) * math.exp(-t_step / t2)
    return 0.5 * (1.0 - max(0.0, min(1.0, fid_step)))


# Menghitung entropi Shannon (dalam bit) dari distribusi pengukuran
def shannon_entropy(counts: dict) -> float:
    total = sum(counts.values())
    probs = [c / total for c in counts.values() if c > 0]
    return -sum(p * math.log2(p) for p in probs)


# Menghitung peluang keberhasilan faktorisasi dan puncak akhir setelah pengukuran
def analyze_counts(counts: dict, N: int, a: int, t: int):
    total = sum(counts.values())
    success_shots = 0
    top_peaks = []
    recovered_factors = None

    for bitstring, count in sorted(counts.items(), key=lambda x: -x[1]):
        dec = int(bitstring, 2)
        phase = dec / (2**t)
        frac = Fraction(phase).limit_denominator(N)
        r = frac.denominator
        found_factors = None

        if r > 0 and r % 2 == 0:
            x = pow(a, r // 2, N)
            if x != 1 and x != N - 1:
                f1 = math.gcd(x - 1, N)
                f2 = math.gcd(x + 1, N)
                if f1 not in (1, N) and f2 not in (1, N):
                    found_factors = tuple(sorted((f1, f2)))
                    success_shots += count
                    if recovered_factors is None:
                        recovered_factors = found_factors

        if len(top_peaks) < 6:
            top_peaks.append((bitstring, dec, count, phase, frac, r, found_factors))

    return success_shots / total, shannon_entropy(counts), top_peaks, recovered_factors


# Mesin evolusi QPE iteratif terpadu untuk ruang sub-siklik (Compiled) maupun ruang penuh (Uncompiled)
def simulate_batched_qpe(
    dim: int,
    init_state_idx: int,
    perm_tables: list,
    t: int,
    step_flip_prob: float = 0.0,
    run_seed: int = SEED,
    shots: int = SHOTS,
) -> dict:
    rng = np.random.default_rng(run_seed)
    counts = {}

    batch_size = 32 if dim > 50000 else (128 if dim > 2000 else shots)
    remaining = shots

    while remaining > 0:
        cur_b = min(batch_size, remaining)
        remaining -= cur_b

        state = np.zeros((cur_b, dim), dtype=np.complex128)
        state[:, init_state_idx] = 1.0
        phi_fb = np.zeros(cur_b, dtype=np.float64)
        measured_ints = np.zeros(cur_b, dtype=np.int64)

        for m in range(t):
            j = t - 1 - m
            idx = perm_tables[j]

            amp0 = state * (1.0 / math.sqrt(2.0))
            amp1 = np.zeros_like(amp0)
            amp1[:, idx] = amp0
            amp1 *= np.exp(1j * phi_fb)[:, None]

            new0 = (amp0 + amp1) * (1.0 / math.sqrt(2.0))
            new1 = (amp0 - amp1) * (1.0 / math.sqrt(2.0))

            p0 = np.clip(np.sum(np.abs(new0) ** 2, axis=1), 0.0, 1.0)
            if step_flip_prob > 0.0:
                p0 = (1.0 - 2.0 * step_flip_prob) * p0 + step_flip_prob

            bits = (rng.random(cur_b) >= p0).astype(np.int64)
            measured_ints |= bits << m

            choose0 = bits == 0
            if np.any(choose0):
                norm0 = np.sqrt(np.sum(np.abs(new0[choose0]) ** 2, axis=1, keepdims=True))
                state[choose0] = new0[choose0] / np.where(norm0 > 0, norm0, 1.0)
            choose1 = ~choose0
            if np.any(choose1):
                norm1 = np.sqrt(np.sum(np.abs(new1[choose1]) ** 2, axis=1, keepdims=True))
                state[choose1] = new1[choose1] / np.where(norm1 > 0, norm1, 1.0)

            phi_fb = (phi_fb / 2.0) - (math.pi / 2.0) * bits

        for val in measured_ints:
            bs = format(int(val), f"0{t}b")
            counts[bs] = counts.get(bs, 0) + 1

    return counts