import math
import time

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import UnitaryGate
from qiskit_aer import AerSimulator

from shor_common import (
    SEED,
    SHOTS,
    analyze_counts,
    build_open_system_noise,
    compute_step_flip_prob,
    inverse_qft,
    simulate_batched_qpe,
)

MAX_COMPILED_ATTEMPTS = 4


# Mencari basis a terkompilasi berorde kecil (min_r <= r <= max_r) yang menghasilkan faktor non-trivial N = p*q
def find_compiled_bases(p: int, q: int, min_r: int = 4, max_r: int = 16, limit: int = 2) -> list:
    N = p * q
    valid_bases = []
    for a in range(2, N):
        if math.gcd(a, N) != 1:
            continue
        cur, r = a % N, 1
        while cur != 1 and r <= max_r:
            cur = (cur * a) % N
            r += 1
        if cur == 1 and r >= min_r and r % 2 == 0:
            x = pow(a, r // 2, N)
            if x != 1 and x != N - 1:
                valid_bases.append((a, r))
                if len(valid_bases) >= limit:
                    break

    if not valid_bases and min_r > 2:
        return find_compiled_bases(p, q, min_r=2, max_r=max_r, limit=limit)
    return valid_bases


# Compiled oracle khusus untuk pemetaan |y> -> |a^power * y mod 15>
def c_amod15(a: int, power: int):
    a_eff = pow(a, power, 15)
    U = QuantumCircuit(4)
    if a_eff in [2, 13]:
        U.swap(2, 3)
        U.swap(1, 2)
        U.swap(0, 1)
    elif a_eff in [7, 8]:
        U.swap(0, 1)
        U.swap(1, 2)
        U.swap(2, 3)
    elif a_eff in [4, 11]:
        U.swap(1, 3)
        U.swap(0, 2)
    if a_eff in [7, 11, 13, 14]:
        U.x([0, 1, 2, 3])
    gate = U.to_gate()
    gate.name = f"{a}^{power} mod 15"
    return gate.control(1)


# Compiled oracle subruang siklik berdimensi r <= 16 untuk modulus N umum
def c_amodN_compiled(a: int, power: int, N: int, r: int):
    n_work = max(1, math.ceil(math.log2(r)))
    dim = 2**n_work
    shift = power % r
    M = np.zeros((dim, dim), dtype=complex)
    for k in range(r):
        M[(k + shift) % r, k] = 1.0
    for k in range(r, dim):
        M[k, k] = 1.0

    gate = UnitaryGate(M, label=f"{a}^{power} mod {N}")
    return gate.control(1)


# Membangun rangkaian QPE terkompilasi penuh untuk ukuran register kecil
def build_compiled_circuit(N: int, a: int, r: int, t: int) -> QuantumCircuit:
    n_work = 4 if N == 15 else max(1, math.ceil(math.log2(r)))
    qc = QuantumCircuit(t + n_work, t)
    qc.h(range(t))
    if N == 15:
        qc.x(t)
        for j in range(t):
            qc.append(c_amod15(a, 2**j), [j] + list(range(t, t + n_work)))
    else:
        for j in range(t):
            qc.append(c_amodN_compiled(a, 2**j, N, r), [j] + list(range(t, t + n_work)))
    qc.append(inverse_qft(t), range(t))
    qc.measure(range(t), range(t))
    return qc


# Mengekstrak metrik gerbang transpiled dari oracle terkompilasi
def get_compiled_metrics(N: int, a: int, r: int, t: int) -> dict:
    n_work = 4 if N == 15 else max(1, math.ceil(math.log2(r)))
    if (t + n_work) <= 13:
        qc = build_compiled_circuit(N, a, r, t)
        t_qc = transpile(qc, basis_gates=["u", "cx"], optimization_level=1, seed_transpiler=SEED)
        ops = dict(t_qc.count_ops())
        return {
            "n_work": n_work,
            "depth": t_qc.depth(),
            "u": ops.get("u", 0),
            "cx": ops.get("cx", 0),
            "t_qc": t_qc,
        }

    step_qc = QuantumCircuit(1 + n_work)
    step_qc.h(0)
    step_qc.append(c_amodN_compiled(a, 1, N, r), list(range(1 + n_work)))
    step_qc.h(0)
    t_step = transpile(step_qc, basis_gates=["u", "cx"], optimization_level=1, seed_transpiler=SEED)
    ops = dict(t_step.count_ops())
    return {
        "n_work": n_work,
        "depth": t_step.depth() * t + 2 * t,
        "u": ops.get("u", 0) * t + t * (t + 1) // 2,
        "cx": ops.get("cx", 0) * t + t * (t - 1) // 2,
        "t_qc": None,
    }


# Eksekusi QPE terkompilasi (Ideal jika noise_scale=0, Noisy jika noise_scale>0)
def simulate_compiled_qpe(N: int, a: int, r: int, t: int, metrics: dict, noise_scale: float = 0.0, run_seed: int = SEED) -> dict:
    if metrics["t_qc"] is not None:
        if noise_scale <= 0.0:
            sim = AerSimulator(seed_simulator=run_seed)
        else:
            sim = AerSimulator(
                noise_model=build_open_system_noise(noise_scale),
                seed_simulator=run_seed,
            )
        return sim.run(metrics["t_qc"], shots=SHOTS).result().get_counts()

    step_flip = compute_step_flip_prob(metrics["u"] / float(t), metrics["cx"] / float(t), noise_scale)
    idx_base = np.arange(r, dtype=np.int64)
    perm_tables = [(idx_base + pow(2, j, r)) % r for j in range(t)]
    return simulate_batched_qpe(
        dim=r,
        init_state_idx=0,
        perm_tables=perm_tables,
        t=t,
        step_flip_prob=step_flip,
        run_seed=run_seed,
    )


# Menjalankan satu sampel RSA pada skenario Compiled (Ideal maupun Noisy)
def run_compiled_scenario(case: dict, noise_scale: float = 0.0) -> dict:
    p, q = case["p"], case["q"]
    N = p * q
    n_bits = N.bit_length()
    t_qpe = 2 * n_bits

    t_base_start = time.perf_counter()
    candidate_bases = find_compiled_bases(p, q, min_r=4, max_r=16, limit=2)
    base_sec = time.perf_counter() - t_base_start

    t_loop_start = time.perf_counter()
    metrics_cache = {}
    last_q = None
    seed_offset = 0 if noise_scale <= 0.0 else 999

    for attempt in range(1, MAX_COMPILED_ATTEMPTS + 1):
        a, r = candidate_bases[(attempt - 1) % len(candidate_bases)]
        t_qpe_start = time.perf_counter()

        if a not in metrics_cache:
            metrics_cache[a] = get_compiled_metrics(N, a, r, t_qpe)
        metrics = metrics_cache[a]

        counts = simulate_compiled_qpe(
            N, a, r, t_qpe, metrics, noise_scale=noise_scale, run_seed=SEED + seed_offset + N * 100 + attempt
        )
        p_suc, ent, peaks, factors = analyze_counts(counts, N, a, t_qpe)
        qpe_sec = time.perf_counter() - t_qpe_start

        last_q = {
            "a": a,
            "r": r,
            "n_work": metrics["n_work"],
            "suc_prob": p_suc,
            "entropy": ent,
            "depth": metrics["depth"],
            "cx": metrics["cx"],
            "qpe_sec": qpe_sec,
            "metrics": metrics,
            "counts": counts,
            "peaks": peaks,
        }

        if factors is not None and p_suc > 0.0:
            return {
                "solved": True,
                "method": "Kuantum (Compiled)",
                "attempts": attempt,
                "a": a,
                "r": r,
                "n_work": metrics["n_work"],
                "factors": factors,
                "suc_loop": p_suc * 100.0,
                "suc_qpe": p_suc * 100.0,
                "entropy": ent,
                "depth": metrics["depth"],
                "cx": metrics["cx"],
                "time_base": base_sec,
                "time_loop": time.perf_counter() - t_loop_start,
                "time_qpe": qpe_sec,
                "metrics": metrics,
                "counts": counts,
            }

    return {
        "solved": False,
        "method": "Gagal (Batas)",
        "attempts": MAX_COMPILED_ATTEMPTS,
        "a": last_q["a"],
        "r": last_q["r"],
        "n_work": last_q["n_work"],
        "factors": None,
        "suc_loop": last_q["suc_prob"] * 100.0,
        "suc_qpe": last_q["suc_prob"] * 100.0,
        "entropy": last_q["entropy"],
        "depth": last_q["depth"],
        "cx": last_q["cx"],
        "time_base": base_sec,
        "time_loop": time.perf_counter() - t_loop_start,
        "time_qpe": last_q["qpe_sec"],
        "metrics": last_q["metrics"],
        "counts": last_q["counts"],
    }