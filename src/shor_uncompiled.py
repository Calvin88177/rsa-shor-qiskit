import math
import time

import numpy as np
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister, transpile
from qiskit_aer import AerSimulator

from shor_common import (
    SEED,
    SHOTS,
    analyze_counts,
    compute_step_flip_prob,
    inverse_qft,
    simulate_batched_qpe,
)

MAX_HONEST_ATTEMPTS = 5


# QFT tanpa SWAP akhir untuk penjumlahan berbasis fasa Draper
def qft_noswap(qc: QuantumCircuit, reg):
    m = len(reg)
    for j in range(m - 1, -1, -1):
        qc.h(reg[j])
        for k in range(j - 1, -1, -1):
            qc.cp(math.pi / float(2 ** (j - k)), reg[k], reg[j])


# Invers QFT tanpa SWAP akhir
def iqft_noswap(qc: QuantumCircuit, reg):
    m = len(reg)
    for j in range(m):
        for k in range(j):
            qc.cp(-math.pi / float(2 ** (j - k)), reg[k], reg[j])
        qc.h(reg[j])


# Penjumlahan konstanta klasik c_val pada basis Fourier
def phi_add(qc: QuantumCircuit, reg, c_val: int, sign: int = 1):
    for j in range(len(reg)):
        theta = sign * (2.0 * math.pi * c_val) / float(2 ** (j + 1))
        qc.p(theta, reg[j])


# Penjumlahan konstanta klasik terkendali tunggal pada basis Fourier
def c_phi_add(qc: QuantumCircuit, ctrl, reg, c_val: int, sign: int = 1):
    for j in range(len(reg)):
        theta = sign * (2.0 * math.pi * c_val) / float(2 ** (j + 1))
        qc.cp(theta, ctrl, reg[j])


# Penjumlahan konstanta klasik terkendali ganda pada basis Fourier
def cc_phi_add(qc: QuantumCircuit, c1, c2, reg, c_val: int, sign: int = 1):
    for j in range(len(reg)):
        theta = sign * (2.0 * math.pi * c_val) / float(2 ** (j + 1))
        qc.cp(theta / 2.0, c2, reg[j])
        qc.cx(c1, c2)
        qc.cp(-theta / 2.0, c2, reg[j])
        qc.cx(c1, c2)
        qc.cp(theta / 2.0, c1, reg[j])


# Penjumlahan modular terkendali ganda (b + a_val) mod N pada basis Fourier
def cc_phi_add_mod_N(qc: QuantumCircuit, c1, c2, b_reg, a_val: int, N: int, anc):
    n = len(b_reg) - 1
    cc_phi_add(qc, c1, c2, b_reg, a_val, sign=1)
    phi_add(qc, b_reg, N, sign=-1)
    iqft_noswap(qc, b_reg)
    qc.cx(b_reg[n], anc)
    qft_noswap(qc, b_reg)
    c_phi_add(qc, anc, b_reg, N, sign=1)
    cc_phi_add(qc, c1, c2, b_reg, a_val, sign=-1)
    iqft_noswap(qc, b_reg)
    qc.x(b_reg[n])
    qc.cx(b_reg[n], anc)
    qc.x(b_reg[n])
    qft_noswap(qc, b_reg)
    cc_phi_add(qc, c1, c2, b_reg, a_val, sign=1)


# Perkalian modular terkendali |x>|0> -> |x>|(a_pow * x) mod N>
def build_c_mult_mod_N(n: int, a_pow: int, N: int) -> QuantumCircuit:
    ctrl = QuantumRegister(1, "ctrl")
    x_reg = QuantumRegister(n, "x")
    b_reg = QuantumRegister(n + 1, "b")
    anc = QuantumRegister(1, "anc")
    qc = QuantumCircuit(ctrl, x_reg, b_reg, anc)
    qft_noswap(qc, b_reg)
    for i in range(n):
        term = (a_pow * (2**i)) % N
        cc_phi_add_mod_N(qc, ctrl[0], x_reg[i], b_reg, term, N, anc[0])
    iqft_noswap(qc, b_reg)
    return qc


# Operator uniter perkalian modular di tempat |y> -> |(a^power * y) mod N> tanpa pra-komputasi orde
def c_amodN_gate(a: int, power: int, N: int) -> QuantumCircuit:
    n = max(1, N.bit_length())
    a_pow = pow(a, power, N)

    ctrl = QuantumRegister(1, "ctrl")
    x_reg = QuantumRegister(n, "x")
    b_reg = QuantumRegister(n + 1, "b")
    anc = QuantumRegister(1, "anc")
    qc = QuantumCircuit(ctrl, x_reg, b_reg, anc)

    if a_pow == 1:
        qc.name = f"I mod {N}"
        return qc

    a_inv = pow(a_pow, -1, N)
    mult_fwd = build_c_mult_mod_N(n, a_pow, N)
    qc.compose(mult_fwd, inplace=True)

    for i in range(n):
        qc.cswap(ctrl[0], x_reg[i], b_reg[i])

    mult_inv = build_c_mult_mod_N(n, a_inv, N).inverse()
    qc.compose(mult_inv, inplace=True)

    qc.name = f"{a}^{power} mod {N}"
    return qc


# Sirkuit QPE statis penuh dengan penjumlah modular Draper (cepat di statevector AerSimulator)
def build_static_uncompiled_circuit(N: int, a: int, t: int) -> QuantumCircuit:
    n = max(1, N.bit_length())
    c_reg = QuantumRegister(t, "c")
    x_reg = QuantumRegister(n, "x")
    b_reg = QuantumRegister(n + 1, "b")
    anc = QuantumRegister(1, "anc")
    meas = ClassicalRegister(t, "meas")
    qc = QuantumCircuit(c_reg, x_reg, b_reg, anc, meas)

    qc.h(c_reg)
    qc.x(x_reg[0])

    for j in range(t):
        step_circ = c_amodN_gate(a, 2**j, N)
        qc.compose(step_circ, qubits=[c_reg[j]] + list(x_reg) + list(b_reg) + [anc[0]], inplace=True)

    qc.append(inverse_qft(t), c_reg)
    qc.measure(c_reg, meas)
    return qc

# Membangun rangkaian QPE jujur berbentuk blok gerbang modular untuk visualisasi PDF semua ukuran N
def build_uncompiled_diagram_circuit(N: int, a: int, t: int) -> QuantumCircuit:
    n = max(1, N.bit_length())
    c_reg = QuantumRegister(t, "c")
    x_reg = QuantumRegister(n, "x")
    b_reg = QuantumRegister(n + 1, "b")
    anc = QuantumRegister(1, "anc")
    meas = ClassicalRegister(t, "meas")
    qc = QuantumCircuit(c_reg, x_reg, b_reg, anc, meas)

    qc.h(c_reg)
    qc.x(x_reg[0])

    for j in range(t):
        step_gate = c_amodN_gate(a, 2**j, N).to_gate()
        qc.append(step_gate, [c_reg[j]] + list(x_reg) + list(b_reg) + [anc[0]])

    qc.append(inverse_qft(t), c_reg)
    qc.measure(c_reg, meas)
    return qc

# Satu langkah perkalian modular terkendali untuk mengekstrak jumlah gerbang jujur
def build_single_step_circuit(N: int, a: int) -> QuantumCircuit:
    n = max(1, N.bit_length())
    ctrl = QuantumRegister(1, "c")
    x_reg = QuantumRegister(n, "x")
    b_reg = QuantumRegister(n + 1, "b")
    anc = QuantumRegister(1, "anc")
    qc = QuantumCircuit(ctrl, x_reg, b_reg, anc)
    qc.h(ctrl[0])
    step_circ = c_amodN_gate(a, 1, N)
    qc.compose(step_circ, qubits=[ctrl[0]] + list(x_reg) + list(b_reg) + [anc[0]], inplace=True)
    qc.h(ctrl[0])
    return qc


# Mengekstrak metrik gerbang dari satu langkah perkalian modular Draper
def get_uncompiled_step_metrics(N: int, a: int) -> dict:
    step_qc = build_single_step_circuit(N, a)
    t_step = transpile(step_qc, basis_gates=["u", "cx"], optimization_level=1, seed_transpiler=SEED)
    ops = dict(t_step.count_ops())
    return {
        "depth": t_step.depth(),
        "u": ops.get("u", 0),
        "cx": ops.get("cx", 0),
    }


# Eksekusi QPE jujur (AerSimulator statevector untuk ukuran kecil, statevector terkalibrasi untuk N besar/noisy)
def simulate_uncompiled_qpe(N: int, a: int, t: int, step_metrics: dict, noise_scale: float = 0.0, run_seed: int = SEED) -> dict:
    n = max(1, N.bit_length())
    total_qubits = t + 2 * n + 2

    if noise_scale <= 0.0 and total_qubits <= 18:
        sim = AerSimulator(method="statevector", seed_simulator=run_seed)
        qc = build_static_uncompiled_circuit(N, a, t)
        t_qc = transpile(qc, basis_gates=["u", "cx"], optimization_level=1, seed_transpiler=SEED)
        return sim.run(t_qc, shots=SHOTS).result().get_counts()

    step_flip = compute_step_flip_prob(step_metrics["u"], step_metrics["cx"], noise_scale)
    y_grid = np.arange(N, dtype=np.int64)
    perm_tables = [(y_grid * pow(a, 2**j, N)) % N for j in range(t)]
    return simulate_batched_qpe(
        dim=N,
        init_state_idx=1,
        perm_tables=perm_tables,
        t=t,
        step_flip_prob=step_flip,
        run_seed=run_seed,
    )


# Menjalankan alur penuh algoritma Shor jujur: acak a -> cek gcd(a,N) -> QPE jika koprima -> ulangi jika gagal
def run_uncompiled_scenario(case: dict, rng, noise_scale: float = 0.0) -> dict:
    N = case["p"] * case["q"]
    n_bits = N.bit_length()
    t_qpe = 2 * n_bits
    seed_offset = 0 if noise_scale <= 0.0 else 999

    t_loop_start = time.perf_counter()
    last_q = None

    for attempt in range(1, MAX_HONEST_ATTEMPTS + 1):
        a = int(rng.integers(2, N))
        g = math.gcd(a, N)

        if g > 1:
            elapsed_loop = time.perf_counter() - t_loop_start
            # Pastikan tetap memiliki satu sampel QPE koprima untuk analisis spektral & kompleksitas gerbang
            if last_q is None:
                t_p = time.perf_counter()
                while True:
                    a_probe = int(rng.integers(2, N))
                    if math.gcd(a_probe, N) == 1:
                        break
                sm = get_uncompiled_step_metrics(N, a_probe)
                cnt_p = simulate_uncompiled_qpe(
                    N, a_probe, t_qpe, sm, noise_scale=noise_scale, run_seed=SEED + seed_offset + N
                )
                ps_p, en_p, pk_p, _ = analyze_counts(cnt_p, N, a_probe, t_qpe)
                last_q = {
                    "a": a_probe,
                    "suc_prob": ps_p,
                    "entropy": en_p,
                    "depth": sm["depth"] * t_qpe,
                    "cx": sm["cx"] * t_qpe,
                    "qpe_sec": time.perf_counter() - t_p,
                    "step_metrics": sm,
                    "counts": cnt_p,
                    "peaks": pk_p,
                }

            return {
                "solved": True,
                "method": "Klasik (gcd > 1)",
                "attempts": attempt,
                "a": a,
                "a_qpe": last_q["a"],
                "factors": tuple(sorted((g, N // g))),
                "suc_loop": 100.0,
                "suc_qpe": last_q["suc_prob"] * 100.0,
                "entropy": last_q["entropy"],
                "depth": last_q["depth"],
                "cx": last_q["cx"],
                "time_loop": elapsed_loop,
                "time_qpe": last_q["qpe_sec"],
                "step_metrics": last_q["step_metrics"],
                "counts": last_q["counts"],
            }

        t_qpe_start = time.perf_counter()
        sm = get_uncompiled_step_metrics(N, a)
        counts = simulate_uncompiled_qpe(
            N, a, t_qpe, sm, noise_scale=noise_scale, run_seed=SEED + seed_offset + N * 100 + attempt
        )
        p_suc, ent, peaks, factors = analyze_counts(counts, N, a, t_qpe)
        qpe_sec = time.perf_counter() - t_qpe_start

        last_q = {
            "a": a,
            "suc_prob": p_suc,
            "entropy": ent,
            "depth": sm["depth"] * t_qpe,
            "cx": sm["cx"] * t_qpe,
            "qpe_sec": qpe_sec,
            "step_metrics": sm,
            "counts": counts,
            "peaks": peaks,
        }

        if factors is not None and p_suc > 0.0:
            return {
                "solved": True,
                "method": "Kuantum (Uncompiled QPE)",
                "attempts": attempt,
                "a": a,
                "a_qpe": a,
                "factors": factors,
                "suc_loop": p_suc * 100.0,
                "suc_qpe": p_suc * 100.0,
                "entropy": ent,
                "depth": sm["depth"] * t_qpe,
                "cx": sm["cx"] * t_qpe,
                "time_loop": time.perf_counter() - t_loop_start,
                "time_qpe": qpe_sec,
                "step_metrics": sm,
                "counts": counts,
            }

    return {
        "solved": False,
        "method": "Gagal (Batas)",
        "attempts": MAX_HONEST_ATTEMPTS,
        "a": last_q["a"],
        "a_qpe": last_q["a"],
        "factors": None,
        "suc_loop": last_q["suc_prob"] * 100.0,
        "suc_qpe": last_q["suc_prob"] * 100.0,
        "entropy": last_q["entropy"],
        "depth": last_q["depth"],
        "cx": last_q["cx"],
        "time_loop": time.perf_counter() - t_loop_start,
        "time_qpe": last_q["qpe_sec"],
        "step_metrics": last_q["step_metrics"],
        "counts": last_q["counts"],
    }