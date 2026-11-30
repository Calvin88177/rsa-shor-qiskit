import math
import platform
from fractions import Fraction

import matplotlib.pyplot as plt
import numpy as np
import qiskit
import qiskit_aer
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import UnitaryGate
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, depolarizing_error, thermal_relaxation_error

SHOTS = 2048
SEED = 42
T_COUNT = 8  # Jumlah qubit register penghitung

print(f"Python     : {platform.python_version()}")
print(f"Qiskit     : {qiskit.__version__}")
print(f"Qiskit-Aer : {qiskit_aer.__version__}")
print(f"Shots/Seed : {SHOTS} / {SEED}\n")

# Compiled oracle buat yang pemetaan |y> menjadi |a^power * y mod 15>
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

# Compiled oracle buat yang pemetaan |y> menjadi |y + shift mod 6>
def c_amod21(a: int, power: int):
    base_shift = {2: 1, 4: 2, 8: 3}
    if a not in base_shift:
        raise ValueError("Gunakan a in {2, 4, 8} untuk oracle subruang N=21")

    shift = (base_shift[a] * power) % 6
    M = np.zeros((8, 8), dtype=complex)
    for k in range(6):
        M[(k + shift) % 6, k] = 1.0

    M[6, 6] = 1.0
    M[7, 7] = 1.0
    gate = UnitaryGate(M, label=f"{a}^{power} mod 21")
    return gate.control(1)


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


# Build circuit with QPE
def build_shor_circuit(N: int, a: int, t: int = T_COUNT) -> QuantumCircuit:
    if N == 15:
        n_work = 4
        qc = QuantumCircuit(t + n_work, t)
        qc.h(range(t))
        qc.x(t)
        for j in range(t):
            qc.append(c_amod15(a, 2**j), [j] + list(range(t, t + n_work)))

    elif N == 21:
        n_work = 3
        qc = QuantumCircuit(t + n_work, t)
        qc.h(range(t))
        for j in range(t):
            qc.append(c_amod21(a, 2**j), [j] + list(range(t, t + n_work)))

    else:
        raise ValueError("Hanya N=15 dan N=21 yang didukung.")

    qc.append(inverse_qft(t), range(t))
    qc.measure(range(t), range(t))
    return qc


# Simulation will have noise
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


# Menghitung entropi Shannon (dalam bit) dari distribusi pengukuran.
def shannon_entropy(counts: dict) -> float:
    total = sum(counts.values())
    probs = [c / total for c in counts.values() if c > 0]
    return -sum(p * math.log2(p) for p in probs)

# Menghitung peluang keberhasilan faktorisasi dan puncak akhir setelah measure
def analyze_counts(counts: dict, N: int, a: int, t: int = T_COUNT):
    total = sum(counts.values())
    success_shots = 0
    top_peaks = []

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

        if len(top_peaks) < 6:
            top_peaks.append((bitstring, dec, count, phase, frac, r, found_factors))

    return success_shots / total, shannon_entropy(counts), top_peaks


def run_simulation(qc: QuantumCircuit, noise_scale: float = 0.0):
    if noise_scale == 0.0:
        sim = AerSimulator(seed_simulator=SEED)
    else:
        sim = AerSimulator(
            noise_model=build_open_system_noise(noise_scale),
            seed_simulator=SEED,
        )
    t_qc = transpile(qc, sim, basis_gates=["u", "cx"], optimization_level=2, seed_transpiler=SEED)
    counts = sim.run(t_qc, shots=SHOTS).result().get_counts()
    return counts, t_qc


rsa_cases = [
    {"label": "RSA-1 (N=15)", "p": 3, "q": 5, "e": 3, "m": 8, "bases": [7, 4, 14]},
    {"label": "RSA-2 (N=21)", "p": 3, "q": 7, "e": 5, "m": 10, "bases": [2, 8, 4]},
]

saved_hist_data = {}

if __name__ == "__main__":
    for case in rsa_cases:
        p, q, e, m = case["p"], case["q"], case["e"], case["m"]
        N = p * q
        phi = (p - 1) * (q - 1)
        d = pow(e, -1, phi)
        c = pow(m, e, N)
        print(f"\n[{case['label']}] N={N}, phi(N)={phi}, e={e}, d={d} | m={m} -> c={c}")

        for a in case["bases"]:
            qc = build_shor_circuit(N, a, T_COUNT)
            counts_id, t_qc = run_simulation(qc, noise_scale=0.0)
            counts_ns, _ = run_simulation(qc, noise_scale=1.0)

            p_suc_id, ent_id, peaks_id = analyze_counts(counts_id, N, a, T_COUNT)
            p_suc_ns, ent_ns, _ = analyze_counts(counts_ns, N, a, T_COUNT)
            ops = dict(t_qc.count_ops())

            print(
                f"  Basis a={a:2d} | Kedalaman={t_qc.depth():4d} | CX={ops.get('cx', 0):4d} | "
                f"Sukses Ideal={p_suc_id*100:5.1f}% (H={ent_id:.2f} bit) | "
                f"Sukses Noise={p_suc_ns*100:5.1f}% (H={ent_ns:.2f} bit)"
            )

            # Found solution
            if (N == 15 and a == 7) or (N == 21 and a == 2):
                saved_hist_data[N] = (a, counts_id, counts_ns, peaks_id)
                if N == 15:
                    fig_circ = qc.draw(output="mpl", fold=-1)
                    fig_circ.savefig("figures/rangkaian_N15.pdf", bbox_inches="tight")
                    plt.close(fig_circ)

                print("    Puncak dominan (Ideal):")
                for bs, dec, cnt, ph, fr, r_cand, facs in peaks_id:
                    status = f"Faktor {facs}, dekripsi c={c} -> m={pow(c, d, N)}" if facs else "Tidak menghasilkan faktor"
                    print(f"      {bs} ({dec:3d}) | {cnt:4d} shots | fase={ph:.4f} | {str(fr):5s} | r={r_cand} | {status}")


    # Visualisasi model ideal vs noisy
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
    for ax, N in zip(axes, [15, 21]):
        a, c_id, c_ns, _ = saved_hist_data[N]
        x_vals = np.arange(2**T_COUNT)
        y_id = np.array([c_id.get(format(x, f"0{T_COUNT}b"), 0) / SHOTS for x in x_vals])
        y_ns = np.array([c_ns.get(format(x, f"0{T_COUNT}b"), 0) / SHOTS for x in x_vals])

        ax.plot(x_vals / (2**T_COUNT), y_id, label="Ideal (Tertutup)", color="#1f77b4", lw=1.6)
        ax.fill_between(x_vals / (2**T_COUNT), y_ns, alpha=0.45, color="#d62728", label="Dengan Noise ($T_1, T_2$ + Depol)")
        ax.set_title(f"Distribusi Fase QPE ($N={N}, a={a}$)")
        ax.set_xlabel(r"Estimasi Fase $\tilde{\theta} = \tilde{y}/2^8$")
        ax.set_ylabel("Probabilitas Pengukuran")
        ax.set_xlim(0, 1)
        ax.grid(alpha=0.3)
        ax.legend()

    plt.tight_layout()
    plt.savefig("figures/histogram_perbandingan.pdf", bbox_inches="tight")
    plt.close(fig)


    # Visualisasi dekoherensi model
    scales = [0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0]
    results_sweep = {15: {"suc": [], "ent": []}, 21: {"suc": [], "ent": []}}

    print("\nHasl Dekoherensi:")
    qc_15 = build_shor_circuit(15, 7, T_COUNT)
    qc_21 = build_shor_circuit(21, 2, T_COUNT)

    for sc in scales:
        c15, _ = run_simulation(qc_15, noise_scale=sc)
        c21, _ = run_simulation(qc_21, noise_scale=sc)
        s15, e15, _ = analyze_counts(c15, 15, 7, T_COUNT)
        s21, e21, _ = analyze_counts(c21, 21, 2, T_COUNT)
        results_sweep[15]["suc"].append(s15 * 100)
        results_sweep[15]["ent"].append(e15)
        results_sweep[21]["suc"].append(s21 * 100)
        results_sweep[21]["ent"].append(e21)
        print(f"  Scale={sc:4.2f} | N=15: Sukses={s15*100:5.1f}%, H={e15:.2f} | N=21: Sukses={s21*100:5.1f}%, H={e21:.2f}")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.3))

    ax1.plot(scales, results_sweep[15]["suc"], "o-", label="$N=15, a=7$ (Rangkaian Dangkal)", lw=2)
    ax1.plot(scales, results_sweep[21]["suc"], "s-", label="$N=21, a=2$ (Rangkaian Dalam)", lw=2)
    ax1.set_title("Degradasi Peluang Faktorisasi Akibat Dekoherensi")
    ax1.set_xlabel(r"Faktor Skala Laju Noise ($\gamma / \gamma_0$)")
    ax1.set_ylabel("Peluang Keberhasilan (%)")
    ax1.grid(alpha=0.3)
    ax1.legend()

    ax2.plot(scales, results_sweep[15]["ent"], "o-", label="$N=15, a=7$", lw=2)
    ax2.plot(scales, results_sweep[21]["ent"], "s-", label="$N=21, a=2$", lw=2)
    ax2.axhline(T_COUNT, color="gray", linestyle="--", label=f"Batas Maksimal Campuran ($H={T_COUNT}$ bit)")
    ax2.set_title("Peningkatan Entropi Shannon Distribusi Keluaran")
    ax2.set_xlabel(r"Faktor Skala Laju Noise ($\gamma / \gamma_0$)")
    ax2.set_ylabel("Entropi Shannon $H$ (bit)")
    ax2.grid(alpha=0.3)
    ax2.legend()

    plt.tight_layout()
    plt.savefig("figures/dekoherensi_sweep.pdf", bbox_inches="tight")
    plt.close(fig)