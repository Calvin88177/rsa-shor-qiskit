import json
import os
import platform
import time

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

import qiskit
import qiskit_aer
from qiskit_aer import AerSimulator

from shor_common import SEED, SHOTS, analyze_counts, load_rsa_samples
from shor_compiled import build_compiled_circuit, run_compiled_scenario, simulate_compiled_qpe
from shor_uncompiled import build_uncompiled_diagram_circuit, run_uncompiled_scenario, simulate_uncompiled_qpe

os.makedirs("figures", exist_ok=True)
os.makedirs("results", exist_ok=True)

print("=== Eksekusi gabungan 4 skenario untuk algoritma Shor ===")
print(f"Python     : {platform.python_version()}")
print(f"Qiskit     : {qiskit.__version__}")
print(f"Qiskit-Aer : {qiskit_aer.__version__}")
print(f"Shots      : {SHOTS}")
print(f"Seed       : {SEED}\n")

if __name__ == "__main__":
    t_global_start = time.perf_counter()
    rsa_cases = load_rsa_samples("rsa_samples.json")

    rng_uncompiled_ideal = np.random.default_rng(SEED)
    rng_uncompiled_noisy = np.random.default_rng(SEED + 999)

    results_ci = []  # Compiled Ideal
    results_cn = []  # Compiled Noisy
    results_hi = []  # Uncompiled Ideal
    results_hn = []  # Uncompiled Noisy

    for idx_case, case in enumerate(rsa_cases):
        N = case.get("N", case["p"] * case["q"])
        n_bits = N.bit_length()
        t_qpe = 2 * n_bits
        safe_label = case["label"].replace(" ", "_")

        r_ci = run_compiled_scenario(case, noise_scale=0.0)
        r_cn = run_compiled_scenario(case, noise_scale=1.0)
        r_hi = run_uncompiled_scenario(case, rng_uncompiled_ideal, noise_scale=0.0)
        r_hn = run_uncompiled_scenario(case, rng_uncompiled_noisy, noise_scale=1.0)

        for rec in (r_ci, r_cn, r_hi, r_hn):
            rec["idx"] = idx_case + 1
            rec["label"] = case["label"]
            rec["N"] = N
            rec["n_bits"] = n_bits
            rec["t"] = t_qpe

        results_ci.append(r_ci)
        results_cn.append(r_cn)
        results_hi.append(r_hi)
        results_hn.append(r_hn)

        print(
            f"[{case['label']}] N={N} ({n_bits}b) | "
            f"CI: {r_ci['suc_loop']:5.1f}% ({r_ci['time_loop']:.4f}s) | "
            f"CN: {r_cn['suc_loop']:5.1f}% ({r_cn['time_loop']:.4f}s) | "
            f"HI: {r_hi['suc_loop']:5.1f}% ({r_hi['time_loop']:.4f}s) | "
            f"HN: {r_hn['suc_loop']:5.1f}% ({r_hn['time_loop']:.4f}s)"
        )

        # Simpan diagram rangkaian untuk seluruh sampel berdasarkan label (Compiled vs Uncompiled)
        fig_c = build_compiled_circuit(N, r_ci["a"], r_ci["r"], t_qpe).draw(output="mpl", fold=60)
        fig_c.savefig(f"figures/rangkaian_{safe_label}_compiled.pdf", bbox_inches="tight")
        plt.close(fig_c)

        fig_h = build_uncompiled_diagram_circuit(N, r_hi["a_qpe"], t_qpe).draw(output="mpl", fold=60)
        fig_h.savefig(f"figures/rangkaian_{safe_label}_uncompiled.pdf", bbox_inches="tight")
        plt.close(fig_h)

    # Cetak ringkasan waktu eksekusi 4 skenario
    print("\n" + "=" * 108)
    print("Ringkasan waktu eksekusi dan laju penambahan gerbang CX")
    print("=" * 108)
    print(
        f"{'Sampel':<18} | {'N':>8} | {'CX Comp':>7} | {'CX Hon':>7} | "
        f"{'Comp Ideal(s)':>13} | {'Comp Noisy(s)':>13} | {'Hon Ideal(s)':>12} | {'Hon Noisy(s)':>12}"
    )
    print("-" * 108)
    for ci, cn, hi, hn in zip(results_ci, results_cn, results_hi, results_hn):
        print(
            f"{ci['label']:<18} | {ci['N']:>8d} | {ci['cx']:>7d} | {hi['cx']:>7d} | "
            f"{ci['time_loop']:>13.4f} | {cn['time_loop']:>13.4f} | "
            f"{hi['time_loop']:>12.4f} | {hn['time_loop']:>12.4f}"
        )
    print("-" * 108)
    print(
        f"Total Waktu -> Compiled Ideal: {sum(r['time_loop'] for r in results_ci):.3f}s | "
        f"Compiled Noisy: {sum(r['time_loop'] for r in results_cn):.3f}s | "
        f"Uncompiled Ideal: {sum(r['time_loop'] for r in results_hi):.3f}s | "
        f"Uncompiled Noisy: {sum(r['time_loop'] for r in results_hn):.3f}s"
    )

    # -------------------------------------------------------------------------
    # Statistik 1: Distribusi fase dan peluang keberhasilan
    # -------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.0))
    n_bins = 64
    centers = (np.arange(n_bins) + 0.5) / n_bins

    def aggregate_phase_hist(res_list):
        hist = np.zeros(n_bins, dtype=np.float64)
        for r in res_list:
            denom = float(2 ** r["t"])
            for bs, cnt in r["counts"].items():
                ph = int(bs, 2) / denom
                hist[min(n_bins - 1, int(ph * n_bins))] += cnt / SHOTS
        return hist / len(res_list)

    ax1.plot(centers, aggregate_phase_hist(results_ci), color="#1f77b4", lw=1.9, label="Compiled Ideal")
    ax1.plot(centers, aggregate_phase_hist(results_cn), "--", color="#ff7f0e", lw=1.7, label="Compiled Noisy")
    ax1.plot(centers, aggregate_phase_hist(results_hi), color="#2ca02c", lw=1.8, label="Uncompiled Ideal")
    ax1.fill_between(
        centers, aggregate_phase_hist(results_hn), color="#d62728", alpha=0.35, label="Uncompiled Noisy"
    )
    ax1.set_title("Perbandingan Distribusi Fase QPE Teragregasi (4 Skenario)")
    ax1.set_xlabel(r"Estimasi Fase Ternormalisasi $\tilde{\theta} = \tilde{y}/2^t$")
    ax1.set_ylabel("Probabilitas Rata-Rata per Kanal")
    ax1.set_xlim(0, 1)
    ax1.grid(alpha=0.3)
    ax1.legend()

    s_ids = [r["idx"] for r in results_ci]
    ax2.plot(s_ids, [r["suc_qpe"] for r in results_ci], "o-", color="#1f77b4", lw=1.6, label="Compiled Ideal (QPE)")
    ax2.plot(s_ids, [r["suc_qpe"] for r in results_cn], "s--", color="#ff7f0e", lw=1.6, label="Compiled Noisy (QPE)")
    ax2.plot(s_ids, [r["suc_qpe"] for r in results_hi], "^-", color="#2ca02c", lw=1.6, label="Uncompiled Ideal (QPE)")
    ax2.plot(s_ids, [r["suc_qpe"] for r in results_hn], "x:", color="#d62728", lw=1.8, label="Uncompiled Noisy (QPE)")
    ax2.set_title("Peluang Keberhasilan Kuantum QPE per Sampel (4 Skenario)")
    ax2.set_xlabel("Indeks Sampel RSA (RSA-1 s.d. RSA-27)")
    ax2.set_ylabel("Peluang Keberhasilan Shot QPE (%)")
    ax2.set_xticks(s_ids[::2])
    ax2.set_ylim(-5, 105)
    ax2.grid(alpha=0.3)
    ax2.legend()

    plt.tight_layout()
    plt.savefig("figures/statistik_distribusi_sukses.pdf", bbox_inches="tight")
    plt.close(fig)

    # -------------------------------------------------------------------------
    # Statistik 2: Waktu eksekusi dan laju pertumbuhan jumlah gerbang CX
    # -------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.0))

    ax1.plot(s_ids, [r["time_loop"] for r in results_ci], "o-", color="#1f77b4", lw=1.6, label="Compiled Ideal")
    ax1.plot(s_ids, [r["time_loop"] for r in results_cn], "s--", color="#ff7f0e", lw=1.6, label="Compiled Noisy")
    ax1.plot(s_ids, [r["time_loop"] for r in results_hi], "^-", color="#2ca02c", lw=1.6, label="Uncompiled Ideal")
    ax1.plot(s_ids, [r["time_loop"] for r in results_hn], "d:", color="#d62728", lw=1.7, label="Uncompiled Noisy")
    ax1.set_yscale("log")
    ax1.set_title("Perbandingan Waktu Eksekusi per Sampel (4 Skenario)")
    ax1.set_xlabel("Indeks Sampel RSA (RSA-1 s.d. RSA-27)")
    ax1.set_ylabel("Waktu Eksekusi Loop (detik, skala log)")
    ax1.set_xticks(s_ids[::2])
    ax1.grid(True, which="both", alpha=0.3)
    ax1.legend()

    bits = [r["n_bits"] for r in results_ci]
    ax2_twin = ax2.twinx()
    l1 = ax2.plot(bits, [r["time_qpe"] for r in results_ci], "o-", color="#1f77b4", lw=1.6, label="Waktu QPE Compiled (s)")
    l2 = ax2.plot(bits, [r["time_qpe"] for r in results_hi], "^-", color="#2ca02c", lw=1.6, label="Waktu QPE Uncompiled (s)")
    l3 = ax2_twin.plot(bits, [r["cx"] for r in results_ci], "s--", color="#9467bd", lw=1.5, label="Gerbang CX Compiled")
    l4 = ax2_twin.plot(bits, [r["cx"] for r in results_hi], "d--", color="#8c564b", lw=1.5, label="Gerbang CX Uncompiled")
    ax2.set_yscale("log")
    ax2_twin.set_yscale("log")
    ax2.set_title("Penskalaan Waktu QPE & Gerbang CX terhadap Ukuran Bit $N$")
    ax2.set_xlabel(r"Panjang Bit Modulus $n = \lceil \log_2 N \rceil$ (bit)")
    ax2.set_ylabel("Waktu 1x Simulasi QPE (detik, skala log)")
    ax2_twin.set_ylabel("Jumlah Gerbang CX (skala log)")
    ax2.grid(True, which="both", alpha=0.3)
    lines = l1 + l2 + l3 + l4
    ax2.legend(lines, [l.get_label() for l in lines], loc="upper left", fontsize=8.5)

    plt.tight_layout()
    plt.savefig("figures/statistik_waktu_kompleksitas.pdf", bbox_inches="tight")
    plt.close(fig)

    # -------------------------------------------------------------------------
    # Statistik 3: Statistik Dekoherensi (Compiled VS Honest mulai dari ideal = 0)
    # -------------------------------------------------------------------------
    scales = [0.0, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 4.0]
    comp_suc = np.zeros((len(rsa_cases), len(scales)), dtype=np.float64)
    comp_ent = np.zeros((len(rsa_cases), len(scales)), dtype=np.float64)
    hon_suc = np.zeros((len(rsa_cases), len(scales)), dtype=np.float64)
    hon_ent = np.zeros((len(rsa_cases), len(scales)), dtype=np.float64)

    print("\nMenjalankan Sapuan Dekoherensi Gabungan (Compiled vs Uncompiled, 27 Sampel)...")
    for s_idx, sc in enumerate(scales):
        for r_idx in range(len(rsa_cases)):
            rc = results_cn[r_idx]
            rh = results_hn[r_idx]

            if sc == 0.0:
                comp_suc[r_idx, s_idx] = results_ci[r_idx]["suc_qpe"]
                comp_ent[r_idx, s_idx] = results_ci[r_idx]["entropy"] / rc["t"]
                hon_suc[r_idx, s_idx] = results_hi[r_idx]["suc_qpe"]
                hon_ent[r_idx, s_idx] = results_hi[r_idx]["entropy"] / rh["t"]
            elif sc == 1.0:
                comp_suc[r_idx, s_idx] = rc["suc_qpe"]
                comp_ent[r_idx, s_idx] = rc["entropy"] / rc["t"]
                hon_suc[r_idx, s_idx] = rh["suc_qpe"]
                hon_ent[r_idx, s_idx] = rh["entropy"] / rh["t"]
            else:
                cnt_c = simulate_compiled_qpe(
                    rc["N"], rc["a"], rc["r"], rc["t"], rc["metrics"], noise_scale=sc, run_seed=SEED + rc["N"] + int(sc * 1000)
                )
                psc, enc, _, _ = analyze_counts(cnt_c, rc["N"], rc["a"], rc["t"])
                comp_suc[r_idx, s_idx] = psc * 100.0
                comp_ent[r_idx, s_idx] = enc / rc["t"]

                cnt_h = simulate_uncompiled_qpe(
                    rh["N"], rh["a_qpe"], rh["t"], rh["step_metrics"], noise_scale=sc, run_seed=SEED + rh["N"] + int(sc * 1000)
                )
                psh, enh, _, _ = analyze_counts(cnt_h, rh["N"], rh["a_qpe"], rh["t"])
                hon_suc[r_idx, s_idx] = psh * 100.0
                hon_ent[r_idx, s_idx] = enh / rh["t"]

        print(
            f"  Scale={sc:4.2f} | Sukses Compiled={np.mean(comp_suc[:, s_idx]):5.1f}% (H/t={np.mean(comp_ent[:, s_idx]):.3f}) | "
            f"Sukses Uncompiled={np.mean(hon_suc[:, s_idx]):5.1f}% (H/t={np.mean(hon_ent[:, s_idx]):.3f})"
        )

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.0))

    mc_s, sc_s = np.mean(comp_suc, axis=0), np.std(comp_suc, axis=0)
    mh_s, sh_s = np.mean(hon_suc, axis=0), np.std(hon_suc, axis=0)

    ax1.plot(scales, mc_s, "o-", color="#1f77b4", lw=2.1, label="Compiled Oracle (Rata-rata 27 Sampel)")
    ax1.fill_between(scales, np.clip(mc_s - sc_s, 0, 100), np.clip(mc_s + sc_s, 0, 100), color="#1f77b4", alpha=0.18)
    ax1.plot(scales, mh_s, "s-", color="#d62728", lw=2.1, label="Uncompiled Gate-Level (Rata-rata 27 Sampel)")
    ax1.fill_between(scales, np.clip(mh_s - sh_s, 0, 100), np.clip(mh_s + sh_s, 0, 100), color="#d62728", alpha=0.18)
    ax1.axvline(0.0, color="gray", linestyle=":", label="Batas Ideal ($\\gamma/\\gamma_0 = 0$)")
    ax1.set_title("Degradasi Peluang QPE: Compiled vs. Uncompiled (27 Sampel)")
    ax1.set_xlabel(r"Faktor Skala Laju Noise ($\gamma / \gamma_0$)")
    ax1.set_ylabel("Peluang Keberhasilan Shot QPE (%)")
    ax1.grid(alpha=0.3)
    ax1.legend()

    mc_e, sc_e = np.mean(comp_ent, axis=0), np.std(comp_ent, axis=0)
    mh_e, sh_e = np.mean(hon_ent, axis=0), np.std(hon_ent, axis=0)

    ax2.plot(scales, mc_e, "o-", color="#1f77b4", lw=2.1, label="Compiled Oracle ($H/t$)")
    ax2.fill_between(scales, np.clip(mc_e - sc_e, 0, 1), np.clip(mc_e + sc_e, 0, 1), color="#1f77b4", alpha=0.18)
    ax2.plot(scales, mh_e, "s-", color="#d62728", lw=2.1, label="Uncompiled Gate-Level ($H/t$)")
    ax2.fill_between(scales, np.clip(mh_e - sh_e, 0, 1), np.clip(mh_e + sh_e, 0, 1), color="#d62728", alpha=0.18)
    ax2.axhline(1.0, color="gray", linestyle="--", label="Batas Maksimal Campuran ($H/t = 1$)")
    ax2.set_title("Saturasi Entropi Ternormalisasi $H/t$: Compiled vs. Uncompiled")
    ax2.set_xlabel(r"Faktor Skala Laju Noise ($\gamma / \gamma_0$)")
    ax2.set_ylabel("Entropi Shannon Ternormalisasi ($H/t$)")
    ax2.grid(alpha=0.3)
    ax2.legend()

    plt.tight_layout()
    plt.savefig("figures/statistic_dekoherensi_sweep.pdf", bbox_inches="tight")
    plt.close(fig)

    # Simpan seluruh metrik numerik ke berkas JSON untuk analisis lanjutan
    def sanitize_records(rec_list):
        clean = []
        for r in rec_list:
            clean.append(
                {
                    "idx": int(r["idx"]),
                    "label": r["label"],
                    "N": int(r["N"]),
                    "n_bits": int(r["n_bits"]),
                    "t": int(r["t"]),
                    "a": int(r["a"]),
                    "attempts": int(r["attempts"]),
                    "method": r["method"],
                    "factors": list(r["factors"]) if r["factors"] else None,
                    "cx": int(r["cx"]),
                    "depth": int(r["depth"]),
                    "suc_loop_pct": float(r["suc_loop"]),
                    "suc_qpe_pct": float(r["suc_qpe"]),
                    "entropy_bits": float(r["entropy"]),
                    "time_loop_sec": float(r["time_loop"]),
                    "time_qpe_sec": float(r["time_qpe"]),
                }
            )
        return clean

    export_payload = {
        "metadata": {
            "shots": SHOTS,
            "seed": SEED,
            "total_runtime_sec": float(time.perf_counter() - t_global_start),
        },
        "scenarios": {
            "compiled_ideal": sanitize_records(results_ci),
            "compiled_noisy": sanitize_records(results_cn),
            "uncompiled_ideal": sanitize_records(results_hi),
            "uncompiled_noisy": sanitize_records(results_hn),
        },
        "decoherence_sweep": {
            "scales": scales,
            "compiled_mean_suc_pct": [float(x) for x in mc_s],
            "compiled_mean_entropy_norm": [float(x) for x in mc_e],
            "uncompiled_mean_suc_pct": [float(x) for x in mh_s],
            "uncompiled_mean_entropy_norm": [float(x) for x in mh_e],
        },
    }

    with open("results/simulations_result.json", "w", encoding="utf-8") as f_out:
        json.dump(export_payload, f_out, indent=2)

    print(f"\nSeluruh 4 skenario dan grafik gabungan selesai dalam {time.perf_counter() - t_global_start:.2f} detik.")