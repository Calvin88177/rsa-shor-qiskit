# Makalah FI4111 — RSA dan Komputasi Kuantum

Makalah tugas FI4111 Sistem Kuantum Terbuka dan Komputasi Kuantum (ITB).

Anggota kelompok:
- Calvin Sabastian Tanzil (10223025)
- Muhammad Fatih Irkham Mauludi (13524004)

## Draf
| Folder | Topik |
|---|---|
| `paper/` | Algoritma Shor dan ancamannya terhadap RSA (draf awal) |
| `paper-372qubit/` | Analisis kritis klaim pemecahan RSA-2048 dengan 372 qubit (algoritma Schnorr–QAOA, Yan dkk. 2022) |

## Struktur
```
paper/            draf 1: LaTeX (main.tex) dan PDF
paper-372qubit/   draf 2: LaTeX (main.tex) dan PDF
src/              kode Qiskit (notebook / skrip)
figures/          gambar hasil simulasi
```

## Kompilasi
```bash
cd paper-372qubit   # atau paper
latexmk -pdf main.tex
```

Penanda `[TODO: ...]` berwarna merah di PDF menandai bagian yang masih harus diisi.
