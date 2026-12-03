# Makalah FI4111 -- RSA dan Komputasi Kuantum

Makalah tugas FI4111 Sistem Kuantum Terbuka dan Komputasi Kuantum (ITB) terkait analisis algoritma kriptografi kunci publik RSA dan hubugannya dengan algoritma pemfaktoran kuantum Shor.

Anggota kelompok:
- Calvin Sabastian Tanzil (10223025)
- Muhammad Fatih Irkham Mauludi (13524004)

## Struktur
```
paper/            draf paper yang berisi LaTeX (main.tex) dan PDF
slides/           draf paper yang berisi LaTeX (main.tex) dan PDF
src/              kode Qiskit untuk eksperimen simulasi
figures/          gambar hasil simulasi yang relevan
results/          keluaran hasil simulasi relevan di paper yang disimpan
samples/          masukan yang digunakan untuk eksperimen simulasi
build.sh          shell script pembantu untuk compile latex, menggunakan pdflatex
```

## Kompilasi Latex
```bash
./build.sh paper # Untuk melakukan kompilasi latex paper
./build.sh slides # Untuk melakukan kompilasi latex slide presentasi
# Dapat juga menggunakan kompiler latex lainnya secara manual untuk setiap file *.tex di project ini
```

## Cara Menjalankan Simulasi
Tambahkan atau modifikasi data pada **samples/rsa_samples.json** (tanpa mengubah nama file), kemudian jalankan kode simulasi:
```bash
python run_all_scenarios.py
```