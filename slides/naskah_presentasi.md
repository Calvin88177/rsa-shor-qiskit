# Naskah Presentasi: Algoritma Shor dan RSA

Versi yang bisa diedit: https://claude.ai/artifact/4jgQ5LWQts541VRJTpiJYC

## Cara pakai

Naskah ini mengikuti 21 slide utama di `slides.pdf`, sekitar 45–60 detik per slide, total kira-kira 17 menit.

- **[Slide N]** menandai kapan pindah slide. Teks di bawahnya adalah apa yang diucapkan.
- Kalimatnya ditulis untuk diucapkan, bukan dibaca dalam hati. Rumus ditulis seperti cara menyebutnya.
- Kalau presentasi dibagi dua, titik potong yang wajar ada di awal bagian **Simulasi dan hasil** (slide 12).
- Bagian terakhir berisi jawaban cadangan untuk pertanyaan yang mungkin muncul, beserta slide *Backup* yang bisa dibuka.

## Pembuka (slide 1–4)

**[Slide 1 – Judul]**

Selamat pagi/siang. Kami Calvin dan Fatih. Hari ini kami akan mempresentasikan makalah berjudul “Algoritma Shor dan Ancamannya terhadap Kriptosistem RSA”, yang kami analisis secara teoretis dan kami simulasikan dengan Qiskit.

**[Slide 2 – Outline]**

Presentasi ini terdiri dari enam bagian. Kami mulai dari latar belakang, lalu landasan teori, mekanisme algoritma Shor, hasil simulasi, pembahasan, dan terakhir kesimpulan.

**[Slide 3 – Latar Belakang]**

RSA adalah salah satu skema kunci publik yang paling banyak dipakai, misalnya di HTTPS dan tanda tangan digital. Keamanannya bergantung pada satu hal: memfaktorkan bilangan besar N, hasil kali dua bilangan prima, itu sangat sulit.

Algoritma klasik terbaik, GNFS, waktunya tumbuh subeksponensial, jadi untuk kunci 2048 bit praktis tidak mungkin. Tapi pada 1994, Peter Shor menunjukkan bahwa komputer kuantum bisa memfaktorkan N dalam waktu polinomial.

Pertanyaannya, seberapa dekat ancaman itu? Estimasi terbaru dari Gidney tahun 2025: memecahkan RSA-2048 butuh kurang dari satu juta qubit fisik, dalam waktu kurang dari seminggu. Ada juga klaim tahun 2022 bahwa cukup 372 qubit saja, dan klaim ini akan kami bahas di bagian akhir.

Tujuan kami ada tiga: mensimulasikan algoritma Shor dengan Qiskit, membandingkan dua cara membangun *oracle*-nya di bawah *noise*, dan menilai klaim 372 qubit tadi.

**[Slide 4 – Rumusan Masalah dan Batasan]**

Rumusan masalah kami: bagaimana landasan matematis RSA, bagaimana mekanisme dan arsitektur rangkaian Shor, dan bagaimana hasil simulasinya.

Batasannya: kami memakai 27 sampel RSA, dari N sama dengan 15, yaitu 4 bit, sampai sekitar satu juta, yaitu 20 bit. Semua dijalankan di simulator, tanpa *error correction*. *Noise* dimodelkan dengan relaksasi T1, T2, dan *depolarizing error*. Untuk klaim 372 qubit, kami tidak mensimulasikan ulang, tapi menganalisis strukturnya dan meninjau literatur yang sudah mengujinya.

## Landasan teori (slide 5–7)

**[Slide 5 – Kriptosistem RSA]**

Pertama, RSA. Kita pilih dua prima p dan q, kalikan jadi N. Lalu hitung phi dari N, yaitu p minus satu kali q minus satu. Kita pilih eksponen publik e yang koprima dengan phi N, dan kunci privat d adalah invers e modulo phi N.

Enkripsinya: c sama dengan m pangkat e mod N. Dekripsinya: m sama dengan c pangkat d mod N. Ini benar karena teorema Euler.

Contoh kecil dari dataset kami, RSA-1: N sama dengan 15, tiga kali lima, phi-nya 8. Dengan e sama dengan 3, kunci privatnya juga 3. Pesan 8 dienkripsi jadi 2.

Yang penting di slide ini kolom kanan: kalau kita tahu p dan q, kita bisa langsung menghitung phi N lalu d. Jadi siapa pun yang bisa memfaktorkan N secara efisien, bisa mematahkan RSA.

**[Slide 6 – QFT, Penjumlahan Draper, dan QPE]**

Sekarang tiga alat kuantum yang kami pakai.

Pertama, *quantum Fourier transform* atau QFT. Ini versi kuantum dari transformasi Fourier diskrit, dan bisa dibangun hanya dengan sekitar t kuadrat *gate* untuk t qubit.

Kedua, penjumlahan Draper. Idenya, penjumlahan dilakukan di domain Fourier lewat rotasi fase, jadi tidak perlu register *carry*. Ini nanti dipakai di salah satu *oracle* kami.

Ketiga, *quantum phase estimation* atau QPE. Kalau sebuah operator U punya nilai eigen e pangkat 2 pi i theta, QPE bisa mengestimasi theta. Caranya: beri Hadamard pada register penghitung, terapkan U pangkat 2 pangkat j yang dikendalikan qubit ke-j, lalu QFT invers dan ukur. Hasilnya theta dengan resolusi satu per 2 pangkat t.

**[Slide 7 – Sistem Kuantum Terbuka]**

Karena mata kuliah ini tentang sistem kuantum terbuka, kami memodelkan qubit yang tidak terisolasi sempurna. Keadaannya dinyatakan dengan operator densitas, dan evolusinya lewat *quantum channel*.

Ada dua jenis *noise* yang kami pakai. Relaksasi termal: T1 untuk peluruhan energi dan T2 untuk hilangnya informasi fase. Lalu *depolarizing channel*: dengan peluang p, keadaan qubit teracak oleh salah satu Pauli X, Y, atau Z.

Untuk mengukur seberapa rusak hasilnya, kami pakai entropi Shannon dari distribusi hasil pengukuran. Intinya: makin banyak *noise*, puncak QPE makin teredam, dan distribusinya makin mendekati seragam. Entropinya naik ke nilai maksimum t bit. Makin dalam rangkaiannya, makin parah efek ini.

## Mekanisme (slide 8–11)

**[Slide 8 – Reduksi Faktorisasi ke Order Finding]**

Ide utama Shor: faktorisasi bisa diubah menjadi masalah mencari *orde*. Orde r adalah bilangan terkecil sehingga a pangkat r kongruen dengan satu modulo N.

Di kolom kiri, bagian klasiknya. Kalau r genap dan a pangkat r per dua tidak kongruen dengan minus satu, faktor p dan q didapat dari FPB a pangkat r per dua plus-minus satu dengan N. Peluang basis acak memenuhi syarat ini setidaknya setengah.

Di kolom kanan, bagian kuantumnya. Kita definisikan operator U-a yang mengalikan isi register dengan a modulo N. Nilai eigennya e pangkat 2 pi i s per r, jadi fasenya menyimpan informasi tentang r. Triknya, keadaan satu ternyata adalah superposisi semua vektor eigen ini. Jadi kalau QPE dijalankan dari keadaan satu, kita mendapat s per r untuk s acak.

Satu hal penting yang nanti muncul di hasil: r hanya pulih utuh kalau s dan r koprima. Jadi peluang berhasil per pengukuran adalah phi dari r dibagi r.

**[Slide 9 – Dua Arsitektur Oracle]**

Bagian paling mahal dari Shor adalah *oracle*, yaitu rangkaian yang menghitung a pangkat 2 pangkat j modulo N. Kami membandingkan dua cara membangunnya.

Yang pertama, *compiled oracle*. Ini yang dipakai di banyak demonstrasi eksperimental. Basis a dipilih terarah supaya ordenya kecil, maksimal 16. Karena ordenya sudah diketahui, register kerja bisa dikompresi jadi paling banyak 4 qubit, dan jumlah *gate* CX-nya hanya tumbuh linear.

Yang kedua, *honest gate-level*. Basis a diundi acak, tanpa tahu apa-apa soal faktor atau orde. Rangkaiannya mengikuti arsitektur Beauregard dengan 2n plus 3 qubit dan penjumlah Draper. Jumlah CX-nya tumbuh pangkat tiga terhadap jumlah bit.

Tabel di tengah menunjukkan bedanya untuk RSA-1: 12 qubit untuk *compiled* dan 18 untuk *honest*.

Dan ini poin kritisnya, dari Smolin dan kawan-kawan tahun 2013: memilih basis dengan orde kecil untuk N yang besar itu sama sulitnya dengan memfaktorkan N. Jadi pendekatan *compiled* tidak bisa dipakai untuk RSA sungguhan.

**[Slide 10 – Rangkaian RSA-1: Compiled]**

Ini rangkaian lengkap versi *compiled* untuk RSA-1, yaitu N sama dengan 15 dengan basis 7, yang ordenya 4. Totalnya 12 qubit: 8 qubit penghitung di atas dan 4 qubit kerja di bawah.

Urutannya bisa dibaca dari kiri ke kanan. Pertama Hadamard pada semua qubit penghitung. Lalu blok-blok perkalian modular yang dikendalikan qubit penghitung satu per satu. Di kanan ada QFT invers, lalu pengukuran.

Karena ordenya 4, hanya dua blok pertama yang benar-benar melakukan sesuatu. Blok sisanya setara identitas. Inilah sebabnya rangkaian *compiled* bisa sangat kecil.

**[Slide 11 – Rangkaian RSA-1: Honest]**

Sekarang versi *honest* untuk N yang sama. Rangkaiannya 18 qubit: 8 penghitung, 4 register x, 5 akumulator b, dan 1 *ancilla* untuk mengecek *overflow*.

Bedanya, setiap blok perkalian modular di sini dibangun dari penjumlah Draper, bukan dari pengetahuan tentang orde. Struktur besarnya tetap sama, yaitu Hadamard, perkalian modular terkendali, QFT invers, lalu ukur. Tapi isi tiap bloknya jauh lebih banyak *gate*, dan perbedaan inilah yang nanti menentukan hasil di bawah *noise*.

## Simulasi dan hasil (slide 12–15)

**[Slide 12 – Desain Eksperimen]**

Sekarang ke eksperimennya. Kami memakai 27 sampel RSA, dari 4 bit sampai 20 bit. Setiap sampel diuji dalam empat skenario: dua jenis *oracle*, masing-masing dalam kondisi ideal dan dengan *noise*.

Parameter *noise*-nya kami tetapkan pada nilai acuan: T1 100 mikrodetik, T2 80 mikrodetik, *error* satu qubit 0,05 persen dan dua qubit 0,5 persen. Lalu laju dekoherensinya kami naikkan sampai empat kali lipat untuk melihat trennya.

Satu catatan teknis: rangkaian *honest* untuk 20 bit butuh 82 qubit, yang kalau disimulasikan penuh butuh memori lebih dari 140 terabyte. Jadi untuk modulus besar, kami memakai simulasi terkompresi, dengan *noise* yang dikalibrasi dari jumlah *gate* hasil transpilasi.

**[Slide 13 – Hasil: Peluang Keberhasilan]**

Ini hasil untuk enam sampel representatif. Empat kolom kanan adalah empat skenario.

Perhatikan dua hal. Pertama, di kondisi ideal, keberhasilannya stabil di kisaran 25 sampai 51 persen, dan tidak turun walaupun N makin besar. Kedua, begitu ada *noise*, *honest* langsung jatuh ke 2 persen atau kurang mulai 7 bit, sementara *compiled* masih bertahan.

Angka 100 persen dengan tanda bintang itu bukan hasil kuantum. Itu terjadi karena basis acaknya kebetulan punya faktor bersama dengan N, jadi faktornya langsung ketemu lewat FPB klasik tanpa menjalankan QPE.

**[Slide 14 – Hasil: Distribusi Fase dan Keberhasilan QPE]**

Grafik kiri menunjukkan distribusi fase terukur, digabung dari semua sampel. Di skenario ideal, kita melihat puncak-puncak tajam di s per r, persis seperti yang diprediksi teori. Di skenario *noisy*, puncaknya mendatar.

Grafik kanan menunjukkan keberhasilan QPE per sampel. Garis *honest noisy* turun ke nol untuk modulus besar.

**[Slide 15 – Hasil: Sweep Dekoherensi]**

Di sini kami memvariasikan laju dekoherensi dari nol sampai empat kali nilai nominal.

Di kiri, keberhasilan rata-rata menurun seiring laju dekoherensi naik. Di kanan, entropi ternormalisasi naik dan jenuh mendekati satu. Artinya keadaan qubit sudah menjadi *maximally mixed state*: informasi fasenya hilang sepenuhnya, dan pengukurannya praktis acak.

## Pembahasan (slide 16–18)

**[Slide 16 – Keberhasilan Ideal Sesuai Teori Bilangan]**

Pertanyaan pertama yang wajar: kalau tidak ada *noise*, kenapa keberhasilannya tidak 100 persen?

Jawabannya ada di teori bilangan. QPE menghasilkan s per r dengan s acak dari nol sampai r minus satu. Tapi r hanya bisa dipulihkan utuh kalau s dan r koprima. Jadi batas teoretisnya adalah phi dari r dibagi r.

Tabel ini membandingkannya. Untuk r sama dengan 4, teorinya 50 persen, dan simulasi kami 50,0; 51,2; dan 50,6 persen. Untuk r sama dengan 6 teorinya 33,3 persen, simulasinya 32,5. Untuk r sama dengan 10, teorinya 40 persen, simulasinya tepat 40. Jadi simulasinya cocok dengan teori.

Yang menarik, angka ini tidak bergantung pada ukuran N. Artinya, di komputer kuantum tanpa *noise*, Shor hanya butuh jumlah pengulangan yang konstan, berapa pun besar N-nya.

**[Slide 17 – Jurang Compiled Noisy vs Honest Noisy]**

Ini temuan utama kami. Begitu *noise* dimasukkan, dua arsitektur tadi berperilaku sangat berbeda.

Di kiri, *honest*. Jumlah *gate* CX-nya tumbuh pangkat tiga, jadi peluang rangkaian lolos tanpa *error* meluruh sangat cepat. Keberhasilannya turun dari 8 persen di 4 bit, ke 2 persen di 7 sampai 8 bit, ke 0,1 persen di 11 bit, lalu nol.

Di kanan, *compiled*. Keberhasilannya masih bertahan antara 1,4 sampai 35 persen sampai 11 bit. Tapi ini ketahanan semu, karena rangkaiannya kecil justru berkat pengetahuan awal tentang orde r.

Pelajarannya: kalau ada demonstrasi Shor yang berhasil di perangkat *noisy* memakai *compiled oracle*, itu belum bukti bahwa Shor siap memecahkan RSA.

**[Slide 18 – Studi Kasus: Klaim 372 Qubit]**

Sekarang klaim yang kami singgung di awal. Pada 2022, Yan dan kawan-kawan mengklaim RSA-2048 bisa dipecahkan hanya dengan 372 qubit.

Pendekatannya berbeda dari Shor. Mereka memakai metode lattice dari Schnorr, mengubah pencarian relasi menjadi masalah vektor terdekat, lalu bagian optimasinya diserahkan ke QAOA. Angka 372 muncul dari asumsi bahwa dimensi lattice-nya cukup tumbuh sublinear.

Klaim ini sudah dibantah. Khattar dan Yosri dari Google menguji implementasinya, dan metodenya gagal di atas sekitar 70 sampai 80 bit, bahkan kalau optimasinya dikerjakan sempurna. Aboumrad dan kawan-kawan juga menemukan heuristik klasik biasa malah lebih baik daripada QAOA.

Pelajarannya mirip dengan slide sebelumnya: jumlah qubit yang kecil tidak berarti apa-apa kalau tidak ada jaminan algoritmanya berhasil di ukuran besar.

## Penutup (slide 19–21)

**[Slide 19 – Implikasi terhadap Keamanan RSA]**

Jadi, apa artinya bagi keamanan RSA?

Menurut estimasi terbaru, memecahkan RSA-2048 dengan Shor butuh kurang dari satu juta qubit fisik dan waktu kurang dari seminggu, dengan *error correction*. Simulasi kami menunjukkan bahwa tanpa *error correction*, arsitektur *honest* sudah runtuh bahkan sebelum modulus 12 bit. Jadi komputer kuantum era NISQ, maupun skema seperti Schnorr-QAOA, belum mengancam RSA-2048 saat ini.

Tapi ada ancaman yang disebut *harvest now, decrypt later*: data terenkripsi bisa dicuri sekarang lalu didekripsi nanti ketika komputer kuantumnya sudah ada. Karena itu migrasi ke *post-quantum cryptography*, seperti standar ML-KEM dari NIST, tetap mendesak.

**[Slide 20 – Kesimpulan]**

Sebagai kesimpulan, ada empat poin.

Pertama, keamanan RSA bergantung pada faktorisasi; begitu p dan q diketahui, kunci privat bisa dihitung.

Kedua, ada jurang besar antara dua cara membangun *oracle*. *Compiled* kecil dan murah tapi butuh tahu ordenya duluan. *Honest* tidak butuh asumsi apa pun, tapi jumlah *gate*-nya tumbuh pangkat tiga.

Ketiga, di kondisi ideal, keberhasilan Shor stabil di kisaran 31 sampai 51 persen sesuai teori phi r per r, berapa pun ukuran N. Dengan *noise*, arsitektur *honest* runtuh dari 8 persen ke nol di atas 11 bit.

Keempat, klaim 372 qubit tidak bisa dipertahankan. Sampai saat ini, Shor dengan *error correction* tetap satu-satunya jalur kuantum yang terbukti bisa memecahkan RSA.

**[Slide 21 – Terima kasih]**

Sekian presentasi dari kami. Terima kasih, dan kami persilakan kalau ada pertanyaan.

## Jawaban cadangan untuk tanya jawab

Slide *Backup* ada setelah “Terima kasih”. Nama di dalam kurung adalah judul slide yang bisa dibuka.

1. **Kenapa disebut “honest”?** Karena rangkaiannya tidak memakai informasi apa pun tentang p, q, atau orde r. Basisnya diundi acak, dan prakomputasi klasiknya hanya menghitung a pangkat 2 pangkat j mod N beserta inversnya. *(Pendekatan 2: Honest Gate-Level)*
2. **Kalau compiled tidak realistis, kenapa tetap disimulasikan?** Karena hampir semua demonstrasi eksperimental Shor di perangkat keras memakai cara ini. Membandingkannya dengan versi *honest* menunjukkan seberapa jauh demonstrasi itu dari serangan sungguhan. *(Pendekatan 1: Compiled Oracle)*
3. **Kenapa tidak simulasi rangkaian penuh untuk 20 bit? Apakah simulasi terkompresi valid?** Rangkaian penuhnya butuh 82 qubit, lebih dari 140 TB memori. Simulasi terkompresi menjalankan QPE di ruang permutasi berdimensi N, dan *noise*-nya dikalibrasi dari jumlah *gate* u dan CX hasil transpilasi per langkah. Cabang *honest* tetap tidak memakai informasi p, q, atau r. *(Metodologi Simulasi Hibrid)*
4. **Kenapa ada keberhasilan 100% dalam 0 detik?** Basis acaknya kebetulan kelipatan p atau q, jadi FPB klasik langsung menemukan faktor tanpa QPE. Untuk N kecil peluangnya besar: 46,2% untuk N = 15. Karena itu keberhasilan QPE murni kami hitung terpisah. *(Jalur Klasik gcd(a, N) > 1)*
5. **Kenapa waktu compiled noisy untuk RSA-1 dan RSA-2 jauh lebih lama?** Untuk dua sampel itu, simulasi masih menjalankan rangkaian penuh di AerSimulator dengan lintasan Kraus *gate* demi *gate*. Sampel lain sudah memakai simulator subruang yang jauh lebih cepat. *(Penskalaan Waktu Simulasi)*
6. **Bagaimana cara kerja Schnorr–QAOA dan kenapa gagal?** Relasi *smooth* dicari sebagai masalah vektor terdekat di lattice, lalu penyempurnaannya dirumuskan sebagai Hamiltonian Ising untuk QAOA. Gagalnya ada di asumsi klasik bahwa dimensi lattice sublinear sudah cukup; Khattar dan Yosri menunjukkan ini gagal di atas sekitar 70–80 bit. *(Algoritma Schnorr–QAOA, Bantahan, Shor vs Schnorr–QAOA)*
7. **Jadi kapan RSA-2048 bisa dipecahkan?** Tidak ada tanggal pasti. Estimasi sumber daya terbaru adalah kurang dari satu juta qubit fisik dengan *error correction*, sementara perangkat saat ini masih jauh dari itu. Yang pasti, data yang dicuri hari ini bisa didekripsi nanti, jadi migrasi ke *post-quantum cryptography* perlu dimulai sekarang.
8. **Kenapa tidak dijalankan di komputer kuantum IBM sungguhan?** Itu di luar batasan kami. Dari hasil simulasi, rangkaian *honest* sudah runtuh di ukuran kecil tanpa *error correction*. Eksekusi di IBM Quantum dengan *error mitigation* kami usulkan sebagai saran. *(Saran)*
9. **Bagaimana penjumlah Draper bekerja?** Register akumulator diubah ke domain Fourier dengan QFT, lalu penjumlahan dilakukan dengan rotasi fase, tanpa register *carry*. Setelah itu dikembalikan dengan QFT invers. *(Pendekatan 2: Honest Gate-Level)*
