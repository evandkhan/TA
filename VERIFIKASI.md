# Verifikasi rumus dan pencarian parameter

Subbab 4.4 memeriksa cara menghitung TCE dan TV pada parameter yang sudah ditentukan. Subbab 4.5 memeriksa kestabilan pencarian parameter pada sampel yang sama. Keduanya menjawab pertanyaan berbeda. Galat integrasi yang kecil tidak menjamin bahwa model menggambarkan ekor empiris dengan baik.

## Menjalankan program

Buka terminal di direktori utama repositori. Gunakan lingkungan Python yang telah memuat NumPy, SciPy, mpmath dan Matplotlib. Jalankan Python dalam mode biasa agar pemeriksaan dengan `assert` tetap aktif.

```bash
python verifikasi/cek_analitik.py
python verifikasi/cek_pencarian.py
python verifikasi/grafik_nll.py
```

Ketiga perintah tersebut dapat berjalan tanpa data pembayaran. Setiap program menulis ulang hasilnya di [verifikasi/hasil](../verifikasi/hasil). Tambahkan `--keluaran "folder-tujuan"` pada masing-masing perintah untuk menyimpan hasil baru di tempat lain.

| Berkas | Isi dan cara membaca |
|---|---|
| [cek_sintetis.csv](../verifikasi/hasil/cek_sintetis.csv) | 40 baris dari empat skenario, lima partisi dan dua metode. T berarti trapesium, S berarti Simpson 1/3. Kolom `abs_` menyatakan galat absolut dan `rel_` menyatakan persen. |
| [cek_partisi.csv](../verifikasi/hasil/cek_partisi.csv) | 4.096 pasangan skenario dan partisi, masing-masing memuat perbandingan untuk TCE dan TV. |
| [cekfit.csv](../verifikasi/hasil/cekfit.csv) | VaR, momen parsial, TCE, TV, TSD serta TVP dan TSDP untuk empat tingkat kepercayaan. Satuan uang dalam juta rupiah, TV dan M2 dalam kuadrat juta rupiah, M0 berupa peluang. |
| [tahap_pencarian.csv](../verifikasi/hasil/tahap_pencarian.csv) | Ringkasan kumulatif 50, 100, 200, 300 dan 400 percobaan sesuai urutan *seed*. |
| [galat_kuadratur_seragam.pdf](../verifikasi/hasil/galat_kuadratur_seragam.pdf) | Galat relatif TCE dan TV pada dua skenario ekor berpangkat. Kedua sumbu memakai skala logaritmik. |
| [jejak_nll.pdf](../verifikasi/hasil/jejak_nll.pdf) | NLL terkecil yang tersimpan hingga akhir setiap siklus pada percobaan terbaik. Panel kanan memperbesar perubahan setelah siklus ke-10. |

## Pemeriksaan bentuk tertutup

[cek_analitik.py](../verifikasi/cek_analitik.py) mengevaluasi bentuk tertutup dengan fungsi Beta tak lengkap atau Gamma tak lengkap. Program juga menghitung dua integral secara langsung terhadap densitas untuk memeriksa TCE dan TV. Ketika memeriksa aturan komposit, program mengganti peluang survival dengan $(1-p)t^{k_r}$. Masing-masing metode memakai hasil TCE sendiri sebagai pusat dalam integral TV. Nilai di ujung $t=0$ berasal dari limit integran yang sudah ditransformasi.

Parameter tetap untuk uji sintetis ialah $\beta=3$, $\eta=1{,}5$ dan $p=0{,}95$. Skala pada uji ini bebas satuan.

| $q$ | $k_1$ | $k_2$ | TCE acuan | TV acuan |
|---:|---:|---:|---:|---:|
| 0,8 | 6 | 6 | 2,002914 | 0,009934 |
| 1 | 6 | 6 | 2,366346 | 0,031975 |
| 1,4 | 7 | 9 | 4,965159 | 2,415378 |
| 1,55 | 9 | 27 | 10,440167 | 98,391127 |

Untuk setiap skenario, program menguji semua $n$ genap dari 2 hingga 2.048 dengan NumPy. Pada $n$ sebesar 2, 32, 128, 1.024 dan 2.048, program memakai hasil hitung ulang pada presisi 48 digit. Pada $q=1{,}4$ dan $n=32$, terminal juga menampilkan nilai tengah, nilai akhir serta jumlah ordinat pada indeks ganjil dan genap bagian dalam. Pemeriksaan ini menghasilkan temuan berikut.

- Galat relatif Simpson lebih kecil dalam 8.192 perbandingan pada rancangan ini. Pada partisi paling halus, maksimum galat relatif Simpson mencapai $3{,}51945\times10^{-12}$% untuk TCE dan $1{,}24452\times10^{-8}$% untuk TV.
- Pembandingan dengan integral langsung pada keempat skenario menghasilkan selisih absolut maksimum sekitar $1{,}37\times10^{-36}$ pada lingkungan uji.
- Arsip lama `Bab44_Paket_Hasil_Lengkap` memakai titik uji dan orde momen yang berbeda. Fungsi `[M,err] = integral(...)` di sana meminta dua keluaran. Tabel 02 memuat pesan `Too many output arguments` pada 16 dari 27 baris. Pesan itu menunjukkan masalah pemanggilan fungsi. Syarat keberhinggaan momen tetap ditentukan secara analitik. Tabel di atas dan hasil repositori ini menggunakan skrip Python yang telah diuji ulang.

Untuk tahap RITL, skrip memakai tiga parameter *fitQ60* sebagaimana dicetak dengan 12 angka desimal di naskah. Perhitungan Simpson memakai $n=2\,048$ dan presisi 50 digit, lalu diperiksa ulang pada 65 digit. Koefisien tambahan risiko dikalibrasi di $p=0{,}95$ sebesar 10% TCE dan dipertahankan pada semua tingkat. Pada $p=0{,}99$, program menghasilkan TVP Rp60,540968 juta dan TSDP Rp54,895485 juta. Nilai ini dapat berbeda di digit akhir dari perhitungan dengan presisi parameter penuh.

## Pemeriksaan pencarian

[cek_pencarian.py](../verifikasi/cek_pencarian.py) membaca enam CSV pada [verifikasi/data](../verifikasi/data). Empat tabel berawalan `AHABC_` berasal dari arsip `hasil_komputasi_TA_RITL.zip`. Dua tabel titik awal berasal dari `HASIL_RITL_LENGKAP_20261129_124627`. Tabel tersebut memuat konfigurasi dan hasil optimisasi. Tidak ada baris pembayaran individual di folder ini.

1. Program memeriksa urutan 400 *seed*, anggaran evaluasi per percobaan, pemisahan evaluasi koloni dan Nelder-Mead, status berhenti dan kecocokan hasil terbaik. Semua percobaan berhenti pada 200.000 evaluasi. Jumlah siklus berkisar antara 178 dan 278, dengan median 215.
2. Percobaan ke-149 dengan *seed* 20261268 mencatat NLL terkecil dalam CSV. Jejak berisi satu catatan inisialisasi dan 230 catatan akhir siklus. Pada siklus 78, pencarian lokal pertama memakai 150 evaluasi. Total evaluasi menjadi 8.001. Pada siklus terakhir, permintaan 3.150 evaluasi lokal dibatasi sisa anggaran 2.179. Tahap koloni menghabiskan 23.071 evaluasi dan Nelder-Mead 176.929 evaluasi. Jejak ini tidak merekam nilai setiap usulan di dalam siklus.
3. Pencarian pembanding dari 60 titik awal menghasilkan 56 status konvergen. Sebanyak 53 di antaranya memiliki selisih NLL terhadap nilai minimum paling besar $10^{-5}$. Tiga titik yang konvergen di luar toleransi ialah 9, 52 dan 55. Pencarian dari 10 titik awal merupakan pemeriksaan terpisah.
4. Rentang NLL akhir 400 percobaan hanya $9{,}9681\times10^{-10}$. Selisih sekecil itu perlu dibaca bersama galat hitung ulang. Urutan minimum tersimpan tidak membuktikan adanya keunggulan praktis ataupun optimum global.

### Hitung ulang dengan arsip privat

Pengguna yang berwenang dapat menjalankan perintah berikut. Ganti `../arsip-privat` dengan direktori yang memuat tepat satu `HASIL_RITL_LENGKAP_*.zip` atau dengan jalur ke ZIP tersebut. Simpan arsip di luar repositori.

```bash
python verifikasi/cek_pencarian.py --arsip "../arsip-privat"
```

Program membaca `OBSERVED_Y.csv` dari `TA45_GOF_AUDIT_BUNDLE.zip` di dalam arsip, memeriksa jumlah dan kepositifan pembayaran, lalu menghitung ulang NLL total untuk 23.616 pembayaran. Program juga membandingkan objek *fitQ60*, catatan sementara MAT, hasil akhir MAT dan CSV. Langkah ini mengevaluasi parameter yang sudah tersimpan tanpa menjalankan ulang optimisasi.

| Vektor parameter | Jumlah | Selisih absolut NLL maksimum dalam uji |
|---|---:|---:|
| Hasil akhir AHABC | 400 | $1{,}0114\times10^{-9}$ |
| Jejak percobaan terbaik | 231 | $1{,}0114\times10^{-9}$ |
| Titik akhir pembanding dari MAT | 60 | $1{,}2893\times10^{-7}$ |

Ketiga nilai lebih kecil daripada toleransi pemeriksaan $10^{-5}$. Selisih absolut antara NLL minimum AHABC pada CSV dan *fitQ60* pada MAT adalah $3{,}9290\times10^{-10}$. Angka $5{,}0932\times10^{-11}$ pada `TA45_AHABC_VS_MLE_INDEPENDEN.csv` memakai pembanding lain yang memiliki parameter sama dengan hasil AHABC.

Simpangan baku NLL yang dihitung setelah mengurangi nilai minimum dari seluruh NLL dalam CSV sekitar $1{,}2355\times10^{-10}$. Rekapitulasi `TA45_AUDIT_400RUN_STATISTIK.csv` mencatat $1{,}2992\times10^{-10}$. Angka sekecil itu peka terhadap pembulatan dan urutan penjumlahan. Program menampilkan selisih ini secara terpisah. Ringkasan lain yang diuji, termasuk rentang NLL, sesuai dalam toleransi numerik.
