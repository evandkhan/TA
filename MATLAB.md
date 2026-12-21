# Menelusuri perhitungan di MATLAB

## Langsung periksa angka premi

Pilih direktori utama repositori sebagai *Current Folder*. Gunakan MATLAB dengan dukungan tabel, `readmatrix`, `VariableNamingRule`, fungsi Beta dan Gamma tak lengkap, serta grafik. Fungsi optimisasi memakai `fminsearch`. Gunakan MATLAB R2021a atau lebih baru sebagai lingkungan yang disarankan. Versi MATLAB pada setiap percobaan historis belum dipastikan.

```matlab
addpath(fullfile(pwd,'matlab'))
T = demo_premi();
disp(T(T.p == .99,:))
```

[Demo](../matlab/demo_premi.m) memakai parameter tersimpan dalam `fitQ60.theta`. Program tidak membutuhkan data kunjungan. Ia memeriksa invers CDF, syarat momen, kalibrasi 95% dan pasangan TVP serta TSDP pada lima tingkat terhadap [tabel acuan](../acuan/POINT_ESTIMATE.csv).

| Komponen pada tingkat 99% | Hasil sebelum pembulatan akhir |
|---|---:|
| VaR, juta rupiah | 26,437682104 |
| TCE, juta rupiah | 49,905817261 |
| TV, kuadrat juta rupiah | 9.250,616062630 |
| TSD, juta rupiah | 96,180123012 |
| TVP, juta rupiah | 60,540967947 |
| TSDP, juta rupiah | 54,895485214 |

M1 dan M2 adalah momen parsial ekor. Bagi setiap momen dengan peluang ekor untuk memperoleh momen bersyaratnya. Pengurangan kuadrat TCE dari momen kedua bersyarat menghasilkan TV. Program menahan koefisien tetap sesudah kalibrasi. Kedua premi pada 95% sama dengan 110% TCE. Pada 99%, tambahan untuk TVP dan TSDP sudah berbeda.

## Sumber yang dipakai

[Peluncur lokal](../matlab/analisis_lokal.m) dan demo ditulis untuk memudahkan penelusuran ulang. Folder berikut memuat sumber yang dipertahankan dari arsip. Lihat [manifest](../matlab/manifest_sumber.csv) untuk memeriksa nama, ukuran, SHA-256 dan asal per berkas.

| Lokasi di dalam `matlab/` | Peran dan status |
|---|---|
| [inti](../matlab/inti) | Validasi satuan, densitas, NLL, penaksiran, kuantil, momen, risiko dan diagnostik. `ta45_risk_table.m` memakai koefisien bersama yang dikalibrasi pada model q-Weibull. |
| [ahabc400](../matlab/ahabc400) | Lima sumber dari subfolder V4 dalam arsip audit TA44. Kelimanya juga identik dengan versi proyek revisi kedua. `TA_44_run_experiment_RITL.m` mengatur 400 seed. `AHABC_qW_one_run.m` menangani satu pencarian. |
| [b100_v12](../matlab/b100_v12) | Tiga sumber dari paket 1.2. Dua fungsi pembantu khusus menghindari benturan nama dengan fungsi pencarian pada sampel asli. |
| [bootstrap_v21](../matlab/bootstrap_v21) | `TA45_BOOTSTRAP_V2.m` memuat fungsi pembantu lokal. Isinya identik dengan `SOURCE_AT_RUN`, `CURRENT` dan `meta.source` pada arsip v2.1. Nama berkas mengikuti fungsi utama. |
| [pembanding](../matlab/pembanding) | Eksperimen tambahan untuk tiga model lain. Awalan TA47 adalah nama historis dan tidak menyatakan bahwa hasil uji ini dilaporkan di Subbab 4.7. |
| [arsip](../matlab/arsip) | Acuan lama untuk MLE delapan titik, alur induk sepuluh titik, sensitivitas pembulatan dan batas optimisasi. Skrip ini mengasumsikan susunan direktori lama. Peluncur baru tidak memanggilnya. |

**Batas keterlacakan.** File `TA45_PARAMETRIC_BOOTSTRAP_AHABC_RITL.m` pada paket v1.2 berukuran 38.729 byte. Manifest lama mencatat 38.731 byte dan SHA-256 yang berbeda. Dua fungsi pembantunya sesuai dengan manifest lama. Konfigurasi pada checkpoint B100 menunjukkan versi 1.2. Parameter, seed dan koefisien cocok dengan program yang tersedia. Kedua fungsi pembantunya juga sesuai dengan fungsi AHABC dan NLL utama sesudah penyesuaian nama. Bukti ini mendukung kesesuaian metode. Kesamaan setiap byte program utama pada waktu eksekusi B100 belum dapat dipastikan. Gunakan [pemeriksaan bootstrap](BOOTSTRAP.md) untuk membandingkan hasilnya.

## Pemeriksaan asal berkas

Jalankan dari direktori utama. Perintah pertama cukup memakai Python 3.10 atau lebih baru. Perintah kedua juga memerlukan NumPy, SciPy dan dua ZIP privat.

```bash
python matlab/cek_sumber.py
python matlab/cek_sumber.py --arsip "../arsip-pribadi"
```

Siapkan tepat satu `HASIL_RITL_LENGKAP_*.zip` dan satu `Paket_Bootstrap_Parametrik_AHABC_RITL_v1_2*.zip`. Kode memeriksa isi langsung tanpa menjalankan berkas dalam arsip. Perbedaan format akhir baris juga mengubah checksum. Simpan salinan asli untuk membedakan perubahan format dari perubahan algoritma.

Pemeriksaan ini telah dijalankan terhadap 36 berkas sumber, matriks 60 titik dan kedua arsip. MATLAB tidak tersedia saat penyusunan paket. Demo dan peluncur baru memerlukan uji lokal di MATLAB. Pemeriksaan Python atas angka tersimpan dibahas pada [pembayaran dan estimasi](OBSERVASI.md), [bootstrap](BOOTSTRAP.md) serta [verifikasi numerik](VERIFIKASI.md).

## Menyiapkan folder privat

Hanya pemegang akses data yang sesuai dapat menjalankan bagian ini. Gunakan direktori baru di luar repositori. Seluruh file keluaran lokal, terutama `.mat`, grafik dan checkpoint, perlu tetap privat karena dapat memuat pembayaran individual atau lokasi data.

1. Letakkan **satu** CSV bernama `DATA_RITL_ANALISIS_TANPA_ID.csv` langsung dalam direktori kerja privat. File ini harus memuat tepat 23.616 baris kunjungan, dengan urutan sesuai arsip, dua kolom numerik `klaim_rupiah` dan `klaim_juta_rupiah`, tanpa nomor peserta.
2. Bila hanya tersedia arsip hasil dan izin pemrosesan mencakup pembuatan CSV lokal, gunakan cara di bawah untuk mengambil kembali vektor pembayaran. Jangan menimpa data yang sudah ada.
3. Kembali ke direktori utama repositori untuk memanggil peluncur. Jangan menambah seluruh proyek dengan `genpath`. Peluncur memilih folder fungsi yang sesuai.
4. Gunakan satu sesi MATLAB per direktori. Simpan folder lama jika kode, urutan baris, versi atau konfigurasi berubah. Mulai eksperimen baru dalam direktori terpisah.

Jika CSV sudah ada, cukup jalankan blok ini.

```matlab
addpath(fullfile(pwd,'matlab'))
folderKerja = uigetdir(pwd,'Pilih folder kerja privat di luar repositori');
assert(ischar(folderKerja),'Pemilihan dibatalkan.')
```

Jika CSV belum tersedia, tentukan dahulu `folderKerja` dengan blok di atas. Ekstrak hanya `output/TA45_BOOTSTRAP_V2_1/METADATA.mat` dari ZIP lengkap ke tempat privat menggunakan pengelola arsip. Pilih file tersebut di bawah. Gunakan hanya arsip asli yang dipercaya.

```matlab
[berkas,lokasi] = uigetfile('METADATA.mat','Pilih metadata v2.1');
assert(ischar(berkas),'Pemilihan dibatalkan.')
A = load(fullfile(lokasi,berkas),'meta');
y = double(A.meta.y(:));
x = round(y*1e6);
assert(numel(y)==23616 && all(isfinite(y) & y>0) && isequal(y,x/1e6))
target = fullfile(folderKerja,'DATA_RITL_ANALISIS_TANPA_ID.csv');
assert(~isfile(target),'CSV sudah ada.')
writetable(table(x,y,'VariableNames',{'klaim_rupiah','klaim_juta_rupiah'}),target)
clear A x y
```

Vektor tersebut sudah melalui pemilahan RITL. Vektor pembayaran saja tidak cukup untuk memeriksa jumlah peserta unik atau menyusun bootstrap per peserta. Cek NLL juga tidak mendeteksi perubahan urutan baris. Urutan penting bagi pengambilan ulang nonparametrik menggunakan indeks acak yang sama.

## Menjalankan tahap analisis

Panggil satu perintah, periksa keluarannya, lalu lanjut. Proses pencarian dan bootstrap penuh membutuhkan waktu komputasi panjang.

### 1. Validasi data, lalu rekonstruksi penaksiran

```matlab
analisis_lokal('cek',folderKerja)
analisis_lokal('fit60',folderKerja)
```

Peluncur memeriksa jumlah data, satuan, nilai positif, NLL acuan dan uji fungsi. Tahap `fit60` membentuk tabel empat model terlebih dahulu. Berikutnya, program memasok [60 baris awal](../matlab/titik_awal_60.csv) dalam urutan tiga kolom q, beta dan eta ke `ta45_fit_one_model`. Matriks ini sama persis dengan `S60` dan `fitQ60.startInitialTheta` dalam arsip. Mengubah `nStarts` saja hanya menyediakan sepuluh titik bawaan untuk q-Weibull.

**Program pemanggil 60 titik yang asli belum ditemukan.** Rekonstruksi memakai batas 50.000 evaluasi dan 15.000 iterasi per titik, dengan toleransi parameter 1e-9 dan toleransi fungsi 1e-8, mengikuti `ta45_fit_four_models`. Parameter ini merupakan pilihan rekonstruksi. Setiap pencarian baru perlu dibandingkan dengan hasil tersimpan. Dalam arsip terdapat 56 pencarian berstatus konvergen dan 53 hasil dalam jarak NLL 1e-5 dari minimum. NLL minimum mencapai 54.335,955041349. Kestabilan angka itu mendukung perbandingan lokal dan tidak menjamin minimum global.

Periksa isi `output/TA45_TAHAP_LANJUT_01/`.

| Berkas baru | Isi |
|---|---|
| `REKONSTRUKSI_60START.csv` | Titik awal, titik akhir, NLL, status dan jumlah evaluasi |
| `RISIKO_FIT60.csv` | VaR, M1, M2, TCE, TV dan TSD pada lima tingkat untuk empat model |
| `KALIBRASI_FIT60.csv` dan `PREMI_FIT60.csv` | Koefisien tetap dan dua premi untuk target 0%, 5%, 10% dan 20% |
| `EKOR_DATA_MODEL.csv` | Kuantil empiris, fraksi teratas, banyak pembayaran di atas ambang model, rerata dan porsi nominal untuk Subbab 4.7 |
| `HILL_FIT60.csv` | Estimasi deskriptif indeks ekor pada pilihan jumlah observasi ekstrem |
| `TA45_TAHAP_LANJUT_01.mat` | Taksiran hasil rekonstruksi serta pengaturan. `output/TA45_MASTER_WORKSPACE.mat` menyimpan vektor pembayaran dan hasil awal empat model. |

### 2. AHABC pada data tetap

```matlab
analisis_lokal('pilot400',folderKerja)
analisis_lokal('ahabc400',folderKerja)
```

Pilot memakai 3 pencarian dan 20.000 evaluasi per pencarian. Mode penuh memakai 400 seed mulai 20261120 dan 200.000 evaluasi per pencarian. Periksa `HASIL_TA44_RITL_FINAL_400RUN_V4/AHABC_progress.csv` dan `AHABC_trace_run_terbaik.csv`. Tahap ini tidak mengubah parameter pembangkit tetap dalam program B100. Bandingkan sendiri hasil terbaik dengan nilai arsip sebelum menafsirkan kecocokannya. Status `maxFE` menunjukkan anggaran evaluasi habis.

### 3. Bootstrap awal dengan AHABC v1.2

```matlab
analisis_lokal('cek100',folderKerja)
analisis_lokal('b100',folderKerja)
```

Tahap uji satu replikasi memberi peringatan jumlah replikasi kecil. Periksa status valid 1/1 sebelum menjalankan 100. Folder B001 dan B100 terpisah. Buka `HASIL_BOOTSTRAP_PARAMETRIK_AHABC_RITL_B100_V12/bootstrap_pemeriksaan_momen.csv` dan `bootstrap_ringkasan_risiko_p99.csv`. Bandingkan jumlah valid dan jumlah momen berhingga sebelum menafsirkan interval. Perhitungan awal memakai parameter tetap dari hasil terbaik AHABC pada data asli dan dua koefisien tetap yang tercantum dalam kode.

### 4. Dua seri bootstrap v2.1

```matlab
analisis_lokal('pilotv21',folderKerja)
analisis_lokal('pnp10000',folderKerja)
```

Sesudah `fit60`, tahap pilot membuat 30 sampel P dan 30 sampel NP. Mode penuh melanjutkan seri yang sama hingga 10.000 per metode. Periksa `P/STATUS.csv` dan `NP/STATUS.csv` di `output/TA45_BOOTSTRAP_V2_1/`. Jika sesi terputus, panggil lagi mode yang sama. Jika ada kegagalan estimasi, periksa `DIAGNOSTICS.csv` dahulu. Gunakan `analisis_lokal('ulang10000',folderKerja)` untuk mencoba kembali catatan gagal dengan seed yang sama setelah masalah dipahami. Jangan memperlakukan kegagalan sebagai nilai nol.

Setelah keduanya lengkap, jalankan perintah berikut.

```matlab
analisis_lokal('auditgof',folderKerja)
```

Perintah tersebut membaca kembali statistik KS dan AD dari 20.000 file replikasi. Ia menulis `P_GOF_REKONSTRUKSI.csv` dan `NP_GOF_REKONSTRUKSI.csv` di folder bootstrap. Hanya sampel P digunakan untuk nilai-p. Proporsi NP bersifat deskriptif. Rincian dan angka pembanding tersedia di [panduan bootstrap](BOOTSTRAP.md). Pengulangan baru dapat memberi sedikit perbedaan jika hasil penaksiran awal atau lingkungan numerik berubah.

### 5. Tambahan opsional

`analisis_lokal('pembanding',folderKerja)` menjalankan pilot 100 replikasi untuk tiga model lain sesudah seri P lengkap. Tahap ini terpisah dari interpretasi q-Weibull dan tidak diperlukan untuk membentuk angka premi Subbab 4.7.
