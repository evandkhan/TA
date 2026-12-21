# Pemeriksaan tiga seri bootstrap RITL

Buka [ringkasan agregat](../hasil/audit_bootstrap.csv) untuk membaca hasil tanpa akses ke data kunjungan. [Program pemeriksaan](../audit/cek_bootstrap.py) memakai tiga arsip sumber yang memuat data terbatas. Simpan ketiganya di luar repositori.

## Hasil pada tingkat 99%

Satuan dalam tabel adalah juta rupiah per kunjungan. Interval 95% di sini menggambarkan variasi taksiran antarsampel dengan koefisien tetap. Angka 99% menentukan ambang ekor pada setiap taksiran. Target tambahan 10% berlaku di tingkat acuan 95%.

| Seri | Replikasi | Interval TVP | Interval TSDP | Interval selisih berpasangan TVP dikurangi TSDP |
|---|---:|---:|---:|---:|
| AHABC awal | 100 | 53,584808 hingga 69,201181 | 50,963616 hingga 58,674448 | 2,591012 hingga 10,526734 |
| Parametrik (P) | 10.000 | 53,954855 hingga 72,461180 | 51,167507 hingga 59,671386 | 2,755623 hingga 12,824764 |
| Nonparametrik (NP) | 10.000 | 53,036881 hingga 75,348942 | 50,583416 hingga 60,562217 | 2,442350 hingga 14,786725 |

Pada acuan utama, TVP mencapai Rp60,541 juta dan TSDP Rp54,895 juta jika dibulatkan langsung ke tiga desimal dari angka tersimpan. Sebelum pembulatan, nilainya masing-masing 60,5409679465798 dan 54,8954852143362 juta rupiah. Selisih 5,6454827322436 juta rupiah berasal dari cara menghitung tambahan risiko. TCE kedua prinsip sama.

Untuk membandingkan kedua prinsip, program mengurangkan TSDP dari TVP **dalam replikasi yang sama**, lalu mengambil persentil 2,5% dan 97,5% dari seluruh selisih. Di P dan NP, TVP melebihi TSDP dalam semua replikasi pada skenario ini. Dua interval premi yang saling tumpang tindih tetap memungkinkan hasil tersebut. Mengurangi batas dua interval terpisah mengabaikan hubungan kedua hasil dalam satu sampel.

Hasil ini bersyarat pada penggunaan model dan koefisien yang sama. Peluang nominal tagihan seseorang jatuh dalam interval itu tidak dapat disimpulkan. Pengambilan ulang per kunjungan juga belum mencakup ketergantungan beberapa kunjungan milik satu peserta.

## Pemisahan rancangan dan angka acuan

| Seri | Cara membentuk satu sampel berukuran 23.616 | Penaksiran ulang | Interval persentil |
|---|---|---|---|
| B100 v1.2 | Simulasi kontinu dari hasil terbaik AHABC pada data asli | Satu AHABC per sampel, batas 200.000 evaluasi | Tipe 7 dengan interpolasi linier |
| P v2.1 | Simulasi dari fitQ60 lalu pembulatan ke rupiah terdekat | Nelder–Mead dari 10 titik awal | Tipe 1, nilai urut ke-250 dan ke-9.750 |
| NP v2.1 | Pengambilan ulang kunjungan dengan pengembalian | Prosedur yang sama dengan P | Tipe 1 seperti P |

- Pengulangan AHABC dengan 400 benih acak pada data tetap memeriksa variasi akibat pencarian. Seri B100 mengganti sampel pada setiap replikasi. Semua 100 pencarian berakhir pada batas evaluasi.
- Konfigurasi awal memakai nilai tetap a = 0,001149668033 per juta rupiah dan b = 0,051878339312, dengan parameter pembangkit dari AHABC. Nilai ini mengikuti versi 1.2.
- P dan NP memakai a = 0,00114966945049674 per juta rupiah dan b = 0,0518783694278147 untuk target 10%. Kalibrasi sekali pada fitQ60 menghasilkan koefisien tersebut. Kedua seri menggunakan koefisien yang sama pada semua replikasi dan tingkat kuantil.
- P dan NP masing-masing memiliki 10.000 replikasi valid. Pada setiap replikasi, 9 atau 10 titik awal menghasilkan NLL dalam jarak 0,00001 dari minimum yang layak dan konvergen. Tidak ada taksiran yang ditandai dekat batas numerik.
- Semua 20.100 pasangan taksiran q dan beta memenuhi syarat momen kedua. Jarak terkecil terhadap batas momen kedua adalah 0,007152 pada B100, 0,003405 pada P, dan 0,002032 pada NP. Pada NP, rumus risiko tetap menggunakan model q-Weibull yang ditaksir ulang.

## Statistik kecocokan

| Statistik | Data asli | Maksimum P | Banyaknya P setidaknya sebesar observasi | Banyaknya NP setidaknya sebesar observasi |
|---|---:|---:|---:|---:|
| KS diskret | 0,039283625 | 0,008584137 | 0 | 5.915 |
| AD | 59,817553095 | 1,628867789 | 0 | 5.266 |

P memakai kembali seri parametrik untuk kalibrasi uji. Koreksi Monte Carlo menghasilkan nilai-p sebesar (0 + 1) / (10.000 + 1) untuk setiap statistik. Hasilnya menolak hipotesis kesesuaian absolut pada taraf 5%. Proporsi NP sebesar 59,15% dan 52,66% hanya menggambarkan seberapa sering pola penyimpangan muncul kembali saat sampel berasal dari data empiris. Memilih model terbaik di antara empat kandidat tetap menyisakan risiko kesalahan model.

## Menjalankan pemeriksaan secara lokal

Gunakan Python 3.10 atau lebih baru, NumPy 1.22 atau lebih baru, pandas dan SciPy. Perintah berikut dijalankan dari direktori utama repositori dalam lingkungan Python yang telah diaktifkan.

1. Siapkan satu folder privat di luar repositori. Simpan arsip dalam bentuk ZIP asli tanpa mengubah susunan berkas di dalamnya.
2. Masukkan tepat satu arsip dengan setiap awalan nama pada tabel berikut. Akhiran salinan seperti (3) diperbolehkan. Jika ada beberapa berkas dengan awalan sama, program memilih yang terakhir diubah menurut waktu sistem berkas. Cocokkan nama dan sidik digital yang tercetak, atau masukkan tiga jalur berkas secara eksplisit.
3. Jalankan program. Periksa pesan kelulusan dan periksa kode keluar 0. Program baru menulis ringkasan setelah seluruh pemeriksaan yang dipilih berhasil.

| Awalan ZIP | Isi yang dipakai |
|---|---|
| HASIL_BOOTSTRAP_PARAMETRIK_AHABC_RITL_B100_V12 | Hasil dan ringkasan v1.2, contoh sampel pertama |
| HASIL_RITL_LENGKAP_ | Folder TA45_BOOTSTRAP_V2_1 di bawah output, termasuk bundel GOF, fitQ60 dan berkas replikasi |
| GOF_FINAL_SUBMISSION_ | Ringkasan formal q-Weibull untuk pembanding |

```bash
python -m pip install -r requirements.txt
python audit/cek_bootstrap.py --arsip "../arsip_privat" --keluaran hasil/audit_bootstrap.csv
```

Untuk memeriksa langsung tiga berkas, sesuaikan nama dan lokasinya.

```bash
python audit/cek_bootstrap.py --arsip "../arsip_privat/HASIL_BOOTSTRAP_PARAMETRIK_AHABC_RITL_B100_V12(4).zip" "../arsip_privat/HASIL_RITL_LENGKAP_20261129_124627(3).zip" "../arsip_privat/GOF_FINAL_SUBMISSION_20261129_154158(2).zip" --keluaran hasil/audit_bootstrap.csv
```

## Bagian yang diperiksa

1. Program membangkitkan ulang 100 sampel kontinu dengan benih tersimpan. Program mencocokkan sampel pertama, tujuh statistik sampel per replikasi, NLL pada taksiran tersimpan, status, ukuran risiko serta ringkasan persentil. Angka pembangkit dan koefisien B100 di dalam kode disalin dari konfigurasi versi 1.2. Program tidak membuka berkas checkpoint HDF5.
2. Untuk P dan NP, program memeriksa 20.000 berkas MAT dan mencocokkan 67 kolom hasil, dua statistik kecocokan serta diagnostik dengan CSV. Program memeriksa cara memilih minimum dari hasil pencarian tersimpan. Untuk setiap sampel program juga menghitung ulang risiko dari fungsi Beta tak lengkap dan memeriksa premi pada lima tingkat kuantil serta empat target tambahan.
3. Dalam mode lengkap, program membangkitkan ulang 10.000 sampel P dan 10.000 sampel NP dari benih tersimpan. Program menghitung NLL, KS dan AD pada parameter per replikasi yang telah diarsipkan. Toleransi absolut masing-masing sebesar 0,00001, 0,000000001 dan 0,0000001. Tambahkan opsi `--cepat` untuk melewati pembangkitan ulang kedua seri ini. Pemeriksaan berkas MAT dan CSV tetap berjalan.
4. Program menghitung kedua statistik observasi dan membandingkan ringkasan P dengan hasil uji formal. Kolom `nilai_p_P` hanya diisi pada uji P. Kolom `proporsi` berisi frekuensi relatif tanpa koreksi tambah satu. Kolom yang tidak berlaku dibiarkan kosong.

Pemeriksaan ini menggunakan taksiran akhir dan riwayat pencarian yang tersimpan. Program tidak menjalankan ulang iterasi optimisasi MATLAB. Skrip ini khusus untuk tiga seri yang telah selesai dan memiliki momen kedua berhingga. Jika suatu berkas hilang, status tidak valid, atau ada pelanggaran syarat tersebut, pemeriksaan berhenti agar penyebut tidak berubah tanpa penjelasan.

## Hasil verifikasi ulang arsip

Pemeriksaan lengkap memakai Python 3.12.16, NumPy 2.3.5, pandas 2.2.3 dan SciPy 1.17.0. Semua pemeriksaan lulus. Tabel berikut menunjukkan selisih absolut maksimum antara penghitungan ulang dari sampel dan hasil tersimpan pada setiap seri lanjutan.

| Seri | NLL | KS | AD |
|---|---:|---:|---:|
| P | 2,9104 × 10⁻¹⁰ | 3,3307 × 10⁻¹⁶ | 1,2733 × 10⁻¹⁰ |
| NP | 6,6939 × 10⁻¹⁰ | 3,3307 × 10⁻¹⁶ | 1,1278 × 10⁻¹⁰ |

Hasil agregat mode lengkap dan mode cepat identik pada tiga arsip berikut. Nilai SHA-256 mengidentifikasi salinan yang diperiksa. Mengemas ulang berkas ZIP dapat mengubah nilai ini sekalipun isi datanya sama.

| Arsip | SHA-256 |
|---|---|
| B100 v1.2 | `3dfaef9b5a627dc68481a6763bb527d0d003629679e4ba960f3492920d6eee61` |
| Hasil lengkap RITL | `4e543e0ae7c8e225e1836095c55543e1849874e269c68a6a040b7b68ebf8f7ac` |
| GOF final | `cc693944ac00e993efd3852a3cf5aa70066d3cee0617dfbd37ae2c838275be67` |
