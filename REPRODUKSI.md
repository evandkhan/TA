# Urutan reproduksi dan batas pemeriksaan

## 1. Cek tanpa akses ke data

Buka folder yang berisi [README](../README.md). Gunakan salinan kerja tersendiri. Contoh berikut memakai Windows Command Prompt dengan Python 3.12 dan menyimpan lingkungan di luar folder kode.

```bat
py -3.12 -m venv ..\venv-ritl
..\venv-ritl\Scripts\activate.bat
python -m pip install -r requirements.txt
python jalankan.py --lengkap
```

Pada macOS atau Linux gunakan terminal.

```bash
python3 -m venv ../venv-ritl
source ../venv-ritl/bin/activate
python -m pip install -r requirements.txt
python jalankan.py --lengkap
```

Jika menjalankan perintah satu per satu, tetap gunakan direktori utama repositori. Hindari opsi optimisasi Python `-O` karena sebagian pemeriksaan memakai `assert`. Setelah selesai, jalankan `deactivate`. Perbedaan waktu pembuatan dan fon dapat mengubah berkas PDF tanpa mengubah angka.

| Tahap | Masukan | Pemeriksaan |
|---|---|---|
| `matlab/cek_sumber.py` | Sumber tersimpan dan manifest lokal | 36 berkas MATLAB dipertahankan dalam bentuk aslinya. Dua program baru dijelaskan pada [panduan MATLAB](MATLAB.md). |
| `premi.py` | Taksiran utama, koefisien, P dan NP | Dua premi pada 5 tingkat dan 4 target menghasilkan 40 nilai. Program juga menghitung selisih dalam setiap pasangan replikasi. |
| `grafik.py` | Hasil perhitungan dan ringkasan observasi | Empat gambar PDF untuk 4.7. Hitungan kunjungan bersumber dari audit privat yang disimpan dalam bentuk agregat. |
| `python -m unittest discover -s tests -v` | Contoh sintetis dan angka acuan | Integrasi langsung, batas momen, perubahan satuan, kalibrasi, hasil empiris dan interval. |
| `audit/uji_nll.py`, `verifikasi/cek_pencarian.py` | Kasus uji dan riwayat pencarian | Fungsi tujuan dan ringkasan variasi pencarian. |
| Mode `--lengkap` | Parameter sintetis dan jejak pencarian | 8.192 perbandingan galat TCE dan TV serta grafik NLL. |

## 2. Periksa arsip dengan hak akses yang sesuai

Letakkan berkas asli di folder saudara bernama `arsip-privat`. Tidak perlu mengekstrak ZIP hasil. Gunakan satu salinan untuk tiap pola nama. Perintah berikut saling terpisah. Lewati baris jika berkas yang diperlukan tidak tersedia.

| Kode | Berkas privat yang diperlukan |
|---|---|
| A | `HASIL_RITL_LENGKAP_20261129_124627*.zip` |
| B | `HASIL_BOOTSTRAP_PARAMETRIK_AHABC_RITL_B100_V12*.zip` |
| C | `GOF_FINAL_SUBMISSION_*.zip` |
| D | `Paket_Bootstrap_Parametrik_AHABC_RITL_v1_2*.zip` |
| E | `PAKET_BUKTI_EKSEKUSI_RITL_*.zip` |
| F | `TB2024_fkrtl.xlsx` |
| G | `TB2024_fkrtl_3kolom*.xlsx` dan `Data_RITL_FKL48_Rupiah_dan_Juta*.csv` |

```bash
# A. NLL, status, ambang, jumlah pelampauan, besaran empiris dan Hessian
python audit/cek_observasi.py --arsip "../arsip-privat" --keluaran hasil/audit_observasi.csv
python verifikasi/cek_pencarian.py --arsip "../arsip-privat"
python audit/estimasi_60.py --arsip "../arsip-privat"

# A, B, C. Tiga seri bootstrap dan keluaran uji kecocokan
python audit/cek_bootstrap.py --arsip "../arsip-privat" --keluaran hasil/audit_bootstrap.csv

# A, D. Kecocokan berkas sumber
python matlab/cek_sumber.py --arsip "../arsip-privat"

# F. Rentang pengamatan dan jumlah kunjungan
python audit/cek_kunjungan.py "../arsip-privat/TB2024_fkrtl.xlsx"

# A, G. Urutan nominal pada lembar kerja, CSV dan arsip MATLAB
python audit/cek_data.py --data "../arsip-privat"

# E. Lingkungan nilai optimum. Sesuaikan akhiran nama jika perlu
python audit/cek_sekitar.py "../arsip-privat/PAKET_BUKTI_EKSEKUSI_RITL_20261130.zip"

# A, B, E. Pemeriksaan tambahan lintas arsip, termasuk checkpoint
python audit/cek_replikasi.py "../arsip-privat"
```

Gunakan `--cepat` pada `cek_bootstrap.py` hanya jika hendak melewati pembangkitan ulang P dan NP. [Panduan bootstrap](BOOTSTRAP.md) memuat toleransi numerik dan cara menentukan persentil. Perintah lengkap membaca 20.000 berkas MAT dan membangkitkan ulang tiga seri sampel. Ia mengevaluasi NLL pada parameter tersimpan. Sesudah mengganti ringkasan hasil audit, buat ulang grafik dengan `python grafik.py`.

## 3. Bedakan hasil arsip dan pengujian tambahan

- Pada data tetap, 400 percobaan AHABC memeriksa variasi akibat perubahan benih acak. Riwayat terbaik dan titik akhir telah diperiksa. Mengulang optimisasi penuh memerlukan MATLAB serta data privat.
- Uji independen `audit/estimasi_60.py` memakai Nelder–Mead SciPy dan 60 titik awal tersimpan. NLL terbaik sekitar 54.335,95504135, berbeda kurang dari 0,000001 dari hasil utama. Kedua implementasi memiliki 56 titik layak dan konvergen. Dalam toleransi 0,00001 dari minimum, pengujian SciPy memberi 54 titik dan catatan MATLAB memberi 53. Kriteria berhenti dan aritmetika dapat memengaruhi lintasan. Naskah melaporkan catatan MATLAB.
- Untuk 99%, angka utama TSDP dari fitQ60 adalah 54,895485214 juta. Konfigurasi pembangkit B100 menghasilkan 54,895503504 juta. Perbedaan kecil tersebut melintasi batas pembulatan ke tiga desimal. Gunakan 54,895 untuk tabel utama dan 54,896 hanya untuk konfigurasi awal.
- Dua berkas baru MATLAB, `demo_premi.m` dan `analisis_lokal.m`, belum diuji di MATLAB. Jalur 60 titik disusun ulang dari catatan yang tersedia. Selisih dua byte pada catatan ukuran program utama B100 historis masih terbuka. Lihat [daftar sumber dan perbedaan versi](MATLAB.md).
- Periksa [catatan numerik](VERIFIKASI.md) sebelum memakai keluaran skrip integrasi percobaan lama. Perbandingan acuan untuk kuadratur menggunakan bentuk tertutup dan evaluasi presisi tinggi. Hasil pemeriksaan pada sampel yang sama tidak menjamin kecocokan model pada periode berbeda.
