# Premi berbasis risiko ekor pada klaim rawat inap

**Evand Khan | Sains Aktuaria, Institut Teknologi Sepuluh Nopember**

Berapa rata-rata pembayaran ketika klaim rawat inap melampaui ambang tinggi? Seberapa besar penilaian risiko berubah jika aktuaris memakai variansi atau simpangan baku sebagai dasar tambahan? Repositori ini menghubungkan penurunan momen parsial ekor distribusi *q*-Weibull dengan perhitungan dan pembahasan Bab IV tugas akhir.

Analisis mencakup 23.616 kunjungan Rawat Inap Tingkat Lanjutan (RITL) dari Data Sampel Kontekstual Tuberkulosis BPJS Kesehatan tahun 2024. Satu peserta dapat memiliki beberapa kunjungan. Seluruh angka uang dalam program memakai **juta rupiah per kunjungan**, kecuali jika kolom menyebut rupiah. Variansi memakai kuadrat juta rupiah.

## Mulai dari angka utama

| Tingkat | VaR | TCE | Tambahan TVP | TVP | Tambahan TSDP | TSDP |
|---|---:|---:|---:|---:|---:|---:|
| 90% | 8,926 | 16,890 | 1,220 | 18,110 | 1,690 | 18,580 |
| 95% | 12,394 | 23,410 | 2,341 | 25,751 | 2,341 | 25,751 |
| 99% | 26,438 | 49,906 | 10,635 | **60,541** | 4,990 | **54,895** |
| 99,5% | 36,626 | 69,137 | 20,410 | 89,547 | 6,912 | 76,049 |

Target tambahan 10% dari TCE berlaku pada **95%**. Sesudah kalibrasi, koefisien tetap. Setiap angka dibulatkan sendiri dari [nilai lengkap](hasil/premi.csv). Pada 99%, selisih kedua premi sebelum pembulatan mencapai 5,645483 juta. Mengurangkan angka yang sudah dibulatkan dapat menghasilkan perbedaan pada desimal terakhir.

Pada 99%, model memperkirakan satu dari setiap 100 kunjungan melampaui Rp26,438 juta secara rata-rata. Rata-rata **seluruh pembayaran** dalam kelompok itu mencapai Rp49,906 juta. Nilai *Tail Variance Premium* (TVP) menggunakan tambahan yang sebanding dengan variansi ekor. *Tail Standard Deviation Premium* (TSDP) menggunakan simpangan bakunya. Keduanya menilai risiko yang sama sehingga dipilih sebagai alternatif dan tidak dijumlahkan.

Pada sampel, 427 kunjungan (1,81%) melampaui ambang model. Rata-rata 1% massa pembayaran tertinggi secara empiris mencapai Rp68,379 juta. Model juga mengaitkan 93,67% variansi ekornya dengan pembayaran di atas nilai terbesar dalam sampel. Karena uji kecocokan absolut menolak model, hasil ini perlu dibaca sebagai ilustrasi risiko bersyarat. Penetapan iuran memerlukan informasi tambahan tentang frekuensi, eksposur, manfaat dan biaya.

## Jalankan tanpa data individual

Ekstrak ZIP, buka terminal di folder yang memuat README ini dan gunakan Python 3.10 atau lebih baru. Pengujian dilakukan dengan Python 3.12. Disarankan memakai lingkungan virtual terpisah. Untuk Windows, lihat [cara menyiapkan lingkungan](docs/REPRODUKSI.md).

```bash
python -m pip install -r requirements.txt
python jalankan.py
```

Untuk menyertakan seluruh 1.024 ukuran partisi pada empat skenario *q* serta membuat grafik jejak NLL, jalankan perintah berikut sebagai pengganti baris kedua.

```bash
python jalankan.py --lengkap
```

Program memeriksa sumber MATLAB, menghitung ulang momen dan premi, mengolah pasangan bootstrap, membuat empat gambar, menjalankan uji otomatis dan memeriksa rekaman pencarian. Ketika berhasil, program menampilkan pesan kelulusan dan keluar dengan status 0. Hasil tabel dan gambar di direktori kerja ditulis ulang. Simpan salinan bersih jika hendak membandingkan sebelum dan sesudah.

Perintah tersebut memakai angka acuan, ringkasan observasi dan hasil estimasi per replikasi yang disertakan. Perintah ini tidak mengakses data peserta atau menjalankan kembali 400 optimisasi dan 20.100 estimasi bootstrap. Pemilik data berizin dapat mengikuti [jalur audit privat](docs/REPRODUKSI.md). Untuk mencoba perhitungan di MATLAB, lihat [demo dan urutan analisis](docs/MATLAB.md).

## Telusuri hasil melalui pertanyaan

| Pertanyaan | Sumber dan keluaran |
|---|---|
| Bagaimana rumus menjadi angka premi? | [premi.py](premi.py), [tabel 20 skenario](hasil/premi.csv), [uji otomatis](tests/test_premi.py) |
| Bagaimana hubungan 95% dan 99%? | [Ilustrasi 100 kunjungan](gambar/47_kunjungan.pdf) dan [komponen premi](gambar/47_komponen.pdf) |
| Seberapa sering pembayaran melampaui ambang dan premi? | [Grafik pelampauan](gambar/47_pelampauan.pdf), [hitungan sampel](hasil/audit_observasi.csv) dan [definisi kolom](docs/OBSERVASI.md) |
| Mengapa TV model besar? | [Kontribusi di atas maksimum](gambar/47_kontribusi.pdf), [dekomposisi](hasil/di_atas_maksimum.csv), [sensitivitas q](hasil/sensitivitas_q.csv) |
| Apakah urutan kedua premi konsisten? | [Selisih berpasangan](hasil/interval_99.csv), [tiga seri bootstrap](docs/BOOTSTRAP.md) dan [rekap audit](hasil/audit_bootstrap.csv) |
| Bagaimana hasil berubah menurut pilihan distribusi? | [Empat model pada 99%](hasil/empat_model_99.csv) dan [ringkasan kecocokan](acuan/GOF.csv) |
| Bagaimana memeriksa integrasi, AHABC dan NLL? | [Verifikasi Bab 4.4 dan 4.5](docs/VERIFIKASI.md), [pemeriksaan observasi dan Hessian](docs/OBSERVASI.md) |
| Di mana program asli dan mana yang disusun kembali? | [Manifest sumber](matlab/manifest_sumber.csv), [catatan MATLAB](docs/MATLAB.md) dan [batas reproduksi](docs/REPRODUKSI.md) |

## Dari momen ke kedua premi

Untuk ambang $v_p=F^{-1}(p)$ pada distribusi kontinu, definisikan $M_r(v_p)=\int_{v_p}^{\infty}y^r f(y)\,dy$. Densitas bernilai nol di luar dukungannya. Dengan $M_0=1-p$, hitung

$$\mathrm{TCE}=\frac{M_1}{1-p},\qquad \mathrm{TV}=\frac{M_2}{1-p}-\mathrm{TCE}^2,\qquad \mathrm{TSD}=\sqrt{\mathrm{TV}}.$$

$$\mathrm{TVP}=\mathrm{TCE}+a\,\mathrm{TV},\qquad \mathrm{TSDP}=\mathrm{TCE}+b\,\mathrm{TSD}.$$

Koefisien $a$ bersatuan kebalikan juta rupiah dan $b$ tanpa satuan. Untuk target $c$, gunakan $a=c\,\mathrm{TCE}_{0.95}/\mathrm{TV}_{0.95}$ dan $b=c\,\mathrm{TCE}_{0.95}/\mathrm{TSD}_{0.95}$. Ketika $q>1$, momen kedua berhingga jika $q<(2\beta+2)/(\beta+2)$. Pemeriksaan batas ini mendahului perhitungan tambahan positif.

## Data dan rujukan

Berkas di [acuan](acuan) memuat angka model, ringkasan sampel dan hasil per replikasi. Satu baris B100, P atau NP mewakili satu estimasi atas satu sampel ulang. Data pelayanan individual dan berkas asli yang memuatnya tidak disertakan. Jangan menambahkan arsip privat ke repositori atau ke laporan masalah. Periksa ketentuan pemanfaatan data dan hak berbagi kode sebelum membuka akses publik.

- Furman, E. dan Landsman, Z. (2006). [Tail Variance Premium with Applications for Elliptical Portfolio of Risks](https://doi.org/10.2143/AST.36.2.2017929). *ASTIN Bulletin*, 36(2), khususnya hlm. 440–441, persamaan (2.1) dan (2.3).
- Xu dkk. (2017). [Distribusi q-Weibull dan pencarian parameter menggunakan AHABC](https://doi.org/10.1016/j.ress.2016.10.012). *Reliability Engineering & System Safety*. Perincian model dan algoritma terdapat pada hlm. 94–98.

Untuk merujuk hasil perhitungan, catat versi atau identitas commit yang dipakai, skenario, tingkat kepercayaan, serta nama berkas.
