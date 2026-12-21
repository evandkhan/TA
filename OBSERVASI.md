# Pemeriksaan pembayaran dan angka Subbab 4.7

[Ringkasan lima skenario](../hasil/audit_observasi.csv) memuat hasil hitung ulang. [Skrip pemeriksaan](../audit/cek_observasi.py) bekerja pada arsip privat yang disediakan pemilik data. Pembaca bisa memeriksa hubungan antarnilai pada CSV agregat tanpa mengakses catatan kunjungan.

## Menjalankan pemeriksaan

Gunakan Python 3.10 atau lebih baru, NumPy 1.22 atau lebih baru, dan SciPy. Dari direktori utama repositori, jalankan perintah berikut. Sesuaikan lokasi folder privat yang berada di luar repositori.

```bash
python -m pip install -r requirements.txt
python audit/cek_observasi.py --arsip "../arsip-pribadi" --keluaran hasil/audit_observasi.csv
```

Folder privat harus memuat tepat satu arsip dengan pola `HASIL_RITL_LENGKAP_20261129_124627*.zip`. Jika terdapat beberapa versi, isi `--arsip` dengan nama lengkap satu ZIP beserta lokasinya. Gunakan hanya berkas asli yang tepercaya. Skrip membaca anggota ZIP di memori. Ia tidak menyimpan ulang pengamatan individual. Bila pemeriksaan gagal, skrip berhenti sebelum menulis hasil baru. CSV lama di lokasi tujuan mungkin masih ada.

## Sumber dan batas pemeriksaan

| Berkas di dalam arsip | Peran |
|---|---|
| `output/TA45_BOOTSTRAP_V2_1/TA45_GOF_AUDIT_BUNDLE.zip` | Menyediakan satu kolom pembayaran dalam juta rupiah di `OBSERVED_Y.csv`. |
| `output/TA45_BOOTSTRAP_V2_1/METADATA.mat` | Memeriksa kesamaan nilai, urutan, dan parameter acuan. |
| `output/TA45_TAHAP_LANJUT_01/TA45_TAHAP_LANJUT_01.mat` | Menyediakan objek `fitQ60` beserta hasil akhir 60 pencarian. |
| `output/TA45_TAHAP_LANJUT_01/TA45_EMPIRICAL_TAIL_BENCHMARK.csv` | Menyediakan kuantil, bobot, rerata, variansi, dan simpangan baku empiris pembanding. |
| `output/TA45_BOOTSTRAP_V2_1/POINT_ESTIMATE.csv` dan `LOADING.csv` | Menyediakan ukuran risiko model, koefisien dan premi pembanding. |
| `output/TA45_BOOTSTRAP_V2_1/P/GOF.csv` | Menyediakan KS dan AD observasi pembanding. |

Kesamaan dua salinan vektor pembayaran menguji konsistensi arsip. Identitas peserta, pemilahan data pelayanan awal dan keterkaitan antarperawatan tidak dapat dinilai dari satu kolom pembayaran. Pemeriksaan ini tidak menjalankan ulang optimisasi atau simulasi.

## Dari nominal kunjungan ke ekor sampel

Sebanyak 23.616 pembayaran berjumlah Rp130.389.831.871. Nilai rata-rata mencapai Rp5,521 juta per kunjungan dan median Rp4,081 juta. Semua nominal pada tabel berikut dalam juta rupiah. Persentase nominal menggunakan jumlah pembayaran seluruh sampel sebagai penyebut.

| Tingkat | VaR model | Banyak yang melampauinya | Persentase kunjungan | Kuantil sampel | Rerata fraksi teratas | Persentase nominal fraksi teratas |
|---:|---:|---:|---:|---:|---:|---:|
| 90% | 8,926 | 1.948 | 8,249% | 8,013 | 20,030 | 36,277% |
| 95% | 12,394 | 1.208 | 5,115% | 12,540 | 30,373 | 27,506% |
| 97,5% | 17,180 | 816 | 3,455% | 21,178 | 44,488 | 20,144% |
| 99% | 26,438 | 427 | 1,808% | 40,994 | 68,379 | 12,385% |
| 99,5% | 36,626 | 281 | 1,190% | 62,046 | 86,407 | 7,825% |

Tiga pertanyaan memberi tiga rata-rata yang berbeda pada tingkat 99%.

1. **Berapa rerata pada ambang model?** Ada 427 pembayaran yang melebihi VaR model Rp26,438 juta. Jumlahnya Rp22.415.701.900 atau 17,191% dari total nominal. Rerata pengamatan itu Rp52,496 juta. Pada ambang yang sama, model memberi TCE Rp49,906 juta.
2. **Berapa rerata untuk tepat 1% massa teratas?** Urutkan pembayaran dari terbesar. Bobotnya 236,16, sehingga 236 pengamatan pertama berbobot satu dan pengamatan berikutnya berbobot 0,16. Jumlah tertimbang setara Rp16.148.479.340, sekitar 12,385% dari total. Rerata tertimbang atau ES empiris mencapai Rp68,379 juta. Bobot pecahan adalah cara menghitung proporsi, sementara jumlah kunjungan selalu bulat.
3. **Berapa rerata yang secara ketat melampaui kuantil empiris?** Kuantil tipe 7 pada tingkat 99% bernilai Rp40,994 juta. Sebanyak 236 nilai melebihinya dan dua tepat sama. Rerata dari 236 nilai yang lebih besar ialah Rp68,398 juta.

Kuantil tipe 7 menginterpolasi dua nilai urutan di sekitar posisi $1+(n-1)p$ pada data menaik. Untuk ES empiris, skrip menetapkan $m=n(1-p)$ dan membobot $\lfloor m\rfloor$ nilai terbesar dengan satu serta nilai berikutnya dengan sisa $m-\lfloor m\rfloor$. Variansi empiris membagi jumlah kuadrat deviasi tertimbang dengan $m$. Semua hitungan pelampauan memakai tanda ketat $>$ dan angka sebelum pembulatan tampilan.

## Pemeriksaan model dan premi

Skrip menghitung ulang NLL pada 60 titik akhir tersimpan. Sebanyak 56 pencarian berstatus konvergen, dan 53 di antaranya memiliki selisih NLL paling besar $10^{-5}$ terhadap minimum yang teramati. NLL acuan sebesar 54.335,95504135. Untuk memeriksa Hessian, skrip menghitung turunan gradien NLL dengan metode langkah kompleks pada koordinat $(q,\beta,\ln\eta)$ dan langkah $10^{-20}$. Komponen terbesar dari skor log-likelihood per kunjungan secara mutlak sekitar $1{,}05\times10^{-7}$. Nilai eigen Hessian NLL total ialah 525,500, 38.249,561 dan 408.135,972. Pemeriksaan ini mendukung dugaan minimum lokal. Kesimpulan mengenai optimum global membutuhkan bukti lain.

Skrip menghitung KS diskret pada kedua sisi lompatan distribusi empiris dengan batas setengah rupiah. Statistik AD memakai peluang kontinu pada nominal yang tercatat. KS sebesar 0,039283625 dan AD sebesar 59,817553095 sesuai dengan arsip P. Nilai-p memerlukan hasil replikasi pada [pemeriksaan bootstrap](BOOTSTRAP.md).

Untuk parameter acuan $1<q<2$, tulis $c=(2-q)/(q-1)$ dan $z=[1+(q-1)(x/\eta)^\beta]^{-1}$. Momen parsial di atas $x$ dihitung menggunakan fungsi Beta tak lengkap bawah.

$$
M_r(x) = c\left[\frac{\eta}{(q-1)^{1/\beta}}\right]^r
B_z\left(c-\frac{r}{\beta},1+\frac{r}{\beta}\right), \qquad r=0,1,2.
$$

Rumus ini memerlukan $c>r/\beta$. Karena SciPy menghitung fungsi Beta tak lengkap teratur melalui `betainc`, skrip mengalikannya dengan fungsi Beta lengkap. Pada ambang $v_p$ berlaku $M_0(v_p)=1-p$. Maka $\mu_p=M_1(v_p)/(1-p)$ dan $TV_p=M_2(v_p)/(1-p)-\mu_p^2$.

Pada setiap target $L$ dalam fraksi 0, 0,05, 0,10 dan 0,20, koefisien $a=L\mu_{0{,}95}/TV_{0{,}95}$ dan $b=L\mu_{0{,}95}/\sqrt{TV_{0{,}95}}$ dipertahankan pada lima tingkat kepercayaan. Skrip memeriksa 40 nilai premi dan menampilkan pasangan untuk target 10% di CSV. Pada 99%, TVP Rp60,541 juta dan TSDP Rp54,895 juta. Data memuat 121 pembayaran di atas TVP dan 136 di atas TSDP. Kedua hitungan ini hanya perbandingan deskriptif terhadap nominal hasil rumus. Keduanya tidak menentukan tingkat kepercayaan baru atau kecukupan tarif.

Untuk memeriksa pengaruh bagian distribusi di atas maksimum sampel $y_M$, skrip menghitung

$$
C_M=\frac{M_2(y_M)-2\mu_p M_1(y_M)+\mu_p^2M_0(y_M)}{1-p}.
$$

Pada 99%, peluang bersyarat model di atas maksimum sampel mencapai 1,619% di dalam ekor, sedangkan kontribusinya terhadap TV mencapai 93,672%. Kontribusi ini mewakili sekitar Rp9,962 juta dari tambahan TVP Rp10,635 juta. Proporsi tersebut tidak langsung berlaku untuk tambahan TSDP karena akar kuadrat bekerja pada total variansi. Ekstrapolasi di atas maksimum sampel sangat memengaruhi hasil.

## Membaca keluaran

- `var_emp` dan `var_model` adalah VaR. `tv_emp` dan `tv` adalah variansi dengan satuan (juta rupiah)². `total_rp` dinyatakan dalam rupiah. Seluruh nominal lainnya menggunakan juta rupiah.
- Akhiran `_pct` menyatakan persen. `n_di_atas_*` menyatakan jumlah kunjungan yang melewati nominal pembanding secara ketat. `massa` menunjukkan bobot fraksi teratas.
- Setiap baris mewakili satu tingkat kepercayaan. Ringkasan sampel, skor, nilai eigen, KS dan AD berlaku pada satu data dan satu taksiran yang sama. Jangan menjumlahkan kolom-kolom itu antarbaris.
- Toleransi absolut untuk NLL sebesar $10^{-5}$, untuk koefisien dan peluang ekor $10^{-12}$, serta untuk pembanding utama lainnya $10^{-8}$. Angka terakhir dapat berubah akibat representasi numerik. Perhitungan menggunakan parameter presisi penuh dari `fitQ60`.
