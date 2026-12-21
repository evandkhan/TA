#!/usr/bin/env python3
"""Audit baca-saja data RITL, hasil 60 titik awal, kuantil, dan pembulatan.

Python 3.10+ dengan NumPy >=1.22, SciPy, openpyxl, dan cek_skor.py di folder ini.
Contoh pemakaian dari folder skrip
    python cek_data.py --data ../data
Folder data pribadi berisi TB2024_fkrtl_3kolom.xlsx, CSV Data_RITL_FKL48_Rupiah_dan_Juta
dan ZIP HASIL_RITL_LENGKAP_20261129_124627. Akhiran salinan seperti (1) diterima.
Opsi --xlsx, --csv dan --arsip dapat menunjuk berkas secara langsung.
Program hanya mencetak agregat. Tidak ada berkas data yang diekstrak ke disk.
"""
import argparse
from collections import Counter
import csv
from decimal import Decimal, InvalidOperation
from io import BytesIO, StringIO
from math import fsum
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from openpyxl import load_workbook
from scipy.io import loadmat
from scipy.stats import kurtosis, skew
from cek_skor import N, THETA, hitung


def cek(kondisi, pesan):
    if not kondisi:
        raise ValueError(pesan)


def cari(langsung, folder, pola):
    if langsung:
        return langsung
    cocok = list(folder.glob(pola))
    cek(len(cocok) == 1, f"Perlu satu berkas berpola {pola}. Gunakan opsi jalur eksplisit.")
    return cocok[0]


def excel(path):
    wb = load_workbook(path, read_only=True, data_only=True, keep_links=False)
    jumlah, rupiah = Counter(), []
    try:
        # Hanya kolom B dan C. Kolom pengenal tidak diperlukan.
        kolom = wb["DATA"].iter_rows(min_col=2, max_col=3, values_only=True)
        cek(next(kolom) == ("FKL10", "FKL48"), "Posisi FKL10/FKL48 tidak sesuai.")
        for layanan, biaya in kolom:
            cek(layanan in {"RJTL", "RITL"}, "Kategori layanan di luar RJTL/RITL.")
            jumlah[layanan] += 1
            if layanan == "RITL":
                cek(isinstance(biaya, (int, float)) and np.isfinite(biaya)
                    and biaya > 0 and biaya == int(biaya), "Nilai FKL48 RITL tidak sah.")
                rupiah.append(int(biaya))
    finally:
        wb.close()
    cek(jumlah == Counter(RJTL=212055, RITL=N), "Jumlah kunjungan berbeda dari Bab IV.")
    print(f"Excel DATA, total {sum(jumlah.values())}, RJTL {jumlah['RJTL']}, RITL {jumlah['RITL']}.")
    return np.array(rupiah, dtype=np.int64)


def csv_rupiah(path):
    hasil = []
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = csv.reader(f, strict=True)
        kepala = next(rows)
        a, b = kepala.index("FKL48_Rupiah"), kepala.index("Y_juta_Rupiah")
        for row in rows:
            cek(len(row) == len(kepala), "Panjang baris CSV tidak sesuai.")
            try:
                x = int(row[a])
                y = Decimal(row[b].replace(",", "."))
            except (ValueError, InvalidOperation):
                raise ValueError("Nilai nominal tidak dapat dibaca.") from None
            cek(y.is_finite() and x > 0 and y*1000000 == x, "Konversi rupiah tidak cocok.")
            hasil.append(x)
    return np.array(hasil, dtype=np.int64)


def arsip(path):
    dasar = "output/TA45_TAHAP_LANJUT_01/"
    with ZipFile(path) as z:
        def tabel(nama):
            return list(csv.DictReader(StringIO(z.read(dasar+nama).decode("utf-8-sig"))))
        mat = loadmat(BytesIO(z.read(dasar+"TA45_TAHAP_LANJUT_01.mat")),
                      variable_names=["fitQ60", "fitQR"], simplify_cells=True)
        meta = loadmat(BytesIO(z.read("output/TA45_BOOTSTRAP_V2_1/METADATA.mat")),
                       variable_names=["meta"], simplify_cells=True)["meta"]
        return (mat["fitQ60"], mat["fitQR"], meta,
                tabel("TA45_EMPIRICAL_TAIL_BENCHMARK.csv"),
                tabel("TA45_VAR_EMPIRIS_VS_MODEL_60START.csv"),
                tabel("TA45_MLE_QWEIBULL_AUDIT_60START.csv"))


def ringkas(y):
    print("Semua nominal dan urutannya cocok antara Excel, CSV dan meta.y MATLAB.")
    print("Konversi nominal pada kedua kolom CSV cocok tepat pada skala desimal.")
    print(f"Nominal unik = {len(np.unique(y))}, sisanya = {len(y)-len(np.unique(y))}.")
    print("Satuan nominal berikutnya juta rupiah. Satuan variansi (juta rupiah)^2.")
    print(f"Rerata = {y.mean():.12f}, simpangan baku sampel = {y.std(ddof=1):.12f}.")
    print(f"Kemencengan = {skew(y,bias=False):.9f}, kurtosis berlebih = {kurtosis(y,bias=False):.9f}.")
    kuartil = np.quantile(y, [.25, .50, .75], method="linear")
    print("Kuartil tipe 7 =", np.array2string(kuartil, precision=8))


def turunan(y, fit, tabel):
    print("\n2. NLL pada parameter akhir 60 pencarian")
    t = fit["theta"]
    d = fit["startDiagnostics"]
    par = fit["startParameterDiagnostics"]
    cek(d.shape == (60, 5) and par.shape == (60, 3) and len(tabel) == 60, "Dimensi audit 60 awal.")
    cek(np.array_equal(d[:, 0], np.arange(1, 61)), "Urutan awal MAT berbeda.")
    for row, audit, theta in zip(tabel, d, par):
        cek(int(row["Start"]) == audit[0] and int(row["Exitflag"]) == audit[3]
            and int(row["FunctionCount"]) == audit[4], "Diagnostik CSV berbeda.")
        cek(np.allclose([float(row[k]) for k in ("qFinal", "betaFinal", "etaFinal")],
                        theta, rtol=1e-13, atol=1e-13), "Parameter akhir CSV berbeda.")
        cek(abs(float(row["NLL_Final"])-audit[2]) < 1e-7, "NLL akhir CSV berbeda.")
    nll = np.array([hitung(y, p)[0] for p in par])
    selisih = np.max(np.abs(nll-d[:, 2]))
    cek(selisih < 1e-5, "Selisih NLL akhir mencapai toleransi.")
    valid = np.isfinite(d[:, 2]) & (d[:, 2] < 1e99)
    konvergen = valid & (d[:, 3] > 0)
    terbaik = np.argmin(np.where(valid, d[:, 2], np.inf))
    dekat = konvergen & (np.abs(d[:, 2]-d[terbaik, 2]) <= 1e-5)
    cek(terbaik+1 == fit["bestStart"] and np.array_equal(par[terbaik], t)
        and d[terbaik, 2] == fit["NLL"], "Titik terbaik tersimpan tidak konsisten.")
    cek(np.array_equal(dekat, konvergen & (np.abs(nll-nll.min()) <= 1e-5)),
        "Klasifikasi dekat minimum berubah.")
    print(f"MAT dan CSV cocok. Jumlah awal = {len(d)}, konvergen = {konvergen.sum()}, "
          f"dekat minimum = {dekat.sum()}, tidak konvergen = {(~konvergen).sum()}.")
    print(f"Selisih mutlak terbesar antara NLL hitung ulang dan NLL akhir arsip = {selisih:.6e}.")
    print(f"Indeks titik awal dengan NLL tersimpan terendah = {terbaik+1} (indeks mulai dari 1).")
    print("Tidak ada optimisasi ulang. Penjumlahan numerik dapat mengubah urutan nilai yang sangat dekat.")
    print("\n3. Pemeriksaan lokal fitQ60")
    print("Parameter arsip (q, beta, eta) =", np.array2string(t, precision=16))
    n, g, H = hitung(y, t)
    print(f"NLL tersimpan = {fit['NLL']:.12f}, hitung ulang = {n:.12f}, "
          f"selisih mutlak = {abs(n-fit['NLL']):.6e}.")
    print(f"AIC = {2*n+6:.8f}, BIC = {2*n+3*np.log(len(y)):.8f}.")
    print("Koordinat turunan (q, beta, ln eta). ell = log-likelihood.")
    print("Skor total ell =", np.array2string(g*len(y), precision=12))
    print("Skor ell per pengamatan =", np.array2string(g, precision=12))
    print("Hessian total ell =\n", np.array2string(H, precision=9, floatmode="fixed"))
    eig = np.linalg.eigvalsh(H)
    print("Nilai eigen Hessian ell =", np.array2string(eig, precision=9))
    print("Nilai eigen Hessian NLL =", np.array2string(-eig[::-1], precision=9))
    cek(np.max(np.abs(g)) < 2e-7 and eig[-1] < 0, "Periksa stasioneritas lokal.")
    print("Skor kecil dan kelengkungan mendukung maksimum lokal ell. Tidak ada jaminan maksimum global.")
    cek(np.array_equal(np.round(t, 12), THETA), "Pembulatan fitQ60 berubah.")
    n12, g12, H12 = hitung(y, THETA)
    print(f"Parameter dibulatkan 12 desimal, NLL = {n12:.12f}.")
    print("Skor ell per pengamatan pada 12 desimal =", np.array2string(g12, precision=12))
    print(f"Perubahan maksimum elemen Hessian akibat pembulatan parameter = {np.max(np.abs(H12-H)):.6e}.")


def logsurv(y, t):
    q, b, eta = t
    cek(1 < q < 2, "Rumus ini memerlukan 1 < q < 2.")
    return -(2-q)/(q-1)*np.log1p((q-1)*(y/eta)**b)


def gof(x, t):
    print("\n4. Kecocokan q-Weibull pada fitQ60 dengan data asli")
    y = np.sort(x)/1e6
    n = len(y)
    u, cnt = np.unique(x, return_counts=True)
    leq = cnt.cumsum()/n
    less = (cnt.cumsum()-cnt)/n
    flo = -np.expm1(logsurv((u-.5)/1e6, t))
    fhi = -np.expm1(logsurv((u+.5)/1e6, t))
    diskret = max((leq-fhi).max(), (flo-less).max())
    ls = logsurv(y, t)
    F = -np.expm1(ls)
    i = np.arange(1, n+1)
    kontinu = max((i/n-F).max(), (F-(i-1)/n).max())
    ad = -n-np.mean((2*i-1)*(np.log(F)+ls[::-1]))
    print(f"KS diskret = {diskret:.12f}, KS kontinu = {kontinu:.12f}, AD = {ad:.12f}.")
    cek(round(diskret, 9) == 0.039283625 and round(ad, 9) == 59.817553095,
        "Statistik observasi berbeda dengan lampiran.")
    print("Nilai-p memerlukan keluaran simulasi parametrik. Bagian ini menghitung statistik observasi.")


def kuantil(p, t):
    q, b, eta = t
    return eta*(np.expm1(-(q-1)*np.log1p(-p)/(2-q))/(q-1))**(1/b)


def ekor(y, t, tr, empiris, model):
    print("\n5. Kuantil tipe 7 dan fraksi pembayaran terbesar")
    print("m = N(1-p), k = lantai(m). Ambil k nilai terbesar dan bobot m-k pada nilai berikutnya.")
    print("Bagi jumlah tertimbang dan jumlah kuadrat deviasi tertimbang dengan m.")
    print("Rerata ini merupakan ES empiris. Rerata bersyarat ketat di atas VaR dapat berbeda.")
    print("p       m        VaR_emp      Rerata_ekor    Variansi_ekor    VaR_qW       VaR_pembulatan   Galat_qW(%)")
    urut = np.sort(y)[::-1]
    cek(len(empiris) == len(model) == 5, "Jumlah tingkat kepercayaan arsip berubah.")
    galat = []
    for p, row, mod in zip((.90, .95, .975, .99, .995), empiris, model):
        cek(float(row["Confidence"]) == float(mod["Confidence"]) == p, "Urutan kuantil arsip.")
        m = float(len(y)*(1-Decimal(str(p))))
        k = int(m)
        sisa = m-k
        v = np.quantile(y, p, method="linear")
        mu = (fsum(urut[:k])+sisa*urut[k])/m
        tv = (fsum((urut[:k]-mu)**2)+sisa*(urut[k]-mu)**2)/m
        q, qr = kuantil(p, t), kuantil(p, tr)
        err = 100*(q/v-1)
        print(f"{p:.3f} {m:8.2f} {v:13.8f} {mu:14.8f} {tv:16.8f} {q:13.8f} {qr:16.8f} {err:12.6f}")
        for calc, raw in [(m, row["EquivalentTailCount"]), (v, row["EmpiricalVaR_juta"]),
                          (mu, row["EmpiricalTopTailMean_juta"]), (tv, row["EmpiricalTopTailVariance_juta2"]),
                          (np.sqrt(tv), row["EmpiricalTopTailSD_juta"]), (v, mod["EmpiricalVaR_juta"]),
                          (q, mod["VaR_Continuous_juta"]), (qr, mod["VaR_Rounded_juta"]),
                          (err, mod["ErrorContinuousPercent"]), (100*(qr/v-1), mod["ErrorRoundedPercent"])]:
            galat.append(abs(calc-float(raw)))
    cek(max(galat) < 1e-8, "Ringkasan ekor berbeda dari dua tabel arsip.")
    print(f"Selisih mutlak terbesar dari {len(galat)} angka pada dua tabel arsip = {max(galat):.4e}.")


def nll_interval(x, t):
    # Massa = S(lo) - S(hi), dengan hi-lo satu rupiah. Gunakan eksponen
    # relatif untuk mencegah pembatalan bila S(lo) dan S(hi) sangat dekat.
    q, b, eta = t
    lo = (x-.5)/1e6
    A = (q-1)*(lo/eta)**b
    beda_log = -(2-q)/(q-1)*np.log1p(A/(1+A)*np.expm1(b*np.log1p(1.e-6/lo)))
    return -fsum(logsurv(lo, t)+np.log(-np.expm1(beda_log)))


def bulat(x, fit, fitr):
    print("\n6. Sensitivitas terhadap interval pembulatan satu rupiah")
    t, tr = fit["theta"], fitr["theta"]
    d = fitr["startDiagnostics"]
    print(f"fitQR tersimpan, jumlah awal = {len(d)}, konvergen = {(d[:,3]>0).sum()}.")
    print("Parameter fitQR =", np.array2string(tr, precision=16))
    print("Perubahan absolut (q, beta, eta) =", np.array2string(abs(tr-t), precision=10))
    print("Perubahan relatif absolut (%) =", np.array2string(100*abs(tr/t-1), precision=10))
    for label, p in [("fitQ60", t), ("fitQR", tr)]:
        q, b, _ = p
        print(f"{label}, tau = {b*(2-q)/(q-1):.12f}, q2*-q = {(2*b+2)/(b+2)-q:.12f}.")
    nr = nll_interval(x, tr)
    print(f"NLL interval fitQR tersimpan = {fitr['NLL']:.12f}, hitung ulang = {nr:.12f}.")
    print(f"Selisih mutlak NLL interval = {abs(nr-fitr['NLL']):.6e}.")
    cek(abs(nr-fitr["NLL"]) < 1e-5, "Selisih NLL interval melampaui toleransi.")
    print("NLL massa interval dan NLL kepadatan menggunakan satuan berbeda.")
    print("Pengurangan N ln(10^6) mengoreksi lebar satu rupiah pada skala juta rupiah.")
    print(f"Pada fitQ60, NLL interval terkoreksi = {nll_interval(x,t)-len(x)*np.log(1e6):.12f}.")
    print(f"Pada fitQR, NLL interval terkoreksi = {nr-len(x)*np.log(1e6):.12f}.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=Path("data"))
    for opsi in ("--xlsx", "--csv", "--arsip"):
        p.add_argument(opsi, type=Path)
    a = p.parse_args()
    print("1. Pemeriksaan jumlah kunjungan dan satuan")
    x = excel(cari(a.xlsx, a.data, "TB2024_fkrtl_3kolom*.xlsx"))
    xcsv = csv_rupiah(cari(a.csv, a.data, "Data_RITL_FKL48_Rupiah_dan_Juta*.csv"))
    cek(np.array_equal(x, xcsv), "Nominal atau urutan CSV dan Excel berbeda.")
    print(f"Jumlah nominal RITL = Rp{int(x.sum())}.")
    y = x/1e6
    fit, fitr, meta, emp, mod, tabel = arsip(cari(a.arsip, a.data, "HASIL_RITL_LENGKAP_20261129_124627*.zip"))
    cek(np.array_equal(y, meta["y"]), "Data dan urutan METADATA.mat berbeda.")
    cek(np.array_equal(fit["theta"], meta["theta"]), "Parameter acuan bootstrap berbeda.")
    ringkas(y)
    turunan(y, fit, tabel)
    gof(x, fit["theta"])
    ekor(y, fit["theta"], fitr["theta"], emp, mod)
    bulat(x, fit, fitr)
    print("\nSemua pemeriksaan data dan hasil tersimpan di atas lulus.")
    print("Audit ini tidak memeriksa identitas peserta, mengulang pencarian AHABC,")
    print("menjalankan optimisasi dari awal, atau membangkitkan sampel bootstrap.")


if __name__ == "__main__":
    main()
