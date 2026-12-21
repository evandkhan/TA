#!/usr/bin/env python3
"""Uji pendamping NLL dan ringkasan RITL, tanpa data individual.

Gunakan Python 3.10+ dan NumPy. Tempatkan cek_skor.py di folder yang sama.
    python uji_nll.py
Uji dasar memakai angka yang disalin dari tabel Bab III, Bab IV dan lampiran.
Program ini tidak menjalankan kode MATLAB atau menaksir ulang parameter RITL.
"""
import argparse
import ast
from decimal import Decimal as D, localcontext
from hashlib import sha256
from math import ceil, exp, isclose, isfinite, log, nextafter, sqrt
from pathlib import Path
import re
import numpy as np

from cek_skor import hitung, THETA, N, NLL_BAB_IV


def cek(ok, pesan):
    if not ok:
        raise AssertionError(pesan)


def beda_hingga(y, theta):
    """Hitung beda hingga dari ell langsung, tanpa memakai fungsi turunan."""
    with localcontext() as ctx:
        ctx.prec = 65
        q, b, eta = map(lambda a: D(str(a)), theta)
        titik = q, b, eta.ln()
        logy = [D(str(x)).ln() for x in y]
        h = D("1e-12")

        def ell(*geser):
            q, b, u = (v+h*sum(a for j, a in geser if j == i)
                       for i, v in enumerate(titik))
            nilai = len(y) * ((2-q).ln() + b.ln() - b*u) + (b-1)*sum(logy)
            for ly in logy:
                z = (b*(ly-u)).exp()
                nilai -= z if q == 1 else (1+(q-1)*z).ln()/(q-1)
            return nilai

        f = ell()
        S, H = np.empty(3), np.empty((3, 3))
        for i in range(3):
            atas, bawah = ell((i, 1)), ell((i, -1))
            S[i] = (atas-bawah)/(2*h*len(y))
            H[i, i] = (atas-2*f+bawah)/h**2
            for j in range(i):
                silang = sum(a*b*ell((i, a), (j, b)) for a in (-1, 1) for b in (-1, 1))
                H[i, j] = H[j, i] = silang/(4*h*h)
        return -float(f), S, H


def uji_turunan():
    print("1. Log-likelihood sintetis dalam koordinat (q, beta, ln eta)")
    print("Beda hingga simetris, 65 digit desimal, langkah 1e-12.")
    print("Batas galat mutlak tiap komponen = 1e-10.")
    data = [0.3, 0.9, 1.1, 1.7, 2.2, 3.1, 3.7]
    for theta in [(0.6, 2.3, 3), (1, 2.3, 3), (1.00000001, 2.3, 3), THETA]:
        nll, skor, H = hitung(data, theta)
        n0, s0, H0 = beda_hingga(data, theta)
        galat = [abs(nll-n0), np.max(np.abs(skor-s0)), np.max(np.abs(H-H0))]
        cek(all(v < 1e-10 for v in galat), f"Turunan gagal pada q={theta[0]}")
        cek(np.array_equal(H, H.T), "Hessian harus simetris")
        cek(np.allclose(np.linalg.eigvalsh(-H), -np.linalg.eigvalsh(H)[::-1]),
            "Tanda nilai eigen Hessian NLL")
        print(f"q={theta[0]:.12g}   |dNLL|={galat[0]:.2e}   "
              f"maks |dSkor/N|={galat[1]:.2e}   maks |dH|={galat[2]:.2e}")
    for data, par in [([2.5], (0.5, 1, 1)), ([0, 1], THETA), ([1], (2, 1, 3))]:
        try:
            hitung(data, par)
        except ValueError:
            continue
        raise AssertionError("Data atau parameter tidak sah lolos pemeriksaan")
    print("Lulus untuk empat titik uji. Masukan di luar domain ditolak.")


def uji_ahabc():
    print("\n2. Contoh sintetis aturan keputusan AHABC")
    # Aturan deterministik dari AHABC_qW_one_run. Tidak menyimulasikan RNG.
    def usul(lama, trial, baru):
        return (baru, 0) if baru < lama else (lama, trial+1)

    def akhir(arsip, populasi, h):
        mini = min(populasi)
        maju = arsip-mini > 1e-14*(1+abs(arsip))
        return min(arsip, mini), 0 if maju else h+1

    cek(usul(11, 149, 11) == (11, 150), "NLL seri")
    cek(usul(11, 149, 1e100) == (11, 150), "Penalti")
    cek(usul(11, 150, 10) == (10, 0), "Pengamat memulihkan sumber")
    cek(usul(10, 1, 12) == (10, 2), "Usulan lebih buruk")
    cek(isclose(exp(log(4)+0.5*(log(4)-log(1))), 8), "Contoh beta Bab III")
    cek(50 < 150, "Batas pengamat setelah perbaikan dalam satu siklus")
    cek(ceil((200000-50)/100) == 2000, "Batas siklus efektif")
    cek(min(150*2, 200000-199900) == 100, "Sisa anggaran lokal")
    cek(20261120 + 400-1 == 20261519, "Seed akhir")
    # Pengintai mengganti sumber lama sekalipun NLL titik barunya lebih besar.
    arsip, h = akhir(10, [12, 14, 15, 17], 5)
    cek((arsip, h) == (10, 6), "Arsip sesudah penggantian oleh pengintai")
    kecil = nextafter(10.0, 0.0)
    arsip, h = akhir(arsip, [kecil, 12, 14, 15], h)
    cek((arsip, h) == (kecil, 7), "Perbaikan di bawah ambang stagnasi")
    lama, lokal = [10, 12, 14, 15], [8, 12, 13, 16]
    hasil = [min(a, b) for a, b in zip(lama, lokal)]
    cek(hasil == [8, 12, 13, 15] and akhir(arsip, hasil, h) == (8, 0),
        "Perbaikan per peringkat")
    cek(min(x for x in [11, 9, 1e100, float("nan"), 10] if isfinite(x) and x < 1e99) == 9,
        "Seleksi NLL di antara hasil layak")
    print("Lulus untuk penerimaan ketat, penolakan, penalti, penggantian pengintai,")
    print("arsip minimum, stagnasi, penyisipan lokal, batas evaluasi dan seleksi akhir.")
    print("Contoh arsip 10 tetap 10 saat minimum populasi naik ke 12.")
    print(f"NLL {kecil!r} memperbarui arsip 10 tanpa mengatur ulang h.")
    print("Konfigurasi FINAL memberi paling banyak 2.000 siklus. Status maxFE")
    print("menunjukkan anggaran habis. Status ini tidak memastikan konvergensi.")


def uji_acuan():
    print("\n3. Konsistensi angka ringkasan Bab III dan Bab IV")
    q, beta, eta = THETA
    tau = beta*(2-q)/(q-1)
    margin = (2*beta+2)/(beta+2)-q
    pangkat = [ceil(5/(1-r/tau)) for r in (1, 2)]
    cek((round(tau, 6), round(margin, 6), pangkat) == (2.126605, 0.013711, [10, 84]),
        "Ambang momen dan pangkat Simpson")
    rerata = (1.656255798, 4.059987092, 2.733490975)
    cek(all(round(a, 6) == round(b, 6) for a, b in zip(rerata, THETA)),
        "Pembulatan rerata AHABC vs fitQ60")
    cek(53+3 == 56 and 56+4 == 60, "Jumlah pencarian pembanding")
    print(f"fitQ60 pada 12 desimal memberi tau={tau:.10f}, selisih q2*-q={margin:.10f}.")
    print(f"Pangkat Simpson = {pangkat}. Rerata AHABC cocok hingga enam desimal.")
    print("Hitungan tercetak konsisten, 53 + 3 konvergen dan 4 tidak konvergen.")
    print("AIC dan BIC hasil substitusi NLL tercetak dengan N=23616")
    model = [("q-Weibull", 3, NLL_BAB_IV, 108677.91, 108702.12),
             ("Weibull", 2, 63445.288896, 126894.58, 126910.72),
             ("q-eksponensial", 2, 63562.742270, 127129.48, 127145.62),
             ("Eksponensial", 1, 63966.397297, 127934.79, 127942.86)]
    for nama, k, nll, a, b in model:
        aic, bic = 2*nll+2*k, 2*nll+k*log(N)
        cek((round(aic, 2), round(bic, 2)) == (a, b), nama)
        print(f"{nama:16s} {aic:12.2f} {bic:12.2f}")
    cek(round(exp(model[-1][2]/N-1), 6) == 5.521250,
        "Rerata tersirat model eksponensial")
    print("Rerata eksponensial tersirat pada enam desimal = 5.521250.")
    nilai = [-408135.972, -38249.561, -525.500]
    cek(max(nilai) < 0, "Tanda nilai eigen yang dilaporkan")
    print("Tiga nilai eigen ell yang dilaporkan negatif. Untuk NLL tandanya positif.")
    print("Ini pemeriksaan tanda pada ringkasan, bukan estimasi ulang Hessian RITL.")


def uji_bootstrap():
    print("\n4. Tiga kelompok bootstrap")
    # Sesuai b_fit. Pasangan masukan berupa (NLL akhir, exitflag).
    def terima(pasangan):
        baik = [f for f, flag in pasangan if flag > 0 and isfinite(f) and f < 1e99]
        if not baik:
            return False
        minimum = min(baik)
        dekat = sum(abs(f-minimum) <= 1e-5 for f in baik)
        lawan = any(flag <= 0 and f < minimum-1e-5 for f, flag in pasangan)
        return dekat >= 2 and not lawan

    dua = [(10, 1), (10.000005, 1)]
    cek(terima(dua) and terima(dua+[(9.999995, 0)]), "Dua hasil dekat")
    cek(not terima(dua+[(9.99998, 0)]), "Solusi belum konvergen lebih rendah")
    cek(not terima([(10, 1), (10.1, 1)]) and not terima([(9, 0), (9, 0)]),
        "Kurang dari dua solusi valid dekat minimum")
    cek(1+10+10 == 21 and (40000*2, 12000*2) == (80000, 24000), "Pencarian ulang")
    cek([round(1+99*p, 3) for p in (0.025, 0.975)] == [3.475, 97.525], "Kuantil B100")
    print("B100 parametrik dengan AHABC, posisi tipe 7 = 3.475 dan 97.525.")
    # Nilai acuan B100 dari angka yang sudah dibulatkan.
    a0, b0 = (60.540999-49.905832)/9250.641812, (54.895504-49.905832)/96.180257
    cek(abs(49.779696+a0*9456.593222-60.651639) < 2e-6, "TVP rata-rata B100")
    cek(abs(49.779696+b0*96.448037-54.783260) < 2e-6, "TSDP rata-rata B100")
    print(f"Koefisien tersirat B100 dari acuan yang dibulatkan, a~{a0:.12g}, b~{b0:.12g}.")
    print("P dan NP memakai 10 titik awal, lalu 21 jika perlu dan tersedia kandidat.")
    print("Aturan penerimaan diuji dengan hasil buatan, termasuk solusi belum konvergen.")
    B = 10000
    cek([ceil(B*p) for p in (0.025, 0.975)] == [250, 9750], "Kuantil P dan NP")
    for nama, tmin, tce, tv, rasio in [
        ("P", 2.031189, (64.912377, 73.855497), (11058.964670, 33203.381239), (1.14, 3.00)),
        ("NP", 2.018496, (64.213082, 74.604128), (10296.838845, 37285.841521), (1.16, 3.62))]:
        cek(tmin > 2 and tuple(round(y/x, 2) for x, y in (tce, tv)) == rasio, nama)
        print(f"{nama} tipe 1, posisi 250 dan 9750. Rasio ujung selang TCE dan TV = "
              f"{rasio[0]:.2f}, {rasio[1]:.2f}.")
    for nama, obs, puncak, obs4, puncak4 in [
        ("KS", 0.039283625, 0.008584137, 0.039284, 0.008584),
        ("AD", 59.817553095, 1.628867789, 59.817553, 1.628868)]:
        cek(round(obs, 6) == obs4 and round(puncak, 6) == puncak4 and puncak < obs,
            "Kecocokan ringkasan lampiran dan Bab IV")
        print(f"{nama} P, maksimum tercetak < observasi. Jika 10.000 valid, "
              f"R=0 dan p=1/10001={1/(B+1):.10f}.")
    cek(isclose(sqrt(9250.641812), 96.180257, abs_tol=5e-7), "TSD B100")
    cek((5915/B, 5266/B) == (0.5915, 0.5266), "Proporsi NP")
    print("Proporsi deskriptif NP untuk KS dan AD = 59,15% dan 52,66%.")


if __name__ == "__main__":
    uji_turunan()
    uji_ahabc()
    uji_acuan()
    uji_bootstrap()
    print("Semua uji angka acuan dan turunan sintetis lulus.")
