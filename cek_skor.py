#!/usr/bin/env python3
"""Pemeriksaan baru di titik tetap, tanpa optimisasi.

Pemakaian: python cek_skor.py pembayaran.csv
Prasyarat: Python 3.10+ dan NumPy. Gunakan CSV anonim dengan kepala kolom
klaim_juta_rupiah, pemisah koma, desimal titik, satu baris per kunjungan.
Ubah nama kolom dengan --kolom bila perlu. Hanya ringkasan yang dicetak.
Angka acuan di bawah berasal dari Bab IV, bukan hasil membaca objek MAT.
"""

import argparse
import csv
from math import isfinite
import numpy as np

THETA = (1.656255765622, 4.059986939391, 2.733491167876)
N = 23616
NLL_BAB_IV = 54335.95504135  # Nilai contoh perhitungan AIC dan BIC.


def baca_csv(path, kolom="klaim_juta_rupiah"):
    """Jangan membuang baris kosong, mengganti nilai hilang, atau menghapus duplikat."""
    y = []
    with open(path, encoding="utf-8-sig", newline="") as berkas:
        reader = csv.reader(berkas, strict=True)
        nama = next(reader, [])
        if nama.count(kolom) != 1:
            raise ValueError("Kolom pembayaran harus ada tepat satu kali.")
        j = nama.index(kolom)
        for baris in reader:
            if len(baris) != len(nama):
                raise ValueError("Panjang baris CSV tidak konsisten.")
            try:
                x = float(baris[j])
            except ValueError:
                raise ValueError("Nilai pembayaran kosong atau tidak numerik.") from None
            if not isfinite(x) or x <= 0:
                raise ValueError("Semua pembayaran harus positif dan berhingga.")
            y.append(x)
    if len(y) != N:
        raise ValueError(f"Jumlah baris {len(y)}. Diperlukan {N} kunjungan.")
    return np.array(y, dtype=float)


def hitung(y, theta=THETA):
    """Kembalikan NLL, skor rata-rata ell, dan Hessian total ell.

    Masukan theta=(q,beta,eta). Turunan dalam koordinat (q,beta,ln eta).
    Rumus berlaku di interior dukungan. Fokus pada skala data Bab IV.
    """
    y = np.asarray(y, dtype=float)
    q, b, eta = theta
    if y.ndim != 1 or not y.size or not np.isfinite(y).all() or np.any(y <= 0):
        raise ValueError("Diperlukan vektor pembayaran positif dan berhingga.")
    if not np.isfinite(theta).all() or q >= 2 or b <= 0 or eta <= 0:
        raise ValueError("Parameter tidak sah.")
    n, d, a = y.size, q - 1, 2 - q
    with np.errstate(divide="raise", invalid="raise", over="raise"):
        u = np.log(eta)
        t = np.log(y) - u
        z = np.exp(b * t)
        x = d * z
        h = 1 + x
        if np.any(h <= 0):
            raise ValueError("Pembayaran di luar interior dukungan.")
        r = z / h
        w = r / h
        L = np.log1p(x)
        lp = np.log(a) + np.log(b) - u + (b - 1) * t - (z if d == 0 else L / d)

        # Dua turunan terhadap q dari -ln(1+d*z)/d.
        # Deret di dekat d*z=0 juga mencakup limit q=1.
        kecil = np.abs(x) < 0.05
        g, k = np.empty_like(z), np.empty_like(z)
        if kecil.any():
            v, zz = -x[kecil], z[kecil]
            g[kecil] = zz**2 * sum((j+1)/(j+2) * v**j for j in range(16))
            k[kecil] = -zz**3 * sum((j+1)*(j+2)/(j+3) * v**j for j in range(16))
        besar = ~kecil
        if besar.any():
            g[besar] = (L[besar] / d - r[besar]) / d
            k[besar] = (r[besar]**2 - 2 * g[besar]) / d

        skor = np.array([g.sum() - n/a, n/b + (t*(1-r)).sum(), b*(r-1).sum()])
        qq = k.sum() - n/a**2
        qb = (t*r**2).sum()
        qu = -b * (r**2).sum()
        bb = -n/b**2 - (t**2*w).sum()
        bu = (r - 1 + b*t*w).sum()
        uu = -b**2 * w.sum()
        H = np.array([[qq, qb, qu], [qb, bb, bu], [qu, bu, uu]])
        return -float(lp.sum()), skor/n, H


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("csv", help="CSV anonim berisi 23.616 pembayaran dalam juta rupiah")
    p.add_argument("--kolom", default="klaim_juta_rupiah")
    args = p.parse_args()
    try:
        y = baca_csv(args.csv, args.kolom)
        nll, skor, H = hitung(y)
        eig = np.linalg.eigvalsh(H)
    except (OSError, csv.Error, ValueError, FloatingPointError, np.linalg.LinAlgError) as exc:
        p.error(str(exc))
    delta = abs(nll - NLL_BAB_IV)
    print("Banyak pembayaran =", len(y))
    print("Titik acuan (q, beta, eta) =", THETA)
    print(f"NLL = {nll:.12f}")
    print(f"Selisih mutlak terhadap contoh NLL Bab IV = {delta:.6g}")
    print("Koordinat turunan = (q, beta, ln eta)")
    print("Skor ell per pengamatan =", np.array2string(skor, precision=10))
    print("Hessian total ell =\n", np.array2string(H, precision=9))
    print("Nilai eigen Hessian total ell =", np.array2string(eig, precision=9))
    print("Nilai eigen Hessian total NLL =", np.array2string(-eig[::-1], precision=9))
    print("Pemeriksaan pada titik tetap ini tidak membuktikan optimum global.")
    if not delta < 1e-5:
        raise SystemExit("Selisih NLL mencapai 1e-5 atau lebih. Periksa data dan satuan.")


if __name__ == "__main__":
    main()
