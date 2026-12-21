"""Uji bentuk tertutup pada empat skenario sintetis dan parameter fitQ60.

Satuan hasil RITL adalah juta rupiah, kecuali TV dan M2 dalam (juta rupiah)^2
dan M0 berupa peluang. Skala sintetis bebas satuan. Kolom rel_ menyatakan
persen. Tidak membutuhkan data pembayaran tiap kunjungan.
"""
import argparse
from pathlib import Path

import csv
from fractions import Fraction
from math import ceil

import numpy as np
from mpmath import mp

Q_SINTETIS = ("0.8", "1", "1.4", "1.55")
FIT = ("1.656255765622", "4.059986939391", "2.733491167876")
TINGKAT = ("0.90", "0.95", "0.99", "0.995")


def pangkat(q, beta):
    # Pecahan eksak mencegah ceil(27 + galat pembulatan) menghasilkan 28.
    q, beta = Fraction(q), Fraction(beta)
    if q <= 1:
        return 6, 6
    tau = beta * (2 - q) / (q - 1)
    if tau <= 2:
        raise ValueError("Momen kedua tidak berhingga")
    return tuple(max(6, ceil(5 / (1 - r / tau))) for r in (1, 2))


def kuantil(logs, q, beta, eta):
    z = -logs if q == 1 else mp.expm1((1-q)*logs/(2-q)) / (q-1)
    return eta * z ** (1/beta)


def momen(r, v, q, beta, eta):
    a = r / beta
    z = (v/eta)**beta
    if q == 1:
        return eta**r * mp.gammainc(1+a, z, mp.inf)
    c = abs(1-q)
    b = (2-q) / c
    if q > 1:
        b -= a
        if b <= 0:
            return mp.inf
    x = 1-c*z if q < 1 else 1/(1+c*z)
    return (2-q) * eta**r / c**(1+a) * mp.betainc(b, 1+a, 0, x)


def analitik(par, p):
    q, beta, eta = map(mp.mpf, par)
    s = 1-mp.mpf(p)
    v = kuantil(mp.log(s), q, beta, eta)
    m0, m1, m2 = (momen(r, v, q, beta, eta) for r in (0, 1, 2))
    assert mp.almosteq(m0, s, rel_eps=mp.mpf('1e-38'))
    mu = m1 / s
    tv = m2 / s - mu**2
    return dict(VaR=v, M0=m0, M1=m1, M2=m2, TCE=mu, TV=tv, TSD=mp.sqrt(tv))


def adaptif(par, p, acuan):
    """Integrasi langsung terhadap y, tanpa transformasi kuantil."""
    q, beta, eta = map(mp.mpf, par)
    s = 1-mp.mpf(p)
    v = acuan['VaR']

    def f(y):
        z = (y/eta)**beta
        if q == 1:
            faktor = mp.exp(-z)
        else:
            faktor = max(mp.mpf(0), 1+(q-1)*z)**(1/(1-q))
        return (2-q) * beta / eta * (y/eta)**(beta-1) * faktor

    if q < 1:
        batas = [v, eta/(1-q)**(1/beta)]
    elif q == mp.mpf("1.55"):
        # Pisahkan beberapa selang agar ekor sangat panjang ikut terhitung.
        batas = [v * 10**j for j in range(0, 85, 4)] + [mp.inf]
    else:
        batas = [v, mp.inf]
    mu = mp.quad(lambda y: y*f(y), batas) / s
    tv = mp.quad(lambda y: (y-mu)**2*f(y), batas) / s
    err = max(abs(mu-acuan["TCE"]), abs(tv-acuan["TV"]))
    print("Selisih absolut maksimum integrasi langsung", mp.nstr(err, 6))
    assert err < mp.mpf("1e-35")


def komposit(par, p, n, metode=("T", "S"), contoh=False):
    """Kedua metode memakai nilai integran nol di t=0."""
    assert n >= 2 and n % 2 == 0
    k1, k2 = pangkat(*par[:2])
    pars = tuple(map(mp.mpf, par))
    s = 1-mp.mpf(p)
    logs = mp.log(s)
    t = [mp.mpf(j) / n for j in range(1, n+1)]
    def ordinat(k):
        w = [k*x**(k-1) for x in t]
        y = [kuantil(logs + k*mp.log(x), *pars) for x in t]
        return w, y
    w1, y1 = ordinat(k1)
    w2, y2 = ordinat(k2)
    hasil = {}
    for m in metode:
        def aturan(g, nama):
            ganjil = mp.fsum(g[0::2])
            genap = mp.fsum(g[1:-1:2])
            if contoh:
                print(nama, m, "tengah, akhir, ganjil, genap",
                      mp.nstr([g[n//2-1], g[-1], ganjil, genap], 15))
            if m == 'T':
                return (ganjil + genap + g[-1]/2) / n
            return (4*ganjil + 2*genap + g[-1]) / (3*n)
        mu = aturan([w*y for w, y in zip(w1, y1)], 'TCE')
        tv = aturan([w*(y-mu)**2 for w, y in zip(w2, y2)], 'TV')
        hasil[m] = dict(M0=s*aturan(w1, "Bobot"), TCE=mu, TV=tv)
    return hasil


def seluruh_partisi(par, p, acuan):
    """Pindai semua n dengan numpy. Tabel memakai komposit() presisi tinggi."""
    k1, k2 = pangkat(*par[:2])
    q, beta, eta = map(float, par)
    logs = np.log(1-float(p))
    def ordinat(t, k):
        ls = logs + k*np.log(t)
        z = -ls if q == 1 else np.expm1((1-q)*ls/(2-q))/(q-1)
        return k*t**(k-1), eta*z**(1/beta)
    hasil = []
    for n in range(2, 2049, 2):
        t = np.arange(1, n+1)/n
        w1, y1 = ordinat(t, k1)
        w2, y2 = ordinat(t, k2)
        def trapesium(g):
            return (g[:-1].sum() + g[-1]/2) / n
        def simpson(g):
            return (4*g[0::2].sum() + 2*g[1:-1:2].sum() + g[-1])/(3*n)
        row = [n]
        for aturan in (trapesium, simpson):
            mu = aturan(w1*y1)
            tv = aturan(w2*(y2-mu)**2)
            row += [100*abs(x-float(acuan[nama]))/float(acuan[nama])
                    for x, nama in ((mu, 'TCE'), (tv, 'TV'))]
        hasil.append(row)
    return np.array(hasil)


def tulis(nama, baris):
    with open(nama, 'w', encoding='utf-8', newline='') as f:
        out = csv.DictWriter(f, fieldnames=baris[0].keys())
        out.writeheader()
        for row in baris:
            out.writerow({k: mp.nstr(v, 25) if isinstance(v, mp.mpf) else v
                          for k, v in row.items()})


def uji_sintetis(folder):
    mp.dps = 48
    p = "0.95"
    ringkas, detail, grafik = [], [], {}
    menang = 0
    for q in Q_SINTETIS:
        par = (q, "3", "1.5")
        k1, k2 = pangkat(*par[:2])
        acuan = analitik(par, p)
        print("Skenario", q, k1, k2, {k: mp.nstr(v, 15) for k, v in acuan.items()})
        adaptif(par, p, acuan)
        arr = seluruh_partisi(par, p, acuan)
        grafik[q] = arr
        for n in (2, 32, 128, 1024, 2048):
            hasil = komposit(par, p, n, contoh=(q == "1.4" and n == 32))
            for m in ("T", "S"):
                row = dict(q=q, beta=3, eta=1.5, p=p, k1=k1, k2=k2, n=n, metode=m, **acuan)
                for nama in ("M0", "TCE", "TV"):
                    row["num_"+nama] = hasil[m][nama]
                    e = abs(hasil[m][nama] - acuan[nama])
                    row["abs_"+nama] = e
                    row["rel_"+nama] = 100*e/acuan[nama]
                # Simpan hasil hitung ulang 48 digit pada titik tabel.
                kol = 1 if m == 'T' else 3
                arr[n//2-1, kol:kol+2] = float(row['rel_TCE']), float(row['rel_TV'])
                ringkas.append(row)
                print(n, m, mp.nstr([row[k] for k in
                      ("abs_M0", "abs_TCE", "abs_TV", "rel_TCE", "rel_TV")], 10))
        for i in (-2, -1):
            print("Orde TV", ringkas[i]["metode"],
                  mp.nstr(mp.log(ringkas[i-2]["abs_TV"]/ringkas[i]["abs_TV"], 2), 10))
        menang += np.count_nonzero(arr[:, 3:5] < arr[:, 1:3])
        for n, tmu, ttv, smu, stv in arr:
            detail.append(dict(q=q, n=int(n), rel_TCE_T=tmu, rel_TV_T=ttv,
                               rel_TCE_S=smu, rel_TV_S=stv))
    print("Perbandingan dengan galat Simpson lebih kecil", menang, "dari 8192")
    assert menang == 8192
    for nama in ('TCE', 'TV'):
        maksimum = max((r['rel_'+nama], r['q']) for r in ringkas
                       if r['n'] == 2048 and r['metode'] == 'S')
        print("Galat maksimum Simpson (%) pada n=2048", nama, mp.nstr(maksimum[0], 10),
              "pada q =", maksimum[1])
    tulis(folder / "cek_sintetis.csv", ringkas)
    tulis(folder / "cek_partisi.csv", detail)
    return grafik


def uji_ritl(dps):
    mp.dps = dps
    ref = analitik(FIT, '0.95')
    a = ref['TCE'] / (10*ref['TV'])
    b = ref['TCE'] / (10*ref['TSD'])
    rows = []
    for p in TINGKAT:
        x = analitik(FIT, p)
        s = komposit(FIT, p, 2048, metode=('S',))['S']
        m, v = x['TCE'], x['TV']
        rows.append(dict(p=p, **x, TCE_S=s['TCE'], TV_S=s['TV'],
                         rel_TCE=100*abs(s['TCE']-m)/m, rel_TV=100*abs(s['TV']-v)/v,
                         a10=a, b10=b, TVP=m+a*v, TSDP=m+b*x["TSD"]))
    return rows


def cekfit(folder):
    rendah = uji_ritl(50)
    tinggi = uji_ritl(65)
    for x, y in zip(rendah, tinggi):
        for nama in x:
            if nama != "p":
                assert abs(x[nama]-y[nama]) <= mp.mpf('1e-23')*abs(y[nama]), nama
        print({k: mp.nstr(v, 15) for k, v in x.items()})
    tulis(folder / "cekfit.csv", rendah)


def cek_ekor():
    """Bagian TV model yang berasal dari pembayaran di atas maksimum sampel."""
    mp.dps = 65
    v = mp.mpf("183.7872")
    a = analitik(FIT, "0.99")
    assert v > a["VaR"]
    par = tuple(map(mp.mpf, FIT))
    m0, m1, m2 = [momen(r, v, *par) for r in (0, 1, 2)]
    mu = a["TCE"]
    bagian = (m2 - 2*mu*m1 + mu**2*m0)/a["M0"]
    print("Maksimum sampel dan momen parsial M0, M1, M2",
          mp.nstr([v, m0, m1, m2], 18))
    print("Peluang bersyarat (%), kontribusi TV dan bagiannya (%)",
          mp.nstr([100*m0/a["M0"], bagian, 100*bagian/a["TV"]], 18))


def cek_contoh():
    """Contoh eksak pada beta=eta=1 dan p=7/8 dalam Subbab 4.2 dan 4.3."""
    mp.dps = 48
    for q, v, mu, tv in (("0.5", 1, 1.25, mp.mpf(3)/80),
                         ("1", mp.log(8), 1+mp.log(8), 1),
                         ("1.25", 4, 8, 48)):
        hasil = analitik((q, "1", "1"), "0.875")
        for nama, nilai in zip(("VaR", "TCE", "TV"), (v, mu, tv)):
            assert mp.almosteq(hasil[nama], nilai, rel_eps=mp.mpf("1e-40"))


def gambar(data, folder):
    """Batas kedua sumbu sama untuk semua panel, termasuk TV terbesar."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import NullLocator
    plt.rcParams.update({"pdf.fonttype": 42, "font.size": 9,
                         "axes.edgecolor": "#50606d", "axes.linewidth": .6,
                         "axes.labelcolor": "#1b2834", "text.color": "#1b2834",
                         "xtick.color": "#1b2834", "ytick.color": "#1b2834"})
    fig, axs = plt.subplots(2, 2, figsize=(6.15, 4.95))
    fig.subplots_adjust(left=.133, right=.963, bottom=.134, top=.858,
                        wspace=.285, hspace=.395)
    for i, q in enumerate(("1.4", "1.55")):
        a = data[q]
        for j, nama in enumerate(("TCE", "TV")):
            ax = axs[i, j]
            ax.set_xscale("log", base=2)
            ax.set_yscale("log")
            ax.set_xlim(1.75, 2480)
            ax.set_ylim(6e-13, 2200)
            ax.set_xticks([2, 8, 32, 128, 512, 2048], ["2", "8", "32", "128", "512", "2 048"])
            ax.set_yticks([10**z for z in range(-12, 4, 3)])
            ax.yaxis.set_minor_locator(NullLocator())
            ax.xaxis.set_minor_locator(NullLocator())
            ax.grid(True, color="#dce2e7", lw=.5)
            ax.tick_params(direction="out", length=2, width=.6, labelsize=8, pad=3)
            ax.set_title(nama + "   $q=" + q.replace(".", "{,}") + "$", fontsize=10, pad=5)
            ax.plot(a[:, 0], a[:, 1+j], color="#14598a", lw=1.6,
                    label="Trapesium komposit")
            ax.plot(a[:, 0], a[:, 3+j], color="#b24615", lw=1.6,
                    ls=(0, (4, 1.6)), label="Simpson 1/3 komposit")
    garis, label = axs[0, 0].get_legend_handles_labels()
    fig.legend(garis, label, loc="upper center", frameon=False, ncol=2,
               bbox_to_anchor=(.53, 1.001), handlelength=2.8, columnspacing=2)
    fig.supylabel("Galat relatif (%)", fontsize=10, x=.006)
    fig.supxlabel("Jumlah subinterval, $n$", fontsize=10, y=.014)
    fig.savefig(folder / "galat_kuadratur_seragam.pdf", metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Jangan gunakan python -O saat menjalankan verifikasi.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--keluaran", type=Path,
                        default=Path(__file__).resolve().parent / "hasil",
                        help="Direktori hasil CSV dan grafik.")
    folder = parser.parse_args().keluaran
    folder.mkdir(parents=True, exist_ok=True)
    cek_contoh()
    cekfit(folder)
    cek_ekor()
    data = uji_sintetis(folder)
    gambar(data, folder)
