"""Audit agregat Bab IV dari ZIP hasil RITL. Tidak mengekstrak data ke disk."""
import argparse
import csv
from io import BytesIO, StringIO
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.io import loadmat
from scipy.special import betaln, betainc


def cek(syarat, pesan):
    if not syarat:
        raise ValueError(pesan)


def cocok(hitung, acuan, nama, atol=1e-8):
    cek(np.allclose(hitung, acuan, atol=atol, rtol=0), f"Periksa {nama}.")


def cari_arsip(lokasi):
    if lokasi.is_file():
        return lokasi
    kandidat = sorted(lokasi.glob("HASIL_RITL_LENGKAP_20261129_124627*.zip"))
    cek(len(kandidat) == 1, "Berikan satu ZIP hasil RITL atau folder berisi satu versi.")
    return kandidat[0]


def baca(lokasi):
    awal = "output/TA45_TAHAP_LANJUT_01/"
    seri = "output/TA45_BOOTSTRAP_V2_1/"

    with ZipFile(cari_arsip(lokasi)) as z:
        def tabel(nama):
            isi = z.read(nama).decode("utf-8-sig")
            return list(csv.DictReader(StringIO(isi)))

        def objek(nama, kunci):
            return loadmat(BytesIO(z.read(nama)), variable_names=[kunci],
                           simplify_cells=True)[kunci]

        with ZipFile(BytesIO(z.read(seri + "TA45_GOF_AUDIT_BUNDLE.zip"))) as berkas:
            sumber = StringIO(berkas.read("OBSERVED_Y.csv").decode("utf-8-sig"))
            baris = csv.reader(sumber)
            cek(next(baris) == ["y"], "Kepala kolom observasi harus y.")
            try:
                y = np.array([float(nilai) for nilai, in baris])
            except ValueError:
                raise ValueError("Setiap baris harus berisi satu pembayaran numerik.") from None
        meta = objek(seri + "METADATA.mat", "meta")
        fit = objek(awal + "TA45_TAHAP_LANJUT_01.mat", "fitQ60")
        cek(len(y) == 23616 and np.all(np.isfinite(y)) and np.min(y) > 0, "Data tidak sah.")
        cek(np.array_equal(y, meta["y"]), "Urutan atau nominal berbeda dari metadata.")
        cocok(meta["theta"], fit["theta"], "parameter pembangkit")
        cocok(y * 1e6, np.rint(y * 1e6), "skala rupiah", 1e-7)
        tolok = {round(1000 * float(r["Confidence"])): r for r in
                 tabel(awal + "TA45_EMPIRICAL_TAIL_BENCHMARK.csv")}
        gof = {r["Statistic"]: float(r["Observed"]) for r in tabel(seri + "P/GOF.csv")}
        return y, fit, tolok, gof, tabel(seri + "POINT_ESTIMATE.csv")[0], tabel(seri + "LOADING.csv")


def nll(y, theta):
    q, b, eta = theta
    d = q - 1
    t = np.log(y) - np.log(eta)
    z = np.exp(b * t)
    cek(q < 2 and b > 0 and eta > 0 and np.all(1 + d * z > 0), "Periksa dukungan.")
    biaya = z if d == 0 else np.log1p(d * z) / d
    return np.sum(np.log(eta) - np.log(2 - q) - np.log(b) - (b - 1) * t + biaya)


def gradien_nll(y, xi):
    """Turunan NLL untuk (q, beta, ln eta) di sekitar titik acuan q > 1."""
    q, b, u = xi
    t = np.log(y) - u
    d = q - 1
    z = np.exp(b * t)
    rasio = z / (1 + d * z)
    return np.array([np.sum(1 / (2 - q) + rasio / d - np.log1p(d * z) / d**2),
                     np.sum(t * (rasio - 1) - 1 / b),
                     np.sum(b * (1 - rasio))])


def periksa_fit(y, fit):
    t = fit["theta"]
    q, b, eta = t
    cek(1 < q < 2 and b > 0 and eta > 0 and b * (2 - q) / (q - 1) > 2,
        "Audit momen ini khusus untuk fitQ60 berekor berat dengan momen kedua berhingga.")
    akhir = fit["startParameterDiagnostics"]
    status = fit["startDiagnostics"]
    cek(akhir.shape == (60, 3) and status.shape == (60, 5), "Periksa jumlah titik awal.")
    hasil = np.array([nll(y, p) for p in akhir])
    cocok(hasil, status[:, 2], "NLL akhir 60 pencarian", 1e-5)
    i = np.argmin(status[:, 2])
    cocok(akhir[i], t, "titik dengan NLL arsip terendah")
    konvergen = status[:, 3] > 0
    dekat = konvergen & (np.abs(hasil - hasil.min()) <= 1e-5)
    nilai = nll(y, t)
    cocok(nilai, fit["NLL"], "NLL acuan", 1e-5)
    xi = np.array([q, b, np.log(eta)])
    skor = -gradien_nll(y, xi) / y.size
    # Turunan tiap komponen gradien dengan langkah imajiner di satu koordinat.
    h = 1e-20
    H = np.column_stack([gradien_nll(y, xi + 1j * h * e).imag / h for e in np.eye(3)])
    cocok(H, H.T, "simetri Hessian")
    eigen = np.linalg.eigvalsh((H + H.T) / 2)
    cek(np.max(abs(skor)) < 2e-7 and eigen.min() > 0, "Periksa diagnostik lokal.")
    return dict(nll=nilai, n_konvergen=int(konvergen.sum()), n_dekat=int(dekat.sum()),
                skor_q=skor[0], skor_beta=skor[1], skor_log_eta=skor[2],
                eigen_1=eigen[0], eigen_2=eigen[1], eigen_3=eigen[2])


def log_survival(x, t):
    q, b, eta = t
    return -(2 - q) / (q - 1) * np.log1p((q - 1) * (x / eta)**b)


def periksa_gof(y, t, acuan):
    n = y.size
    rupiah, frek = np.unique(np.rint(1e6 * y), return_counts=True)
    Fatas = -np.expm1(log_survival((rupiah + .5) / 1e6, t))
    Fbawah = -np.expm1(log_survival((rupiah - .5) / 1e6, t))
    j = np.cumsum(frek)
    ks = max((j / n - Fatas).max(), (Fbawah - (j - frek) / n).max())
    ls = log_survival(np.sort(y), t)
    ad = -n - np.mean((2 * np.arange(n) + 1) * (np.log(-np.expm1(ls)) + ls[::-1]))
    cocok(ks, acuan["KS_RoundedRp"], "KS observasi")
    cocok(ad, acuan["AD_ContinuousScore_RoundedCalibration"], "AD observasi")
    return dict(ks_diskret=ks, ad=ad)


def momen_atas(x, t):
    """M_r(x) = E[Y^r 1{Y>x}], r=0,1,2. Khusus 1 < q < 2 dan tau > 2."""
    q, b, eta = t
    a = (2 - q) / (q - 1)
    z = 1 / (1 + (q - 1) * (x / eta)**b)
    r = np.arange(3)
    u, v = a - r / b, 1 + r / b
    log_skala = np.log(eta) - np.log(q - 1) / b
    return a * np.exp(r * log_skala + betaln(u, v)) * betainc(u, v, z)


def ekor_model(p, t):
    q, b, eta = t
    v = eta * (np.expm1(-(q - 1) * np.log1p(-p) / (2 - q)) / (q - 1))**(1 / b)
    m0, m1, m2 = momen_atas(v, t)
    cocok(m0, 1 - p, "peluang ekor", 1e-12)
    mu = m1 / m0
    return v, mu, m2 / m0 - mu**2


def ekor_sampel(y, permil, tolok):
    """Fraksi pembayaran teratas. Gunakan permil agar bobot batas tepat."""
    urut = np.sort(y)[::-1]
    k, sisa = divmod(len(y) * (1000 - permil), 1000)
    bobot = np.ones(k + 1)
    bobot[k] = sisa / 1000
    atas = urut[:k + 1]
    massa = bobot.sum()
    jumlah = np.sum(bobot * atas)
    mu = jumlah / massa
    tv = np.sum(bobot * (atas - mu)**2) / massa
    v = np.quantile(y, permil / 1000, method="linear")
    for kunci, nilai in zip(("EquivalentTailCount", "EmpiricalVaR_juta",
                             "EmpiricalTopTailMean_juta", "EmpiricalTopTailVariance_juta2",
                             "EmpiricalTopTailSD_juta"), (massa, v, mu, tv, np.sqrt(tv))):
        cocok(nilai, float(tolok[kunci]), kunci)
    return dict(massa=massa, var_emp=v, n_di_atas_emp=int((y > v).sum()),
                n_sama_emp=int((y == v).sum()), rerata_di_atas_emp=y[y > v].mean(),
                es_emp=mu, tv_emp=tv, tsd_emp=np.sqrt(tv), jumlah_atas_juta=jumlah,
                bagian_nominal_atas_pct=100 * jumlah / y.sum())


def audit(lokasi):
    y, fit, tolok, gof, titik, beban = baca(lokasi)
    t = fit["theta"]
    umum = dict(n=len(y), total_rp=int(np.rint(1e6 * y).astype(np.int64).sum()),
                rerata_juta=y.mean(), median_juta=np.median(y),
                **periksa_fit(y, fit), **periksa_gof(y, t, gof))
    _, mu0, tv0 = ekor_model(.95, t)
    cocok([float(titik[k]) for k in ("q", "beta", "eta_juta")], t, "parameter acuan")
    cek(sorted(int(r["TargetPercent"]) for r in beban) == [0, 5, 10, 20], "Skenario berubah.")
    m0, m1, m2 = momen_atas(y.max(), t)
    hasil = []
    for permil in (900, 950, 975, 990, 995):
        p = permil / 1000
        v, mu, tv = ekor_model(p, t)
        cek(v < y.max(), "Ambang model lebih besar daripada maksimum sampel.")
        label = f"{permil // 10}p{permil % 10}"
        for kunci, angka in zip(("VaR", "TCE", "TV", "TSD"), (v, mu, tv, np.sqrt(tv))):
            cocok(angka, float(titik[f"{kunci}_{label}"]), kunci)
        atas = y[y > v]
        kontribusi = (m2 - 2 * mu * m1 + mu**2 * m0) / (1 - p)
        data = dict(p=p, **ekor_sampel(y, permil, tolok[permil]), var_model=v,
                    n_di_atas_model=len(atas), proporsi_di_atas_model_pct=100 * len(atas) / len(y),
                    rerata_di_atas_model=atas.mean(), bagian_nominal_di_atas_model_pct=100 * atas.sum() / y.sum(),
                    tce=mu, tv=tv, tsd=np.sqrt(tv), n_di_atas_tce=int((y > mu).sum()),
                    peluang_di_atas_maks_dalam_ekor_pct=100 * m0 / (1 - p),
                    kontribusi_tv=kontribusi, kontribusi_tv_pct=100 * kontribusi / tv)
        for r in beban:
            L = int(r["TargetPercent"])
            a = (L / 100) * mu0 / tv0
            b = (L / 100) * mu0 / np.sqrt(tv0)
            cocok([a, b], [float(r["a_per_juta"]), float(r["b_dimensionless"])], "loading", 1e-12)
            for jenis, total in (("TVP", mu + a * tv), ("TSDP", mu + b * np.sqrt(tv))):
                cocok(total, float(titik[f"{jenis}_{label}_L{L}"]), jenis)
                if L == 10:
                    data[jenis.lower() + "_10"] = total
                    data["n_di_atas_" + jenis.lower() + "_10"] = int((y > total).sum())
                    if jenis == "TVP":
                        data["kontribusi_tambahan_tvp_10"] = a * kontribusi
        hasil.append({**data, **umum})
    return hasil


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--arsip", type=Path, required=True, help="Folder arsip atau ZIP hasil RITL")
    p.add_argument("--keluaran", type=Path, default=Path("hasil/audit_observasi.csv"))
    args = p.parse_args()
    if args.keluaran.suffix.lower() != ".csv":
        p.error("Keluaran harus berupa CSV.")
    baris = audit(args.arsip)
    args.keluaran.parent.mkdir(parents=True, exist_ok=True)
    with args.keluaran.open("w", encoding="utf-8", newline="") as berkas:
        penulis = csv.DictWriter(berkas, fieldnames=list(baris[0]), lineterminator="\n")
        penulis.writeheader()
        for r in baris:
            penulis.writerow({k: format(v, ".14g") if isinstance(v, (float, np.floating)) else v
                              for k, v in r.items()})
    print("Lulus. Lima tingkat kepercayaan, empat target tambahan dan 60 titik akhir diperiksa.")
    print("CSV berisi agregat. Optimisasi serta simulasi tidak diulang.")


if __name__ == "__main__":
    main()
