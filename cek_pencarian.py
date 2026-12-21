"""Audit catatan 400 percobaan AHABC dan hasil pencarian pembanding.

Tanpa --arsip, hanya membaca tabel hasil yang disertakan. Dengan --arsip, juga
hitung ulang NLL dari data privat tanpa menulis pembayaran ke disk. Program ini
tidak menjalankan optimisasi dan tidak membangkitkan ulang bilangan acak.
"""
import argparse
import csv
import io
from pathlib import Path
from zipfile import ZipFile

import numpy as np

LOKASI = Path(__file__).resolve().parent
DATA = LOKASI / 'data'
MULAI = 'TA45_MLE_QWEIBULL_AUDIT_60START.csv'
SEPULUH = 'TA45_AUDIT_SEMUA_10_START_MLE.csv'
# TA_44_run_experiment_RITL.m, mode FINAL
BATAS, JUMLAH, BENIH, SN, LIMIT, C = 200000, 400, 20261120, 50, 150, 1

def periksa(syarat, pesan):
    if not np.all(syarat):
        raise ValueError(pesan)


def ambil(arsip, nama):
    pilihan = [p for p in arsip.namelist() if p.split("/")[-1] == nama]
    periksa(len(pilihan) == 1, f"Perlu tepat satu {nama}")
    return arsip.read(pilihan[0])


def tabel(arsip, nama):
    return list(csv.DictReader(io.StringIO(ambil(arsip, nama).decode("utf-8-sig"))))


def kolom(baris, *nama):
    return np.array([[float(r[k]) for k in nama] for r in baris])


def muat(arsip, nama, *variabel):
    from scipy.io import loadmat
    return loadmat(io.BytesIO(ambil(arsip, nama)),
                   variable_names=list(variabel), simplify_cells=True)


def nll(logy, theta):
    """NLL total untuk satu titik interior. Pengamatan tetap dalam juta rupiah."""
    q, beta, eta = theta
    periksa(np.isfinite(theta), "Parameter tidak berhingga")
    periksa(q < 2 and beta > 0 and eta > 0, "Parameter di luar domain")
    a = np.log(eta)
    u = logy - a
    t = np.exp(beta*u)
    d = q - 1
    periksa(1+d*t > 0, "Dukungan tidak mencakup data")
    bagian = t if d == 0 else np.log1p(d*t)/d
    return -np.sum(np.log(2-q)+np.log(beta)-a+(beta-1)*u-bagian)


def cek_nll(label, logy, parameter, acuan):
    hitung = np.array([nll(logy, th) for th in parameter])
    selisih = np.abs(hitung-acuan)
    periksa(selisih < 1e-5, "NLL tidak sesuai untuk "+label)
    print(f"Galat mutlak maksimum NLL {label} ({len(hitung)} titik) = {max(selisih):.9g}")


def lokal(nama):
    with (DATA / nama).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def audit(folder):
    cfg, = lokal("AHABC_konfigurasi.csv")
    periksa(cfg["Mode"] == "FINAL", "Mode AHABC berbeda")
    for nama, nilai in (("MaxFE_per_run", BATAS), ("JumlahReplikasi", JUMLAH),
                        ("SeedAwal", BENIH), ("FoodNumber", SN), ("limit", LIMIT), ("C", C)):
        periksa(int(cfg[nama]) == nilai, "Konfigurasi berbeda untuk " + nama)
    runs = lokal("AHABC_400_replikasi.csv")
    th = kolom(runs, "q", "beta", "eta_juta")
    seed, j, f, abc, nm, s, c = kolom(
        runs, "Seed", "NLL", "NFE", "NFE_ABC", "NFE_NM", "Nscout", "Cycles").T
    periksa(len(runs) == JUMLAH, "Jumlah hasil AHABC")
    periksa(seed == BENIH + np.arange(JUMLAH), "Urutan seed")
    periksa(all(r["Status"] == "maxFE" and not r["ErrorMessage"] for r in runs), "Status AHABC")
    periksa(f == BATAS, "Evaluasi belum mencapai batas")
    periksa(f == abc + nm, "Dekomposisi evaluasi")
    periksa(np.isfinite(j) & (j < 1e99), "NLL tidak sah")
    periksa(np.isfinite(th), "Taksiran tidak berhingga")
    periksa(th[:, 0] < (2 * th[:, 1] + 2) / (th[:, 1] + 2), "Momen kedua")
    i = j.argmin()
    periksa((j == j[i]).sum() == 1 and i == 148, "Hasil terbaik berbeda")
    terbaik, = lokal("AHABC_model_terbaik.csv")
    periksa(int(terbaik["SeedTerbaik"]) == seed[i] and float(terbaik["NLL_AHABC"]) == j[i],
            "Nilai NLL atau seed terbaik berbeda")
    periksa(th[i] == kolom([terbaik], "q_AHABC", "beta_AHABC", "eta_AHABC")[0],
            "Parameter terbaik berbeda")
    print(f"AHABC pada data tetap, {len(runs)} seed, seluruhnya maxFE = {BATAS}.")
    print(f"Siklus minimum, median, maksimum = {min(c):g}, {np.median(c):g}, {max(c):g}")
    for nama, nilai in zip(("q", "beta", "eta"), th.T):
        print(f"{nama}  rerata = {nilai.mean():.15g}  simpangan baku sampel = {nilai.std(ddof=1):.10g}")
    print(f"NLL min = {min(j)!s}  maks = {max(j)!s}  rentang = {np.ptp(j):.12g}")
    print(f"Terbaik s = {i+1}, seed = {seed[i]:.0f}, siklus = {c[i]:g}, S = {s[i]:g}")
    print(f"Evaluasi ABC = {abc[i]:g}, Nelder-Mead = {nm[i]:g}")
    print("q, beta, eta =", *th[i])
    with (folder / 'tahap_pencarian.csv').open('w', newline='', encoding='utf-8') as dest:
        out = csv.writer(dest, lineterminator='\n')
        out.writerow(('s','seed_min_CSV','rentang_NLL','SD_q','SD_beta','SD_eta','median_siklus'))
        for n in (50, 100, 200, 300, 400):
            simpangan = [v.std(ddof=1) for v in th[:n].T]
            out.writerow((n, int(seed[j[:n].argmin()]), np.ptp(j[:n]), *simpangan, np.median(c[:n])))

    print("\nJejak akhir siklus percobaan terbaik")
    trace = lokal("AHABC_trace_run_terbaik.csv")
    param = kolom(trace, "q", "beta", "eta_juta")
    siklus, eva, scout, minta, lokal_nm, kum, js, jp = kolom(
        trace, "Iterasi", "NFE", "Nscout_Kumulatif", "NS_Diminta",
        "NFE_NM_Siklus", "NFE_NM_Kumulatif", "NLL_GlobalTerbaik", "NLL_TerbaikPopulasi").T
    periksa(np.array_equal(siklus, np.arange(c[i]+1)), "Siklus hilang")
    periksa(np.diff(eva)>0, "Jumlah evaluasi tidak naik")
    periksa(np.diff(scout)>=0, "Jumlah penggantian turun")
    periksa(js == np.minimum.accumulate(jp), "Rekor NLL tidak sesuai dengan populasi")
    periksa(minta == np.floor(C * LIMIT * scout), "Alokasi lokal")
    periksa(kum == np.cumsum(lokal_nm), "Akumulasi lokal")
    # Pada jejak ini setiap siklus mencapai akhir fase pengamat.
    periksa(eva == SN + 2 * SN * siklus + scout + kum, "Perincian evaluasi")
    periksa(lokal_nm == np.minimum(minta, BATAS - (eva - lokal_nm)), "Pemakaian jatah lokal")
    periksa(np.array_equal([eva[-1], scout[-1], kum[-1], js[-1]], [f[i], s[i], nm[i], j[i]]),
            "Akhir jejak")
    periksa(param[-1] == th[i], "Parameter akhir jejak")
    awal = int(np.flatnonzero(lokal_nm > 0)[0])
    periksa(awal == 78, "Siklus pencarian lokal pertama")
    print(f"Jumlah catatan = {len(trace)}, siklus pertama Nelder-Mead = {awal}")
    print("Siklus   F      S    Permintaan_NM    Pemakaian_NM    NLL_terbaik")
    for r in [0, 1, 10, 50, awal-1, awal, awal+1, len(trace)-2, len(trace)-1]:
        print(f"{r:5d}  {eva[r]:6.0f}  {scout[r]:3.0f}  {minta[r]:10.0f}  "
              f"{lokal_nm[r]:14.0f}         {js[r]:.10f}")

    print("\nPencarian pembanding")
    for nama, jumlah, dekat in ((SEPULUH, 10, 9), (MULAI, 60, 53)):
        tabel_awal = lokal(nama)
        ids, nilai, flag, delta = kolom(tabel_awal, 'Start', 'NLL_Final', 'Exitflag', 'DeltaNLL').T
        periksa(np.array_equal(ids, np.arange(1, jumlah+1)), "Urutan titik awal")
        periksa(np.isclose(nilai - nilai.min(), delta, rtol=1e-12, atol=1e-8), "Selisih NLL")
        ok = flag == 1
        lolos = ok & (np.abs(delta) <= 1e-5)
        periksa(lolos.sum() == dekat, "Banyak titik yang dekat dengan optimum tercatat")
        print(f"{jumlah} titik awal, {ok.sum()} konvergen, {lolos.sum()} konvergen dalam toleransi.")
    periksa(ok.sum() == 56 and nilai.argmin() == 0, "Hasil 60 titik awal")
    print("Konvergen di luar toleransi =", *ids[ok & ~lolos].astype(int))
    print("Tanpa status konvergen =", *ids[~ok].astype(int))
    return th, j, param, js, f, c


def audit_privat(lengkap, th, j, param, js, f, c):
    print("\nPemeriksaan tambahan dengan arsip privat")
    for nama in (MULAI, SEPULUH):
        periksa(tabel(lengkap, nama) == lokal(nama), "Isi CSV berbeda untuk " + nama)
    ringkas, = tabel(lengkap, 'TA45_AUDIT_400RUN_RINGKASAN.csv')
    for k, x in [('Rows', JUMLAH), ('ValidRuns', JUMLAH), ('InvalidRuns', 0),
                 ('UniqueSeeds', JUMLAH), ('StopMaxFE', JUMLAH), ('MedianCycles', np.median(c)),
                 ('MaximumNFE', f.max())]:
        periksa(float(ringkas[k]) == x, "Ringkasan berbeda untuk " + k)
    statistik = {r['Parameter']: r for r in tabel(lengkap, 'TA45_AUDIT_400RUN_STATISTIK.csv')}
    for k, x in zip(('q','beta','eta_juta','NLL','NFE','Cycles'), [*th.T, j, f, c]):
        for label, val in [('Mean', x.mean()), ('Median', np.median(x)), ('SD', x.std(ddof=1)),
                           ('Minimum', x.min()), ('Maximum', x.max()), ('Range', np.ptp(x))]:
            acuan = float(statistik[k][label])
            # Perubahan NLL beberapa satuan digit terakhir memengaruhi SD.
            # Hitung selisih terhadap pusat dekat nol agar akumulasi stabil.
            if (k, label) == ("NLL", "SD"):
                sd = np.std(x - x.min(), ddof=1)
                print(f"SD NLL yang dipusatkan = {sd:.8g}, SD arsip = {acuan:.8g}.")
                print("SD NLL dicatat terpisah karena peka terhadap pembulatan pada skala ini.")
            else:
                periksa(np.isclose(acuan, val, rtol=1e-10, atol=1e-14),
                        f"Statistik {label} berbeda untuk {k}")
    print("Ringkasan dan statistik lainnya sesuai dalam toleransi.")
    with ZipFile(io.BytesIO(ambil(lengkap, "TA45_GOF_AUDIT_BUNDLE.zip"))) as bundle:
        y = kolom(tabel(bundle, 'OBSERVED_Y.csv'), "y")[:, 0]
    periksa(len(y) == 23616 and np.isfinite(y).all() and min(y)>0, "Data tidak sah")
    logy = np.log(y)
    cek_nll("AHABC", logy, th, j)
    cek_nll("jejak", logy, param, js)
    i = j.argmin()
    fit = muat(lengkap, "TA45_TAHAP_LANJUT_01.mat", "fitQ60")["fitQ60"]
    selesai = muat(lengkap, "TA45_MLE_QWEIBULL_60START_SELESAI.mat", "fitQ60")["fitQ60"]
    ck = muat(lengkap, "TA45_MLE_60START_CHECKPOINT.mat",
              "completed60","bestStart60","D60","I60","P60","bestNLL60")
    diag = fit["startDiagnostics"]
    awal60 = fit["startInitialTheta"]
    akhir60 = fit["startParameterDiagnostics"]
    periksa(diag.shape == (60,5) and fit["likelihood"]=="continuous", "Bentuk fitQ60")
    periksa(ck["completed60"] == 1, "Titik awal belum selesai")
    for acuan, nama, field in [(diag,"D60","startDiagnostics"),(awal60,"I60","startInitialTheta"),
                               (akhir60,"P60","startParameterDiagnostics")]:
        periksa(ck[nama] == acuan, "Data checkpoint berbeda")
        periksa(selesai[field] == acuan, "Hasil akhir MAT berbeda")
    baris60 = lokal(MULAI)
    for acuan, cols in [(diag, ("Start","NLL_Initial","NLL_Final","Exitflag","FunctionCount")),
                        (awal60, ("q0","beta0","eta0")), (akhir60, ("qFinal","betaFinal","etaFinal"))]:
        periksa(np.isclose(acuan, kolom(baris60,*cols),rtol=1e-13,atol=1e-13), "CSV 60 berbeda dari MAT")
    awal_id, j0, jf, flag, cnt = diag.T
    k = jf.argmin()
    periksa(int(awal_id[k]) == fit["bestStart"] == ck["bestStart60"], "Titik terbaik tidak sesuai")
    periksa(jf[k] == fit["NLL"] == ck["bestNLL60"], "NLL terbaik tidak sesuai")
    periksa(akhir60[k] == fit["theta"], "Parameter pembanding tidak sesuai")
    cek_nll("fitQ60 dari MAT", logy, akhir60, jf)
    ok = flag == 1
    dekat = (jf-jf[k]) <= 1e-5
    print("Likelihood =", fit["likelihood"], "   Exitflag 1 =", ok.sum(), "   Dalam toleransi =", (ok & dekat).sum())
    print("Konvergen di luar toleransi =", *awal_id[ok & ~dekat].astype(int))
    print("Tanpa status konvergen =", *awal_id[~ok].astype(int))
    print(f"Titik terbaik = {k+1}  evaluasi = {cnt[k]:g}  NLL awal = {j0[k]:.10f}")
    print("Parameter awal =", *awal60[k])
    print("Parameter akhir =", *fit["theta"])
    print("NLL tersimpan =", fit["NLL"])
    print(f"NLL hitung ulang = {nll(logy,fit['theta']):.12f}")
    print(f"|NLL terbaik AHABC (CSV) - NLL fitQ60 (MAT)| = {abs(j[i]-jf[k]):.12g}")
    pembanding, = tabel(lengkap, "TA45_AHABC_VS_MLE_INDEPENDEN.csv")
    print("DeltaNLL_IndependentMinusAHABC pada tabel terpisah =", pembanding["DeltaNLL_IndependentMinusAHABC"])
    print("Delta pada tabel terpisah memakai pembanding lain. Selisih sangat kecil bergantung pada presisi.")
    print("Audit ini menghitung ulang NLL pada parameter tersimpan, tanpa mengulang optimisasi.")


def pilih_zip(path):
    if path.is_file():
        return path
    pilihan = list(path.glob("HASIL_RITL_LENGKAP_*.zip"))
    periksa(len(pilihan) == 1, "Berikan satu arsip HASIL_RITL_LENGKAP_*.zip atau lokasinya.")
    return pilihan[0]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--arsip", type=Path, help="Folder arsip atau ZIP HASIL_RITL_LENGKAP.")
    parser.add_argument("--keluaran", type=Path, default=LOKASI / 'hasil',
                        help="Direktori untuk tahap_pencarian.csv")
    args = parser.parse_args()
    args.keluaran.mkdir(parents=True, exist_ok=True)
    rekaman = audit(args.keluaran)
    if args.arsip:
        with ZipFile(pilih_zip(args.arsip)) as z:
            audit_privat(z, *rekaman)
    else:
        print("Tanpa --arsip, NLL tidak dihitung ulang dari data asli.")
