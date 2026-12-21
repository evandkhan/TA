"""Periksa B100 v1.2, P dan NP v2.1 langsung dari tiga ZIP hasil RITL.

Gunakan hanya arsip penelitian yang tepercaya. Program tidak mengekstrak data,
tidak menjalankan MATLAB, dan tidak menyimpan data kunjungan. Lihat docs/BOOTSTRAP.md.
"""
from __future__ import annotations

import argparse
import hashlib
import io
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.io import loadmat
from scipy.special import beta as beta_fn, betainc

N = 23_616
FOLDER = 'output/TA45_BOOTSTRAP_V2_1/'
B100 = 'HASIL_BOOTSTRAP_PARAMETRIK_AHABC_RITL_B100_V12'
# Angka dari config percobaan v1.2. Koefisien P dan NP dibaca dari LOADING.csv.
THETA_AWAL = (1.65625580776678, 4.05998719307764, 2.73349097112152)
A_AWAL, B_AWAL = 0.001149668033, 0.051878339312
PROB = {'90p0': .90, '95p0': .95, '97p5': .975, '99p0': .99, '99p5': .995}


def syarat(kondisi, pesan):
    if not kondisi:
        raise ValueError(pesan)


def cocok(x, y, pesan, atol=2e-11, rtol=2e-11):
    """Gagal jika ada NaN/Inf. Pesan tidak mencetak nilai individual."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    syarat(x.shape == y.shape and np.isfinite(x).all() and np.isfinite(y).all()
           and np.allclose(x, y, rtol=rtol, atol=atol), pesan)


def baca(z, nama):
    with z.open(nama) as f:
        return pd.read_csv(f, float_precision='round_trip')


def mat(z, nama, kolom):
    return loadmat(io.BytesIO(z.read(nama)), variable_names=[kolom],
                   simplify_cells=True)[kolom]


def kuantil(u, theta):
    # Ketiga seri arsip ini memakai q > 1.
    q, beta, eta = theta
    z = np.expm1(np.log1p(-u)*(1-q)/(2-q))/(q-1)
    return eta*z**(1/beta)


def risiko(p, theta):
    """VaR, TCE, TV, TSD melalui fungsi Beta tak lengkap untuk q > 1."""
    q, beta, eta = theta
    syarat(np.all((q > 1) & (q < 2) & (beta > 0) & (eta > 0)), 'Domain parameter')
    syarat(np.all(q < (2*beta+2)/(beta+2)), 'Momen kedua tidak berhingga')
    g = (2-q)/(q-1)
    w = (1-p)**(1/g)

    def kondisional(r):
        h = r/beta
        return (g*eta**r/(q-1)**h * beta_fn(g-h, 1+h)
                * betainc(g-h, 1+h, w)/(1-p))

    tce = kondisional(1)
    tv = kondisional(2)-tce**2
    syarat(np.all(tv >= 0), 'Variansi negatif')
    return kuantil(p, theta), tce, tv, np.sqrt(tv)


def nll(y, theta):
    q, beta, eta = theta
    t = np.log(y/eta)
    return np.sum(-np.log((2-q)*beta/eta) - (beta-1)*t
                  + np.log1p((q-1)*np.exp(beta*t))/(q-1))


def gof(y, theta):
    q, beta, eta = theta
    y = np.sort(y)
    n = len(y)
    j = np.arange(1, n+1)

    def logsurv(x):
        return (2-q)/(1-q)*np.log1p((q-1)*(x/eta)**beta)

    # Setiap nominal k rupiah memakai batas (k +/- 0,5) rupiah.
    # Dalam kelompok sama, maksimum pertama ada di akhir, kedua di awal.
    k = np.rint(y*1e6)
    ks = max(np.max(j/n+np.expm1(logsurv((k+.5)/1e6))),
             np.max(-np.expm1(logsurv((k-.5)/1e6))-(j-1)/n))
    ls = logsurv(y)
    ad = -n-np.sum((2*j-1)/n*(np.log(-np.expm1(ls))+ls[::-1]))
    return np.array([ks, ad])


def ringkas(seri, nama, x, **tambahan):
    x = np.asarray(x, float)
    teknik = 'linear' if seri == 'B100' else 'inverted_cdf'
    lo, hi = np.quantile(x, [.025, .975], method=teknik)
    return dict(seri=seri, ukuran=nama, B=len(x), tipe=7 if seri == 'B100' else 1,
                rata_rata=x.mean(), simpangan_baku=x.std(ddof=1),
                batas_bawah=lo, batas_atas=hi, lebar=hi-lo, **tambahan)


def awal(z, hasil):
    dasar = B100+'/'
    d = baca(z, dasar+'bootstrap_hasil_setiap_replikasi.csv')
    prm = baca(z, dasar+'bootstrap_ringkasan_parameter.csv').set_index('Parameter')
    rsk = baca(z, dasar+'bootstrap_ringkasan_risiko_p99.csv').set_index('Ukuran')
    contoh = baca(z, dasar+'contoh_sampel_buatan_replikasi_001.csv').Y_juta_rupiah
    cocok(prm.loc[['q','beta','eta_juta'], 'EstimasiDataAsli'], THETA_AWAL, 'Acuan v1.2')
    syarat(len(d) == 100 and ((d.Status == 'maxFE') & (d.NFE == 200000)
           & (d.NFE == d.NFE_ABC+d.NFE_NM) & (d.Completed == 1)
           & (d.RiskStatus == 'OK') & (d.Momen2Hingga == 1)).all(), 'Status B100')
    for k, start in [('Replication', 1), ('SeedData', 20270000), ('SeedAHABC', 20271000)]:
        syarat(np.array_equal(d[k], np.arange(100)+start), k)
    for i, row in enumerate(d.itertuples()):
        u = np.random.RandomState(int(row.SeedData)).rand(N)
        y = kuantil(u, THETA_AWAL)
        if i == 0:
            cocok(y, contoh, 'B100, sampel pertama')
        cocok([y.mean(), *np.quantile(y, [.5,.9,.95,.99,.999]), y.max()],
              [row.SampleMean, row.SampleMedian, row.SampleP90, row.SampleP95,
               row.SampleP99, row.SampleP999, row.SampleMax], f'B100 sampel {i+1}')
        cocok(nll(y, (row.q, row.beta, row.eta_juta)), row.NLL, f'B100 NLL {i+1}',
              atol=1e-6, rtol=0)
    theta = d[['q', 'beta', 'eta_juta']].to_numpy().T
    margin = (2*theta[1]+2)/(theta[1]+2)-theta[0]
    cocok(margin, d.q2star-d.q, 'Jarak momen kedua B100')
    hasil.append(ringkas('B100','Moment2Margin',margin,minimum=margin.min()))
    for params, sumber in [(theta, d), (np.asarray(THETA_AWAL), rsk.NilaiDataAsli)]:
        v, tce, tv, tsd = risiko(.99, params)
        for k, nilai in zip(['VaR99','TCE99','TV99','TSD99','TVP99','TSDP99'],
                            [v,tce,tv,tsd,tce+A_AWAL*tv,tce+B_AWAL*tsd]):
            cocok(nilai, sumber[k], 'Hasil B100 '+k)
    for tabel in (prm, rsk):
        for k, row in tabel.iterrows():
            item = ringkas('B100', k, d[k])
            cocok([item[x] for x in ['rata_rata','simpangan_baku','batas_bawah','batas_atas']],
                  [row.MeanBootstrap,row.SEBootstrap,row.CI95_Bawah,row.CI95_Atas], 'B100 '+k)
            hasil.append(item)
    hasil.append(ringkas('B100','TVP99_minus_TSDP99',d.TVP99-d.TSDP99))
    print('B100 v1.2 lulus. Sampel dan NLL diperiksa pada 100 replikasi.')


def rumus(tabel, loading):
    q, beta, eta = tabel[['q','beta','eta_juta']].to_numpy().T
    cocok(tabel.tau, beta*(2-q)/(q-1), 'Indeks ekor')
    cocok(tabel.Moment2Margin, (2*beta+2)/(beta+2)-q, 'Jarak momen kedua')
    syarat(((tabel.Moment2Finite == 1) & (tabel.Moment1Finite == 1)).all(), 'Momen')
    for tag, p in PROB.items():
        v, tce, tv, tsd = risiko(p,(q,beta,eta))
        for k, nilai in zip(['VaR','TCE','TV','TSD'],[v,tce,tv,tsd]):
            cocok(tabel[k+'_'+tag], nilai, 'Ukuran risiko '+k+' '+tag)
        for target, row in loading.iterrows():
            suffix = f'_{tag}_L{target}'
            cocok(tabel['TVP'+suffix], tce+row.a_per_juta*tv, 'TVP'+suffix)
            cocok(tabel['TSDP'+suffix], tce+row.b_dimensionless*tsd, 'TSDP'+suffix)


def lanjutan(z, g, metode, y, theta, loading, obs, formal, hasil, cepat):
    folder = FOLDER+metode+'/'
    d = baca(z, folder+'REPLICATES.csv')
    diag = baca(z, folder+'DIAGNOSTICS.csv')
    gu = baca(g, metode+'_GOF_REPLICATES.csv')
    batas = baca(z, folder+'INTERVALS.csv').set_index('Metric')
    for df in (d, diag, gu):
        syarat(np.array_equal(df.Replicate, np.arange(1,10001))
               and (df.Valid == 1).all(), 'Indeks atau status '+metode)
    syarat((diag.NearNumericalBoundary == 0).all(), 'Taksiran dekat batas')
    kolom = d.drop(columns=['Replicate','Valid']).columns
    syarat(len(kolom) == 67, 'Skema v2.1')
    rumus(d, loading)
    statistik = gu[['GOF1','GOF2']].to_numpy()
    matriks = np.empty((len(d),len(kolom)))
    st = np.empty_like(statistik)
    seed0 = 1271116 if metode == 'P' else 2271116
    galat = np.zeros(3)
    for i in range(len(d)):
        nama = folder+f'rep_{i+1:06}.mat'
        rec = mat(z, nama, 'rec')
        syarat(rec['index'] == i+1 and rec['method'] == metode and rec['seed'] == seed0+i
               and rec['ok'] == 1 and rec['zeroRounded'] == 0, nama)
        matriks[i], st[i] = rec['values'], rec['gof']
        # Periksa pemilihan minimum di antara hasil layak yang konvergen.
        audit = rec['audit']
        ds = audit['diagnostics']
        nilai = ds[:,2]
        ok = (ds[:,3] > 0) & np.isfinite(nilai) & (nilai < 1e99)
        syarat(ds.shape[0] == 10 and ok.any(), 'Status titik awal '+nama)
        terbaik = np.where(ok,nilai,np.inf).argmin()
        dekat = (ok & (np.abs(nilai-nilai[terbaik]) <= 1e-5)).sum()
        syarat(dekat >= 2 and dekat == rec['nearBest'] == diag.ConvergedNearBest.iat[i]
               and not np.any((~ok) & (nilai < nilai[terbaik]-1e-5))
               and rec['boundary'] == 0 and rec['NLL'] == nilai[terbaik]
               and np.array_equal(rec['theta'],audit['parameters'][terbaik])
               and np.array_equal(rec['theta'],matriks[i,:3]), 'Seleksi NLL '+nama)
        if not cepat:
            u = np.random.RandomState(seed0+i).rand(N)
            if metode == 'P':
                ys = np.floor(kuantil(u,theta)*1e6+.5)/1e6
            else:
                ys = y[np.floor(N*u).astype(int)]
            delta = np.abs(np.r_[nll(ys,rec['theta'])-rec['NLL'],
                                 gof(ys,rec['theta'])-st[i]])
            syarat(np.all(delta <= [1e-5,1e-9,1e-7]), 'NLL, KS atau AD '+nama)
            galat = np.maximum(galat,delta)
        if (i+1) % 2500 == 0:
            print(f'{metode} selesai {i+1:,} / 10.000', flush=True)
    cocok(matriks, d[kolom], 'MAT dan CSV risiko')
    cocok(st, statistik, 'MAT dan CSV statistik uji')
    ci = np.quantile(matriks, [.025,.975], axis=0,method='inverted_cdf')
    cocok(ci.T,batas.loc[kolom,['Percentile95Lower','Percentile95Upper']], 'Interval tipe 1')
    for i, k in enumerate(kolom):
        hasil.append(ringkas(metode,k,matriks[:,i],minimum=matriks[:,i].min()))
    beda = d.TVP_99p0_L10-d.TSDP_99p0_L10
    hasil.append(ringkas(metode,'TVP_minus_TSDP_99p0_L10',beda,minimum=beda.min(),
                         banyak_positif=int((beda>0).sum())))
    for j, k in enumerate(['KS diskret','AD']):
        x = st[:,j]
        hitung = int((x >= obs[j]).sum())
        p = (1+hitung)/(1+len(x)) if metode == 'P' else None
        q95, q99 = np.quantile(x, [.95,.99], method='inverted_cdf')
        if metode == 'P':
            cocok([obs[j],q95,q99,x.max(),hitung,p,len(x),len(x),0],
                  formal.loc[k,['Observed','Bootstrap95','Bootstrap99','BootstrapMax',
                                'Exceedances','Pvalue','Attempted','Valid','Failed']], 'GOF '+k)
        hasil.append(ringkas(metode, k, x, observasi=obs[j], q95=q95, q99=q99,
                             maksimum=x.max(), melampaui_atau_sama=hitung,
                             proporsi=hitung/len(x), nilai_p_P=p))
    print(metode,'lulus. Titik awal dekat minimum',
          diag.ConvergedNearBest.min(), 's.d.', diag.ConvergedNearBest.max())
    if not cepat:
        print('Selisih absolut maksimum NLL, KS, AD', *galat)


def periksa(z, zformal, hasil, cepat):
    point = baca(z,FOLDER+'POINT_ESTIMATE.csv')
    loading = baca(z,FOLDER+'LOADING.csv').set_index('TargetPercent')
    syarat(list(loading.index) == [0,5,10,20], 'Target loading')
    for target, row in loading.iterrows():
        tambahan = target/100*point.TCE_95p0.iat[0]
        cocok([row.a_per_juta,row.b_dimensionless],
              [tambahan/point.TV_95p0.iat[0], tambahan/point.TSD_95p0.iat[0]], 'Acuan 95%')
    rumus(point,loading)
    formal = baca(zformal,next(n for n in zformal.namelist()
                               if n.endswith('GOF_FINAL_QWEIBULL_FORMAL.csv'))).set_index('Statistic')
    with ZipFile(io.BytesIO(z.read(FOLDER+'TA45_GOF_AUDIT_BUNDLE.zip'))) as g:
        syarat(g.read('TA45_BOOTSTRAP_V2_SOURCE_AT_RUN.m') == g.read('TA45_BOOTSTRAP_V2_CURRENT.m'),
               'Salinan sumber v2.1 berbeda')
        fit = mat(g,'TA45_TAHAP_LANJUT_01.mat','fitQ60')
        theta = fit['theta']
        cocok(theta,point[['q','beta','eta_juta']].iloc[0].to_numpy(),'Parameter fitQ60')
        y = mat(g,'GOF_MODEL_INPUTS.mat','y')
        syarat(y.shape == (N,) and np.all(y > 0), 'Data acuan')
        cocok(nll(y,theta),fit['NLL'],'NLL asli')
        obs = baca(z,FOLDER+'P/GOF.csv').set_index('Statistic').loc[
            ['KS_RoundedRp','AD_ContinuousScore_RoundedCalibration'],'Observed'].to_numpy()
        cocok(gof(y,theta),obs,'Observasi GOF')
        for metode in ('P','NP'):
            lanjutan(z,g,metode,y,theta,loading,obs,formal,hasil,cepat)


def cari(lokasi, awalan):
    kandidat = [x for folder in lokasi for x in
                ([folder] if folder.is_file() else folder.glob('*.zip'))
                if x.name.startswith(awalan) and x.suffix.lower() == '.zip']
    syarat(kandidat, 'ZIP tidak ditemukan untuk '+awalan)
    p = max(kandidat, key=lambda x:(x.stat().st_mtime_ns,x.name))
    print('Arsip',p.name,'SHA256',hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
    return p


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--arsip',type=Path,nargs='+',required=True,
                     help='Folder privat atau tiga jalur ZIP terpisah')
    arg.add_argument('--keluaran',type=Path,default=Path('hasil/audit_bootstrap.csv'))
    arg.add_argument('--cepat',action='store_true',
                     help='Lewati pembangkitan ulang P dan NP. Tetap periksa MAT dan CSV.')
    opsi = arg.parse_args()
    hasil = []
    with ZipFile(cari(opsi.arsip,B100)) as z:
        awal(z,hasil)
    with ZipFile(cari(opsi.arsip,'HASIL_RITL_LENGKAP_')) as z, \
         ZipFile(cari(opsi.arsip,'GOF_FINAL_SUBMISSION_')) as formal:
        periksa(z,formal,hasil,opsi.cepat)
    opsi.keluaran.parent.mkdir(exist_ok=True,parents=True)
    pd.DataFrame(hasil).to_csv(opsi.keluaran,index=False,float_format='%.14g')
    print('Pemeriksaan lulus. Ringkasan agregat tersimpan di',opsi.keluaran)


if __name__ == '__main__':
    main()
