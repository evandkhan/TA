#!/usr/bin/env python3
"""Audit baca-saja tiga seri bootstrap RITL, tanpa menaksir ulang parameter.

Jalankan python cek_replikasi.py DIREKTORI_ZIP. Gunakan Python 3.10+,
NumPy 1.22+, pandas dan SciPy. Untuk MAT v7.3 gunakan h5py atau libhdf5
dan libhdf5_hl di Linux. Tidak menjalankan kode apa pun dari dalam ZIP.
"""
from __future__ import annotations

import argparse
import ctypes as ct
import ctypes.util
import hashlib
import io
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.io import loadmat


def periksa(kondisi, pesan):
    if not kondisi:
        raise ValueError(pesan)


def cocok(x, y, pesan):
    np.testing.assert_allclose(x, y, rtol=1e-12, atol=1e-13,
                               equal_nan=False, err_msg=pesan)


def pilih(folder, pola):
    daftar = list(folder.glob(pola))
    periksa(len(daftar) == 1, f'Perlu tepat satu berkas {pola}')
    return daftar[0]


def tabel(z, nama):
    return pd.read_csv(io.BytesIO(z.read(nama)), float_precision='round_trip')


def konfigurasi(data):
    """Baca atribut numerik tertentu dari checkpoint.config MATLAB v7.3."""
    bentuk = dict(codeVersion=36, theta0=3, B=1, n=1, a10=1, b10=1, pRisk=1, seedData0=1,
                  seedOpt0=1, **{'optsBase/maxFE': 1})
    dasar = '/checkpoint/config/'
    try:
        import h5py
    except ImportError:
        h5py = None
    if h5py:
        with h5py.File(io.BytesIO(data), 'r') as f:
            return {k: np.asarray(f[dasar+k]).reshape(n) for k, n in bentuk.items()}

    # Alternatif jika paket h5py tidak tersedia di Linux.
    def lib(nama):
        alamat = ct.util.find_library(nama)
        if not alamat:
            raise ImportError('Pasang h5py untuk membuka berkas MATLAB v7.3.')
        return ct.CDLL(alamat)
    h, hl = lib('hdf5_serial'), lib('hdf5_serial_hl')
    hid = ct.c_longlong
    h.H5Fopen.restype = hid
    h.H5Dopen2.restype = hid
    h.H5Dget_space.restype = hid
    h.H5Sget_simple_extent_npoints.restype = hid
    hasil = {}
    with TemporaryDirectory() as tmp:
        p = Path(tmp) / 'checkpoint.mat'
        p.write_bytes(data)
        f = hid(h.H5Fopen(bytes(p), 0, 0))
        periksa(f.value >= 0, 'Berkas HDF5 tidak terbaca')
        try:
            for k, n in bentuk.items():
                nama = (dasar+k).encode()
                d = hid(h.H5Dopen2(f, nama, 0))
                periksa(d.value >= 0, k)
                s = hid(h.H5Dget_space(d))
                jumlah = h.H5Sget_simple_extent_npoints(s)
                h.H5Sclose(s)
                h.H5Dclose(d)
                periksa(jumlah == n, k)
                nilai = (ct.c_double * n)()
                periksa(hl.H5LTread_dataset_double(f, nama, nilai) >= 0, k)
                hasil[k] = np.asarray(nilai).copy()
        finally:
            h.H5Fclose(f)
    return hasil


def awal(z, bukti):
    akar = 'HASIL_BOOTSTRAP_PARAMETRIK_AHABC_RITL_B100_V12/'
    raw = akar + 'bootstrap_hasil_setiap_replikasi.csv'
    periksa(z.read(raw) == bukti.read('bukti_eksekusi/data/bootstrap_AHABC_B100.csv'),
            'Kedua tabel B100 berbeda')
    c = konfigurasi(z.read(akar + 'bootstrap_checkpoint.mat'))
    d = tabel(z, raw)
    prm = tabel(z, akar+'bootstrap_ringkasan_parameter.csv')
    rsk = tabel(z, akar+'bootstrap_ringkasan_risiko_p99.csv')
    versi = ''.join(chr(int(x)) for x in c['codeVersion'])
    print('\ncheckpoint.config.codeVersion =', versi)
    a, b = c['a10'][0], c['b10'][0]
    ahabc = tabel(bukti, 'bukti_eksekusi/data/AHABC_replikasi_berhasil_400.csv')
    j = ahabc.NLL.idxmin()
    cocok(c['theta0'], prm.EstimasiDataAsli, 'Parameter asal')
    cocok(c['theta0'], ahabc.loc[j, ['q','beta','eta_juta']].to_numpy(float),
          'Parameter AHABC terbaik')
    indeks = np.arange(len(d))
    periksa(len(d) == c['B'][0] == 100 and c['n'][0] == 23616 and
            c['pRisk'][0] == .99, 'Ukuran percobaan awal')
    for kol, awal_seed in [('Replication',1), ('SeedData',c['seedData0'][0]),
                           ('SeedAHABC',c['seedOpt0'][0])]:
        periksa(np.array_equal(d[kol], awal_seed + indeks), kol)
    periksa(((d.Status == 'maxFE') & (d.NFE == c['optsBase/maxFE'][0]) &
             (d.Completed == 1) & (d.RiskStatus == 'OK') & (d.Momen2Hingga == 1)
             & (d.q < d.q2star)).all(), 'Status B100')
    # MATLAB rng(seed,'twister') dan rand(n,1) dengan seed positif.
    q, beta, eta = c['theta0']
    sampel1 = tabel(z, akar+'contoh_sampel_buatan_replikasi_001.csv').Y_juta_rupiah
    for i, row in d.iterrows():
        u = np.random.RandomState(int(row.SeedData)).rand(int(c['n'][0]))
        eps = np.finfo(float).eps
        u = np.clip(u, eps, 1-eps)
        y = eta*(-np.expm1(((1-q)/(2-q))*np.log1p(-u))/(1-q))**(1/beta)
        if not i:
            cocok(y, sampel1, 'Sampel pertama')
        ringkas = [y.mean(), *np.quantile(y, [.5,.90,.95,.99,.999], method='linear'), y.max()]
        cocok(ringkas, [row[k] for k in ('SampleMean','SampleMedian','SampleP90',
              'SampleP95','SampleP99','SampleP999','SampleMax')],f'Sampel {i+1}')
        t = np.log(y/row.eta_juta)
        ell = (np.log((2-row.q)*row.beta/row.eta_juta)+(row.beta-1)*t
               -np.log1p((row.q-1)*np.exp(row.beta*t))/(row.q-1))
        cocok(-ell.sum(), row.NLL, f'NLL replikasi {i+1}')
    print('100 sampel kontinu dibangkitkan kembali. Sampel pertama, tujuh statistik')
    print('dan NLL pada taksiran tersimpan tiap replikasi sesuai CSV.')
    cocok(d.TVP99, d.TCE99 + a*d.TV99, 'TVP99')
    cocok(d.TSDP99, d.TCE99 + b*d.TSD99, 'TSDP99')
    print(f'\nB100 V12. CSV identik dengan arsip bukti. Asal AHABC ke-{j+1}, seed {ahabc.Seed[j]}.')
    print('checkpoint.config.theta0 =', *c['theta0'])
    print(f'a10={a}, b10={b}, pRisk=0.99, n=23616. Semua premi sesuai.')
    print('100/100 valid, momen kedua hingga, batas evaluasi', int(c['optsBase/maxFE'][0]))
    print('Seed data', d.SeedData.min(), d.SeedData.max(),
          'seed AHABC', d.SeedAHABC.min(), d.SeedAHABC.max())
    print('Ukuran,rerata,simpangan_baku_sampel,batas_bawah_tipe7,batas_atas_tipe7')
    for ringkas, judul in ((prm, 'Parameter'), (rsk, 'Ukuran')):
        for _, baris in ringkas.iterrows():
            nama = baris[judul]
            x = d[nama].to_numpy()
            angka = [x.mean(), x.std(ddof=1), *np.quantile(x,[.025,.975],method='linear')]
            cocok(angka, [baris[k] for k in ('MeanBootstrap','SEBootstrap','CI95_Bawah',
                                           'CI95_Atas')], nama)
            print(nama, *(f'{v:.12g}' for v in angka), sep=',')


def lanjutan(z, bukti, metode, seed, obs):
    dasar = 'output/TA45_BOOTSTRAP_V2_1/'+metode+'/'
    for nama, lokasi in [('REPLICATES','parameter_bootstrap/'+metode+'_REPLICATES'),
                          ('DIAGNOSTICS','diagnostics/DIAGNOSTICS_'+metode)]:
        periksa(z.read(dasar+nama+'.csv') == bukti.read('bukti_eksekusi/'+lokasi+'.csv'),
                metode+' '+nama)
    d = tabel(z, dasar+'REPLICATES.csv')
    dg = tabel(z, dasar+'DIAGNOSTICS.csv')
    gu = tabel(bukti,'bukti_eksekusi/raw_gof/'+metode+'_GOF_REPLICATES.csv')
    b = 10000
    for df in (d, dg, gu):
        periksa(np.array_equal(df.Replicate, np.arange(1,b+1)) and (df.Valid == 1).all(),
                metode+' indeks atau status')
    batas = tabel(z, dasar+'INTERVALS.csv').set_index('Metric')
    kol = d.drop(columns=['Replicate','Valid']).columns
    hasil = d[kol].to_numpy(float)
    gof = gu[['GOF1','GOF2']].to_numpy(float)
    periksa(np.isfinite(hasil).all() and np.isfinite(gof).all(), 'Nilai tak berhingga')
    matriks = np.empty_like(hasil)
    statistik = np.empty_like(gof)
    diagnostik = np.empty((b,2))
    for i in range(b):
        nama = dasar+f'rep_{i+1:06}.mat'
        r = loadmat(io.BytesIO(z.read(nama)), simplify_cells=True)['rec']
        periksa(r['index']==i+1 and r['method']==metode and r['seed']==seed+i
                and r['ok']==1 and np.isfinite(r['NLL']), nama)
        matriks[i] = r['values']
        statistik[i] = r['gof']
        diagnostik[i] = r['nearBest'], r['boundary']
    cocok(matriks, hasil, 'MAT dan CSV hasil')
    cocok(statistik, gof, 'MAT dan CSV GOF')
    cocok(diagnostik, dg[['ConvergedNearBest','NearNumericalBoundary']], 'Diagnostik')
    ci = np.quantile(matriks,[.025,.975],axis=0,method='inverted_cdf')
    cocok(ci.T, batas.loc[kol,['Percentile95Lower','Percentile95Upper']], 'Interval tipe 1')
    jumlah = (statistik >= obs).sum(axis=0)
    print(f'\n{metode}. 10.000/10.000 valid. MAT dan CSV konsisten untuk {len(kol)} kolom,')
    print('KS, AD dan diagnostik. Seluruh interval 95% tipe 1 sesuai.')
    print('Seed',seed,seed+b-1,'titik awal dekat minimum',
          dg.ConvergedNearBest.min(), dg.ConvergedNearBest.max(),
          'dekat batas', dg.NearNumericalBoundary.sum())
    print('Jumlah KS dan AD >= observasi', *jumlah)
    if metode == 'P':
        print('Nilai-p dengan koreksi tambah satu', *((jumlah+1)/(b+1)))
    else:
        print('Proporsi empiris, bukan nilai-p', *(jumlah/b))
    print('Ukuran,rerata,simpangan_baku_sampel,batas_bawah_tipe1,batas_atas_tipe1')
    for nama in ('q','beta','eta_juta','tau','Moment2Margin','VaR_99p5','TCE_99p5',
                 'TV_99p5','TSD_99p5','TVP_99p5_L10','TSDP_99p5_L10'):
        i = kol.get_loc(nama)
        x = matriks[:,i]
        print(nama, *(f'{v:.12g}' for v in [x.mean(),x.std(ddof=1),*ci[:,i]]), sep=',')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('folder', type=Path, help='Lokasi ketiga arsip ZIP penelitian')
    folder = ap.parse_args().folder
    files = [pilih(folder, pola) for pola in ('HASIL_BOOTSTRAP_PARAMETRIK_AHABC_RITL_B100_V12*.zip',
            'HASIL_RITL_LENGKAP_*.zip', 'PAKET_BUKTI_EKSEKUSI_RITL_*.zip')]
    print('Pemeriksaan hasil tersimpan. Tidak menjalankan kembali optimisasi.')
    for f in files:
        print(f.name, hashlib.sha256(f.read_bytes()).hexdigest())
    with ZipFile(files[0]) as z100, ZipFile(files[1]) as z, ZipFile(files[2]) as bukti:
        awal(z100,bukti)
        r = 'output/TA45_BOOTSTRAP_V2_1/'
        pembanding = tabel(bukti, 'bukti_eksekusi/GOF.csv').set_index('Statistic')
        obs = pembanding.loc[['KS_RoundedRp','AD_ContinuousScore_RoundedCalibration'],
                             'Observed'].to_numpy()
        print('\nSeri lanjutan. KS dan AD observasi', *obs)
        print(tabel(z, r+'LOADING.csv').to_csv(index=False).strip())
        for metode, seed in [('P',1271116), ('NP',2271116)]:
            lanjutan(z, bukti, metode, seed, obs)
    print('\nSeluruh pemeriksaan lulus.')


if __name__ == '__main__':
    main()
