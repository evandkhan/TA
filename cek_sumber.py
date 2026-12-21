"""Periksa sumber MATLAB dalam repo dan, bila tersedia, arsip privat.

Tidak ada kode MATLAB yang dijalankan. Isi arsip dibaca tanpa mengekstrak data.
"""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent


def periksa(benar, pesan):
    if not benar:
        raise ValueError(pesan)


def satu(nama, daftar):
    pilihan = list(daftar)
    periksa(len(pilihan) == 1, 'Perlu tepat satu ' + nama)
    return pilihan[0]


def periksa_repo():
    with (ROOT / 'manifest_sumber.csv').open(encoding='utf8') as f:
        daftar = list(csv.DictReader(f))
    periksa({str(p.relative_to(ROOT).as_posix()) for p in ROOT.glob('*/*.m')}
            == {r['berkas'] for r in daftar}, 'Daftar sumber berubah')
    for baris in daftar:
        p = ROOT / baris['berkas']
        b = p.read_bytes()
        periksa(len(b) == int(baris['byte']) and sha256(b).hexdigest() == baris['sha256'],
                'Isi atau akhir baris berubah pada ' + p.name)
    # Nama fungsi pembantu dibuat berbeda untuk mencegah salah pemanggilan.
    for nama, asal in [('qw_nll','inti'), ('AHABC_qW_one_run','ahabc400')]:
        basis = (ROOT / asal / (nama+'.m')).read_bytes()
        helper = (ROOT / 'b100_v12' / (nama+'_bootstrap.m')).read_bytes()
        for u in (b'qw_nll', b'QW_NLL', b'AHABC_qW_one_run'):
            helper = helper.replace(u + (b'_BOOTSTRAP' if u.isupper() else b'_bootstrap'),u)
        periksa(helper == basis, 'Perbedaan isi pembantu ' + nama)
    print(f'{len(daftar)} berkas MATLAB cocok dengan manifest. Kedua helper B100 konsisten.')


def periksa_arsip(folder):
    import numpy as np
    from scipy.io import loadmat

    arsip = satu('ZIP hasil', folder.glob('HASIL_RITL_LENGKAP_*.zip'))
    paket = satu('ZIP program B100', folder.glob('Paket_Bootstrap_Parametrik_AHABC_RITL_v1_2*.zip'))
    with ZipFile(paket) as z:
        for p in sorted((ROOT/'b100_v12').glob('*.m')):
            nama = satu(p.name, (n for n in z.namelist() if n.endswith('/'+p.name)))
            periksa(z.read(nama) == p.read_bytes(), p.name)
    with ZipFile(arsip) as z:
        awal = 'output/TA45_BOOTSTRAP_V2_1/'
        runner = (ROOT/'bootstrap_v21'/'TA45_BOOTSTRAP_V2.m').read_bytes()
        meta = loadmat(BytesIO(z.read(awal+'METADATA.mat')),
                       variable_names=['meta'], simplify_cells=True)['meta']
        periksa(meta['source'].encode('utf8') == runner, 'Sumber meta berbeda')
        with ZipFile(BytesIO(z.read(awal+'TA45_GOF_AUDIT_BUNDLE.zip'))) as bundle:
            for sufiks in ['SOURCE_AT_RUN','CURRENT']:
                periksa(runner == bundle.read('TA45_BOOTSTRAP_V2_'+sufiks+'.m'), sufiks)
        hasil = loadmat(BytesIO(z.read('output/TA45_TAHAP_LANJUT_01/TA45_TAHAP_LANJUT_01.mat')),
                        variable_names=['fitQ60','S60'], simplify_cells=True)
        S = np.loadtxt(ROOT/'titik_awal_60.csv', delimiter=',')
        periksa(S.shape == (60,3) and np.array_equal(S,hasil['S60']) and
                np.array_equal(S,hasil['fitQ60']['startInitialTheta']) and
                np.array_equal(hasil['fitQ60']['theta'],meta['theta']), 'Titik awal atau theta berbeda')
        nama = satu('ZIP AHABC V4', (x for x in z.namelist() if x.startswith(
                    'output/TA44_AHABC_SOURCE_AUDIT_') and x.endswith('.zip')))
        with ZipFile(BytesIO(z.read(nama))) as abc:
            for p in (ROOT/'ahabc400').glob('*.m'):
                sumber = 'PAKET_TA44_RITL_AHABC_REVISI_V4/matlab/'+p.name
                periksa(abc.read(sumber) == p.read_bytes(), p.name)
    print('Berkas AHABC V4, paket B100 v1.2, sumber v2.1 dan 60 titik awal cocok dengan arsip.')
    print('Paket B100 dibandingkan langsung dengan berkas ZIP. Baca catatan manifest lama di docs/MATLAB.md.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--arsip', type=Path, help='Folder privat berisi dua ZIP asli')
    opsi = parser.parse_args()
    periksa_repo()
    if opsi.arsip:
        periksa_arsip(opsi.arsip)
