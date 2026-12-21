"""Jalankan dari mana saja dengan Python 3.10+. Tidak mencari data kunjungan."""
from pathlib import Path
import argparse
import subprocess
import sys

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--lengkap',action='store_true',help='Tambahkan kuadratur seluruh partisi dan grafik NLL.')
    opsi=ap.parse_args()
    root=Path(__file__).resolve().parent
    langkah=[['matlab/cek_sumber.py'],['premi.py'],['grafik.py'],
              ['-m','unittest','discover','-s','tests','-v'],
              ['audit/uji_nll.py'],['verifikasi/cek_pencarian.py']]
    if opsi.lengkap:
        langkah += [['verifikasi/cek_analitik.py'],['verifikasi/grafik_nll.py']]
    for perintah in langkah:
        print('>>> python',' '.join(perintah),flush=True)
        subprocess.run([sys.executable,'-B',*perintah],cwd=root,check=True)
    print('Seluruh pemeriksaan yang dipilih lulus. Lihat hasil/ dan gambar/.')

if __name__=='__main__':
    main()
