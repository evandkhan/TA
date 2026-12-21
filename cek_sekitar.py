"""Perubahan NLL di sekitar taksiran. Tidak menaksir ulang parameter.
Jalankan python cek_sekitar.py PAKET_BUKTI_EKSEKUSI_RITL_20261130.zip
"""
import sys
from io import BytesIO
from zipfile import ZipFile
from scipy.io import loadmat
import numpy as np
from cek_skor import hitung
with ZipFile(sys.argv[1]) as z:
    t=loadmat(BytesIO(z.read('bukti_eksekusi/workspace/TA45_TAHAP_LANJUT_01.mat')),
              variable_names=['fitQ60'],simplify_cells=True)['fitQ60']['theta']
    y=np.loadtxt(z.open('bukti_eksekusi/OBSERVED_Y.csv'),skiprows=1)
assert y.size==23616
f, skor, H=hitung(y,t)
print('NLL acuan',f,'pada',t,'(q, beta, eta)')
print('Koordinat, perubahan, NLL, kenaikan, prediksi Taylor orde dua')
for i,nama in enumerate(['q','beta','ln_eta']):
    for h in [-.001,.001]:
        u=t.copy()
        if i==2: u[i]*=np.exp(h)
        else: u[i]+=h
        g=hitung(y,u)[0]
        aproks=-h*skor[i]*len(y)-.5*h*h*H[i,i]
        print(f'{nama:7s} {h:+.3f} {g:.9f} {g-f:.9f} {aproks:.9f}')
        assert g>f and np.isclose(g-f,aproks,rtol=.006)
print('Keenam titik mempunyai NLL lebih tinggi. Pemeriksaan lokal terbatas pada arah dan langkah yang diuji.')
