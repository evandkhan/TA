"""Pemeriksaan independen menggunakan SciPy. Tidak menimpa hasil MATLAB."""
import argparse
from pathlib import Path
import io
from zipfile import ZipFile
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from scipy.io import loadmat

ROOT=Path(__file__).resolve().parents[1]


def baca(arsip):
    paths=[arsip] if arsip.is_file() else list(arsip.glob('HASIL_RITL_LENGKAP_*.zip'))
    if len(paths)!=1:
        raise ValueError('Berikan satu ZIP hasil lengkap atau folder dengan tepat satu salinan.')
    with ZipFile(paths[0]) as z:
        data=z.read('output/TA45_BOOTSTRAP_V2_1/METADATA.mat')
    meta=loadmat(io.BytesIO(data),variable_names=['meta'],simplify_cells=True)['meta']
    y=np.asarray(meta['y']).ravel()
    if len(y)!=23616 or not np.all(np.isfinite(y)&(y>0)) or int(np.rint(1e6*y).sum())!=130389831871:
        raise ValueError('Sampel atau satuan berbeda dari naskah.')
    return y,np.asarray(meta['theta']).ravel()


def objektif(y):
    # Kompres nilai identik, tetap masukkan multiplikasitas setiap pembayaran.
    nilai,bobot=np.unique(y,return_counts=True)
    logy=np.log(nilai)
    n=bobot.sum()
    jumlah=np.sum(bobot*logy)

    def nll(theta):
        q,b,e=theta
        d=q-1
        v=b*(logy-np.log(e))
        if d<0 and np.log(-d)+v[-1]>=0:
            return 1e100
        if d>0:
            phi=np.logaddexp(0,np.log(d)+v)/d
        elif d==0:
            phi=np.exp(v)
        else:
            phi=np.log1p(d*np.exp(v))/d
        J=np.sum(bobot*phi)-(n*(np.log(2-q)+np.log(b)-b*np.log(e))+(b-1)*jumlah)
        return float(J) if np.isfinite(J) else 1e100
    return nll


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--arsip',type=Path,required=True)
    opts=ap.parse_args()
    y,ref=baca(opts.arsip)
    starts=np.loadtxt(ROOT/'matlab'/'titik_awal_60.csv',delimiter=',')
    if starts.shape!=(60,3):
        raise ValueError('Matriks awal harus 60 x 3.')
    lo=np.array([-10.,.1,max(y.min()*.001,1e-8)])
    hi=np.array([1.999,60.,y.max()*10])
    nll=objektif(y)
    def theta(z):
        return lo+(hi-lo)*expit(z)
    target=nll(ref)
    if abs(target-54335.955041349094)>1e-5:
        raise ValueError('NLL pada parameter acuan berbeda.')
    hasil=[]
    for j,a in enumerate(starts,1):
        u=np.clip((a-lo)/(hi-lo),1e-8,1-1e-8)
        z=np.log(u/(1-u))
        res=minimize(lambda w:nll(theta(w)),z,method='Nelder-Mead',
                     options=dict(maxiter=15000,maxfev=50000,xatol=1e-9,fatol=1e-8))
        if res.success and res.fun<1e99:
            hasil.append((res.fun,j,theta(res.x)))
    if not hasil:
        raise ArithmeticError('Tidak ada pencarian konvergen yang layak.')
    minimum,j,t=min(hasil,key=lambda it:it[0])
    print('SciPy, 60 titik awal. Konvergen dan layak',len(hasil))
    print('Dekat NLL terbaik SciPy (1e-5)',sum(abs(x[0]-minimum)<=1e-5 for x in hasil))
    print('Titik dengan nilai terendah',j,'parameter',np.array2string(t,precision=12))
    print('NLL minimum',minimum,'selisih absolut terhadap NLL acuan',abs(minimum-target))
    if abs(minimum-target)>1e-5:
        raise ArithmeticError('Periksa selisih minimum terhadap arsip MATLAB.')
    print('Minimum konsisten. Urutan titik terbaik dapat berubah akibat aritmetika dan implementasi.')


if __name__=='__main__':
    main()
