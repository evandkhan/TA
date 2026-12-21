"""Reproduksi tabel Bab 4.6 dan 4.7 tanpa klaim individual. Uang dalam juta rupiah."""
from pathlib import Path
from math import exp, expm1, sqrt, isfinite, log1p, log, inf
import numpy as np
import pandas as pd
from scipy.special import betaln, betainc, gammaln, gammaincc

ROOT = Path(__file__).resolve().parent
ACUAN = ROOT / 'acuan'
HASIL = ROOT / 'hasil'
TINGKAT = {0.90:'90p0',0.95:'95p0',0.975:'97p5',0.99:'99p0',0.995:'99p5'}


def baca(nama):
    return pd.read_csv(ACUAN / nama, float_precision='round_trip')


def kuantil(q, beta, eta, p):
    if not (q < 2 and beta>0 and eta>0 and 0 <= p < 1
            and all(map(isfinite,(q,beta,eta,p)))):
        raise ValueError("Periksa parameter dan p.")
    u = -log1p(-p)
    x = u if q == 1 else expm1(u*(q-1)/(2-q))/(q-1)
    return eta * x**(1/beta)


def momen(q, beta, eta, p, r):
    """M_r(v_p), tanpa normalisasi. Formula stabil pada rentang parameter TA."""
    kuantil(q,beta,eta,p)  # pemeriksaan domain
    if not isfinite(r) or r<0:
        raise ValueError("Orde momen harus nonnegatif dan berhingga.")
    if r == 0:
        return 1-p
    if q>1 and q >= (2*beta+r)/(beta+r):
        return inf
    t = r/beta
    if q == 1:
        return eta**r * exp(gammaln(1+t))*gammaincc(1+t,-log1p(-p))
    d = abs(q-1)
    k = (2-q)/d
    # Evaluasi Beta pada peluang komplemen secara langsung.
    x = exp(log1p(-p)/k)
    a = k-t if q>1 else k
    return exp(r*log(eta)+log(k)-t*log(d)+betaln(a,1+t))*betainc(a,1+t,x)


def risiko(q,beta,eta,p):
    v = kuantil(q,beta,eta,p)
    m1,m2 = (momen(q,beta,eta,p,r) for r in (1,2))
    if not isfinite(m1):
        raise ValueError("TCE tidak berhingga, TV terhadap TCE tidak terdefinisi.")
    mu = m1/(1-p)
    tv = m2/(1-p)-mu**2
    if not tv >= 0:
        raise ArithmeticError("TV negatif atau tak terdefinisi. Periksa presisi.")
    return dict(VaR=v,M1=m1,M2=m2,TCE=mu,TV=tv,TSD=sqrt(tv))


def koefisien(acuan, target):
    if not (isfinite(target) and target>=0 and 0<acuan['TV']<inf):
        raise ValueError("Kalibrasi memerlukan TV acuan positif berhingga dan target nonnegatif.")
    return (target*acuan['TCE']/acuan['TV'],target*acuan['TCE']/acuan['TSD'])


def premi(r,a,b):
    if not all(isfinite(x) and x>=0 for x in (a,b)):
        raise ValueError('Koefisien harus berhingga dan nonnegatif.')
    lv = a*r['TV'] if a else 0.
    ls = b*r['TSD'] if b else 0.
    return dict(tambahan_TVP=lv,tambahan_TSDP=ls,TVP=r['TCE']+lv,TSDP=r['TCE']+ls)


def sama(x,y):
    np.testing.assert_allclose(x,y,rtol=2e-10,atol=1e-10)


def selisih(a,b):
    """Selisih berpasangan pada p=0,99, urutan tipe 1 dari 10.000 replikasi."""
    gof = baca('GOF.csv').set_index('Statistic')
    batas = gof.loc[['KS_RoundedRp','AD_ContinuousScore_RoundedCalibration'],'Observed'].values
    hasil = []
    for seri in ('P','NP'):
        t = baca(seri+'_99.csv')
        if not (np.array_equal(t.Replicate,np.arange(1,10001)) and (t.Valid==1).all()):
            raise ValueError(f"Indeks atau status seri {seri} tidak lengkap.")
        sama(t.TV_99p0,t.TSD_99p0**2)
        sama(t.TVP_99p0_L10,t.TCE_99p0+a*t.TV_99p0)
        sama(t.TSDP_99p0_L10,t.TCE_99p0+b*t.TSD_99p0)
        counts=(t[['KS','AD']].values>=batas).sum(0)
        np.testing.assert_array_equal(counts,[0,0] if seri=='P' else [5915,5266])
        z=t.TVP_99p0_L10-t.TSDP_99p0_L10
        for nama,x in [('TVP',t.TVP_99p0_L10),('TSDP',t.TSDP_99p0_L10),('TVP-TSDP',z)]:
            lo,hi=np.quantile(x,[.025,.975],method='inverted_cdf')
            hasil.append(dict(seri=seri,ukuran=nama,B=len(x),bawah=lo,atas=hi,
                              lebar=hi-lo,minimum=x.min(),positif=int((x>0).sum())))
    return pd.DataFrame(hasil)


def main():
    HASIL.mkdir(exist_ok=True)
    titik = baca('POINT_ESTIMATE.csv').iloc[0]
    theta = (titik.q,titik.beta,titik.eta_juta)
    ref = risiko(*theta,.95)
    beban = baca('LOADING.csv').set_index('TargetPercent')
    data = []
    for p,k in TINGKAT.items():
        r=risiko(*theta,p)
        for j in ('VaR','TCE','TV','TSD'):
            sama(r[j],titik[j+'_'+k])
        for persen in [0,5,10,20]:
            a,b=koefisien(ref,persen/100)
            sama([a,b],beban.loc[persen].values)
            u=premi(r,a,b)
            for j in ('TVP','TSDP'):
                sama(u[j],titik[f'{j}_{k}_L{persen}'])
            data.append(dict(p=p,target_persen=persen,**r,a=a,b=b,**u,
                    selisih=u['TVP']-u['TSDP'],harapan_jumlah_per_100=round(100*(1-p),9),
                    harapan_nominal_ekor_per_100=100*r['M1']))
    pd.DataFrame(data).to_csv(HASIL/'premi.csv',index=False)
    a,b=koefisien(ref,.1)
    iv=selisih(a,b)
    iv.to_csv(HASIL/'interval_99.csv',index=False)
    models=[]
    for t in baca('TA45_MLE_PERBANDINGAN_EMPAT_MODEL.csv').itertuples():
        # Baris q-Weibull naskah memakai acuan 60 titik, bukan rekap empat model.
        par=theta if t.Model=='q-Weibull' else (t.q,t.beta,t.eta_juta)
        r=risiko(*par,.99)
        models.append(dict(model=t.Model,q=par[0],beta=par[1],eta=par[2],**r,**premi(r,a,b)))
    pd.DataFrame(models).to_csv(HASIL/'empat_model_99.csv',index=False)
    q,beta,eta=theta
    q2=(2*beta+2)/(beta+2)
    mean=momen(*theta,0,1)
    scenarios=[]
    for qi in (1.56,1.60,1.65,q,1.666,1.669,q2,1.671):
        for mode,scale in [('skala_tetap',eta),('rerata_tetap',mean/momen(qi,beta,1,0,1))]:
            r=risiko(qi,beta,scale,.99)
            scenarios.append(dict(q=qi,q2_batas=q2,skenario=mode,eta=scale,
                            rerata=momen(qi,beta,scale,0,1),**r,**premi(r,a,b)))
    pd.DataFrame(scenarios).to_csv(HASIL/'sensitivitas_q.csv',index=False)
    # Laporkan efek ekstrapolasi dengan pusat mu_p dan penyebut 1-p tetap.
    v=183.7872
    s=exp(-(2-q)/(q-1)*log1p((q-1)*(v/eta)**beta))
    m0,m1,m2=[momen(*theta,1-s,j) for j in (0,1,2)]
    r=risiko(*theta,.99)
    c=(m2-2*r['TCE']*m1+r['TCE']**2*m0)/.01
    d=pd.read_csv(HASIL/'audit_observasi.csv').set_index('p').loc[.99]
    sama([100*m0/.01, c, 100*c/r['TV'], a*c],
         [d.peluang_di_atas_maks_dalam_ekor_pct,d.kontribusi_tv,d.kontribusi_tv_pct,d.kontribusi_tambahan_tvp_10])
    pd.DataFrame([dict(maksimum=v,M0=m0,M1=m1,M2=m2,porsi_kunjungan=m0/.01,
                      porsi_nominal=m1/r['M1'],kontribusi_TV=c,porsi_TV=c/r['TV'],
                      kontribusi_tambahan_TVP=a*c)]).to_csv(HASIL/'di_atas_maksimum.csv',index=False)
    print('Sesuai dengan arsip untuk 5 tingkat dan 4 target. Satuan uang dalam juta rupiah.')
    print(pd.DataFrame(data).query('target_persen==10')[['p','VaR','TCE','TV','TSD','TVP','TSDP','selisih']].round(6).to_string(index=False))
    print(iv.round(6).to_string(index=False))
    print('Model pada p=99%% memberi kontribusi TV di atas maksimum sampel sebesar %.6f%%.'%(100*c/r['TV']))


if __name__ == '__main__':
    main()
