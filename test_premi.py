"""Uji regresi dan sifat formalisme momen, tanpa data individual."""
import math
import unittest
import pandas as pd
import numpy as np
from scipy.integrate import quad

import premi as model


class TestPremi(unittest.TestCase):
    def setUp(self):
        self.theta=(1.656255765622232,4.059986939391,2.733491167875798)
        self.ref=model.risiko(*self.theta,.95)
        self.a,self.b=model.koefisien(self.ref,.1)

    def test_eksponensial(self):
        r=model.risiko(1,1,2,.99)
        self.assertAlmostEqual(r['TCE'],r['VaR']+2)
        self.assertAlmostEqual(r['TV'],4)

    def test_integrasi_densitas(self):
        for q in [.8,1,1.4]:
            b,e,p=3,2,.95
            v=model.kuantil(q,b,e,p)
            ymax=e*(1-q)**(-1/b) if q<1 else math.inf
            def fungsi(y):
                u=(y/e)**b
                h=math.exp(-u) if q==1 else (1+(q-1)*u)**(-1/(q-1))
                return (2-q)*b/e*(y/e)**(b-1)*h
            for r in (0,1,2):
                nilai=quad(lambda y:y**r*fungsi(y),v,ymax,epsabs=1e-11)[0]
                self.assertAlmostEqual(nilai,model.momen(q,b,e,p,r),places=8)

    def test_kalibrasi(self):
        u=model.premi(self.ref,self.a,self.b)
        self.assertAlmostEqual(u['TVP'],u['TSDP'])
        self.assertAlmostEqual(u['TVP'],1.1*self.ref['TCE'])
        self.assertAlmostEqual(u['TVP'],25.750895047777)

    def test_titik_99_dan_selisih(self):
        r=model.risiko(*self.theta,.99)
        u=model.premi(r,self.a,self.b)
        np.testing.assert_allclose([r['VaR'],r['TCE'],r['TV'],r['TSD'],u['TVP'],u['TSDP']],
          [26.437682104,49.905817261,9250.616062630,96.180123012,60.540967947,54.895485214],rtol=1e-9)
        self.assertAlmostEqual(u['TVP']-u['TSDP'],
            self.a*r['TSD']*(r['TSD']-self.ref['TSD']))
        self.assertEqual(round(u['TSDP'],3),54.895)

    def test_batas_dan_nol(self):
        b=4.
        q2=(2*b+2)/(b+2)
        r=model.risiko(q2,b,2,.99)
        self.assertTrue(math.isfinite(r['TCE']) and math.isinf(r['TV']))
        self.assertTrue(math.isinf(model.premi(r,self.a,self.b)['TSDP']))
        self.assertEqual(model.premi(r,0.,0.)['TVP'],r['TCE'])
        with self.assertRaises(ValueError):
            model.risiko(1.81,b,2,.99)
        with self.assertRaises(ValueError):
            model.risiko(1,1,1,1)

    def test_ganti_satuan(self):
        r=model.risiko(*self.theta,.99)
        u=model.premi(r,self.a,self.b)
        q,b,e=self.theta
        w=model.premi(model.risiko(q,b,e*1e6,.99),self.a/1e6,self.b)
        for k in ['TVP','TSDP']:
            self.assertAlmostEqual(w[k]/1e6,u[k],places=8)

    def test_sampel_berpasangan(self):
        iv=model.selisih(self.a,self.b)
        d=iv[iv.ukuran=='TVP-TSDP']
        np.testing.assert_array_equal(d.positif,[10000,10000])
        np.testing.assert_allclose(d[['bawah','atas']],[[2.755623,12.824764],[2.442350,14.786725]],
                                   atol=5.1e-7,rtol=0.)

    def test_b100_dan_persentil(self):
        d=model.baca("B100_99.csv")
        np.testing.assert_array_equal(d.Replication,np.arange(1,101))
        self.assertTrue((d.Momen2Hingga==1).all())
        for u in d.itertuples():
            r=model.risiko(u.q,u.beta,u.eta_juta,.99)
            v=model.premi(r,0.001149668033,0.051878339312)
            np.testing.assert_allclose([r['VaR'],r['TCE'],r['TV'],r['TSD'],v['TVP'],v['TSDP']],
              [u.VaR99,u.TCE99,u.TV99,u.TSD99,u.TVP99,u.TSDP99],rtol=1.e-8)
        np.testing.assert_allclose(np.quantile(d.TVP99-d.TSDP99,[.025,.975],method='linear'),
                                   [2.591012,10.526734],atol=5.1e-7,rtol=0.)

    def test_angka_empiris(self):
        r=pd.read_csv(model.HASIL/'audit_observasi.csv').set_index('p').loc[.99]
        self.assertEqual(r.n_di_atas_model,427)
        self.assertEqual(r.n_di_atas_tvp_10,121)
        self.assertEqual(r.n_di_atas_tsdp_10,136)
        self.assertAlmostEqual(r.es_emp*r.massa,r.jumlah_atas_juta)
        self.assertAlmostEqual(1e8*r.jumlah_atas_juta/r.total_rp,r.bagian_nominal_atas_pct)
        self.assertAlmostEqual(100*r.kontribusi_tv/r.tv,r.kontribusi_tv_pct)


if __name__=='__main__':
    unittest.main()
