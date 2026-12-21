"""Empat gambar vektor Subbab 4.7. Masukan hanya tabel ringkasan yang disertakan."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import pandas as pd
import numpy as np

ROOT=Path(__file__).resolve().parent
SRC=ROOT/'hasil'
OUT=ROOT/'gambar'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,
                     'text.color':'#141414','axes.edgecolor':'#444444'})
DARK='#212121'
MID='#919191'
LIGHT='#dedede'


def angka(x,d=3):
    return f'{x:.{d}f}'.replace('.',',')


def simpan(fig,nama):
    fig.savefig(OUT/(nama+'.pdf'),bbox_inches='tight',pad_inches=.04,
                metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)


def ilustrasi(r95,r99):
    fig,ax=plt.subplots(figsize=(6.6,2.28))
    ax.set_xlim(-.8,30)
    ax.set_ylim(-.8,10)
    ax.axis('off')
    # 95 lingkaran kosong, 4 diarsir abu-abu, 1 hitam.
    for i in range(100):
        x,y=(i%10)*1.07,9-i//10
        ax.scatter(x,y,s=118,c='white' if i<95 else MID if i<99 else 'black',
                   edgecolors='#737373' if i<95 else 'black',linewidths=.85)
    ax.plot([11.4,11.4],[0,9],color=MID,lw=.7)
    for y,c,k,t in [(8.65,'white','95',f'Sampai dengan Rp{angka(r95.VaR)} juta'),
                    (5.12,MID,'4',f'Di atas Rp{angka(r95.VaR)} juta hingga Rp{angka(r99.VaR)} juta'),
                    (1.59,'black','1',f'Di atas Rp{angka(r99.VaR)} juta')]:
        ax.scatter(13,y,s=118,c=c,edgecolors='#333333',linewidths=.9)
        ax.text(14,y,k+' kunjungan',va='center',weight='bold',fontsize=10.5)
        ax.text(14,y-1.25,t,va='center',fontsize=9.4)
    simpan(fig,'47_kunjungan')


def komponen(r):
    fig,ax=plt.subplots(figsize=(6.4,1.94))
    ax.set_xlim(0,71)
    ax.set_ylim(-.52,1.7)
    ax.spines[['left','top','right']].set_visible(False)
    ax.spines['bottom'].set_color('#999999')
    ax.set_xticks(np.arange(0,66,10))
    ax.set_xlabel('Juta rupiah per kunjungan')
    ax.set_yticks([1,0],['TVP','TSDP'],fontweight='bold')
    ax.tick_params(length=0,pad=5,labelsize=9.5)
    for i,key in [(1,'TVP'),(0,'TSDP')]:
        tambahan=r['tambahan_'+key]
        ax.barh(i,r.TCE,height=.52,color=LIGHT,edgecolor='black',linewidth=.65)
        ax.barh(i,tambahan,left=r.TCE,height=.52,color=DARK,edgecolor=DARK)
        ax.text(.5*r.TCE,i,'TCE   '+angka(r.TCE),ha='center',va='center')
        ax.text(r.TCE+tambahan/2,i+.39,'+ '+angka(tambahan),ha='center',fontsize=9)
        ax.text(r[key]+1.1,i,angka(r[key]),ha='left',va='center',weight='bold')
    simpan(fig,'47_komponen')


def pelampauan(d):
    fig,ax=plt.subplots(figsize=(6.4,2.18))
    ax.set_xlim(0,485)
    ax.set_ylim(-.55,3.55)
    ax.spines[:].set_visible(False)
    ax.set_xticks([])
    ax.tick_params(length=0,pad=8)
    n=[d.n_di_atas_model,d.n_di_atas_tce,d.n_di_atas_tsdp_10,d.n_di_atas_tvp_10]
    v=[d.var_model,d.tce,d.tsdp_10,d.tvp_10]
    ax.set_yticks([3,2,1,0],[f'{m}   {angka(t)}' for m,t in zip(['VaR','TCE','TSDP','TVP'],v)])
    for i,x in enumerate(n):
        ax.barh(3-i,x,height=.54,color=[DARK,'#747474',LIGHT,LIGHT][i],
                edgecolor='black',linewidth=.65)
        ax.text(x+9,3-i,f'{int(x)}',va='center',weight='bold')
    ax.text(-19,3.75,'Nilai (juta rupiah)',ha='right',weight='bold',fontsize=9.3)
    ax.text(0,3.75,'Jumlah kunjungan dengan pembayaran lebih besar',weight='bold',fontsize=9.3)
    simpan(fig,'47_pelampauan')


def kontribusi(d):
    fig,ax=plt.subplots(figsize=(6.4,1.88))
    ax.set_xlim(0,121)
    ax.set_ylim(-.5,3.12)
    ax.axis('off')
    for x,color,label in [(0,LIGHT,'Sampai maksimum sampel'),(61,DARK,'Di atas maksimum sampel')]:
        ax.add_patch(Rectangle((x,2.75),4,.31,fc=color,ec='black',lw=.6))
        ax.text(x+5.5,2.9,label,va='center',fontsize=9)
    for i,(nom,x) in enumerate([('Peluang',d.porsi_kunjungan),('Nominal',d.porsi_nominal),
                                 ('Variansi',d.porsi_TV)]):
        y=2-i
        ax.text(-2,y,nom,ha='right',va='center')
        ax.barh(y,100*(1-x),height=.5,color=LIGHT,ec='black',lw=.7)
        ax.barh(y,100*x,height=.5,left=100*(1-x),color=DARK,ec='black',lw=.7)
        ax.text(103,y,angka(100*x,2)+'%',ha='left',va='center',weight='bold')
    simpan(fig,'47_kontribusi')


def main():
    OUT.mkdir(exist_ok=True)
    r=pd.read_csv(SRC/'premi.csv').query('target_persen==10').set_index('p')
    d=pd.read_csv(SRC/'audit_observasi.csv').set_index('p').loc[.99]
    ilustrasi(r.loc[.95],r.loc[.99])
    komponen(r.loc[.99])
    pelampauan(d)
    kontribusi(pd.read_csv(SRC/'di_atas_maksimum.csv').iloc[0])


if __name__=='__main__':
    main()
