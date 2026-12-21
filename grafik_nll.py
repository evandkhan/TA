"""Visualisasikan nilai NLL minimum yang tercatat per siklus percobaan terbaik."""

import argparse
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

LOKASI = Path(__file__).resolve().parent


def gambar(folder):
    data = np.genfromtxt(LOKASI/'data'/'AHABC_trace_run_terbaik.csv', delimiter=',', names=True)
    c, m = data['Iterasi'], data['NLL_GlobalTerbaik']
    populasi = data['NLL_TerbaikPopulasi']
    if not np.array_equal(c, np.arange(231)) or not np.array_equal(np.minimum.accumulate(populasi), m):
        raise ValueError("Jejak minimum tidak sesuai dengan catatan populasi.")
    if data['NFE'][-1]!=200000 or data['NFE_NM_Kumulatif'][-1]!=176929:
        raise ValueError("Jumlah evaluasi tidak sesuai dengan arsip.")
    awal = int(np.flatnonzero(data['NFE_NM_Siklus'] > 0)[0])
    if awal != 78:
        raise ValueError("Siklus pertama pencarian lokal berbeda.")
    plt.rcParams.update({'font.family':'DejaVu Serif','font.size':9.5,
                         'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    fig, ax = plt.subplots(1, 2, figsize=(7.35, 2.84))
    fig.subplots_adjust(left=.091,right=.984,wspace=.34,top=.865,bottom=.19)
    panel = [
        ('(a) Sepuluh siklus pertama', [0,2,4,6,8,10], [55000,65000,75000,85000], (52200,87600)),
        ('(b) Perubahan setelah siklus ke-10', [10,40,78,120,170,230],
         [54336,54500,54700,54900], (54270,55020)),
    ]
    for a, (title, ticks, yt, ym) in zip(ax, panel):
        a.step(c, m, where='post', lw=1.55, color='k', zorder=3)
        a.set(xlim=(ticks[0],ticks[-1]), xticks=ticks, ylim=ym, yticks=yt, xlabel='Siklus')
        a.set_title(title, fontsize=10.4, pad=8.5, fontweight='bold')
        a.tick_params(labelsize=8.6, length=3)
        a.yaxis.set_major_formatter(FuncFormatter(lambda x,p: format(x,',.0f').replace(',','.')))
        a.grid(axis='y', linewidth=.45, color='.76')
        a.set_axisbelow(True)

    def angka(x):
        return f'{x:,.3f}'.translate(str.maketrans(',.','.,'))

    ax[0].set_ylabel('NLL terbaik', labelpad=3)
    ax[1].axvline(awal, ls='--', color='.35', lw=1)
    ax[1].annotate('Pencarian lokal\npertama',xy=(awal,m[awal-1]),xytext=(103,54670),
                   arrowprops=dict(arrowstyle='->',lw=.85), fontsize=9.5)
    ax[1].text(225,54378,angka(m[-1]),ha='right',fontsize=9)
    ax[0].text(1.45,82500,angka(m[0]),ha='left',fontsize=9)
    fig.savefig(folder/'jejak_nll.pdf',bbox_inches='tight',pad_inches=.025,
                metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--keluaran", type=Path, default=LOKASI / 'hasil',
                        help="Direktori untuk jejak_nll.pdf")
    tujuan = parser.parse_args().keluaran
    tujuan.mkdir(parents=True, exist_ok=True)
    gambar(tujuan)
