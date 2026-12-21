"""Audit lokal. Hanya mencetak jumlah agregat. python cek_kunjungan.py TB2024_fkrtl.xlsx"""
import sys
from collections import Counter
from openpyxl import load_workbook
b=load_workbook(sys.argv[1],read_only=True,data_only=True,keep_links=False)
r=b.active.values
header=list(next(r))
i,j,k,l=[header.index(x) for x in ['FKL10','FKL02','PSTV01','FKL48']]
kunjungan=set()
orang=Counter()
layanan=Counter()
total=0
for row in r:
    layanan[row[i]]+=1
    if row[i]!='RITL':continue
    if row[j] is None or row[k] is None:raise ValueError('Pengenal tidak lengkap')
    kunjungan.add(row[j])
    orang[row[k]]+=1
    total+=row[l]
b.close()
print('RJTL',layanan['RJTL'],'RITL',layanan['RITL'])
print('Kunjungan RITL unik',len(kunjungan))
print('Peserta unik',len(orang))
print('Peserta lebih dari satu kunjungan',sum(n>1 for n in orang.values()))
print('Kunjungan setelah yang pertama',sum(n-1 for n in orang.values()))
print('Total FKL48 RITL dalam rupiah',total)
assert len(kunjungan)==layanan['RITL']==23616
assert total==130389831871
