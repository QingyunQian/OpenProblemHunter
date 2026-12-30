import numpy as np,csv
from pathlib import Path
def get(f):
    with open(f) as h:rows=list(csv.DictReader(h))
    return {k:np.array([float(r[k]) for r in rows]) for k in rows[0]}
def slope(k,s):
    return 2+np.polyfit(np.log(k),np.log(s),1)[0]
for f in sorted(Path('data').glob('*_spectra.csv')):
    d=get(f)
    fr=get(str(f).replace('spectra','frames'))
    ok=(d['cnt_all']>0)&(d['S_all']>0)
    k=d['k_mean_all'][ok]
    s=d['S_all'][ok]
    p=ok[:10].sum()
    eta=[slope(k[:m],s[:m]) for m in range(3,8)]
    z=np.column_stack([fr['Sall_'+str(i)] for i in np.where(ok[:10])[0]])
    blocks=np.array_split(np.arange(len(z)),4)
    loo=[slope(k[:p],np.delete(z,b,axis=0).mean(0)) for b in blocks]
    print(f.name[:-12],len(z),p, int(sum(d['cnt_all'][:10])),*(round(i,3) for i in [k[0],k[p-1],slope(k[:p],s[:p]),min(loo),max(loo),*eta]))
    if '32k_111_l18.5' in f.name:print('lag one',np.round([np.corrcoef(a[1:],a[:-1])[0,1] for a in z.T],4))
