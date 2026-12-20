import numpy as np
import json, math, glob
out=[]
for path in sorted(glob.glob('L*W*.npz')+glob.glob('../extra22/L*W*.npz')):
    f=path.split('/')[-1]
    if f=="L12W7.npz" and glob.glob('../extra22/L12W70.npz'):continue
    L=int(f[1:f.index('W')])
    W=int(f.split('W')[1].split('.')[0])/(100 if path.startswith('..') else 10)
    D=math.comb(L,L//2)
    with np.load(path)as z:
        Z={k:z[k] for k in z.files}
    n=len(Z['delta'])
    def summary(sl):
        a={k:v[sl]for k,v in Z.items()}
        avg=lambda k:a[k].mean(0)
        t=avg('tau')
        form=a['sff'].var(axis=0,ddof=1)
        goe=2*t-t*np.log(1+2*t)
        m=len(a['delta'])
        def finite(s):
            return [float(v) if np.isfinite(v) else None for v in s]
        row=dict(L=L,W=W,n=m,D=D,delta=avg('delta'),r=avg('ratio'),
                 ramp=(form/goe).reshape(-1,15).mean(1).tolist(),
                 start=t[::15].tolist(),times=avg('tm').tolist())
        for i in '01':
            q=avg('n'+i)
            row[i]=dict(f=finite(avg('e'+i)/np.maximum(q,1.e-50)),c=finite(avg('C'+i)),
                        z=finite(avg('z'+i)),se=finite(a['z'+i].std(0,ddof=1)/m**.5),p=avg('p'+i))
            if 'v'+i in a:row[i]['null']=finite((avg('v'+i)/m)**.5)
        return row
    out.append([summary(slice(None)),summary(slice(None,None,2)),summary(slice(1,None,2))])
with open('averages.json','w')as f:json.dump(out,f,allow_nan=False)
