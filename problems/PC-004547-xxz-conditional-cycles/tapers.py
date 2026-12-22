"""Regenerate only the spectra. Apply both tapers on each identical spectrum."""
import json,math
import numpy as np
from scipy.linalg import eigh
from itertools import combinations
u=np.geomspace(.002,.6,240)
goe=2*u-u*np.log1p(2*u)
def spectra(L,W,n):
    states=[sum(1<<i for i in c)for c in combinations(range(L),L//2)]
    index={x:i for i,x in enumerate(states)}
    d=len(states)
    m=np.array([[((s>>j)&1)-.5 for j in range(L)]for s in states])
    h=np.zeros((d,d))
    for i,s in enumerate(states):
        for j in range(L-1):
            if m[i,j]!=m[i,j+1]:h[i,index[s^(3<<j)]]=.5
    diag=np.sum(m[:,:-1]*m[:,1:],axis=1)
    rng=np.random.default_rng(4547000+100*L+round(10*W))
    for _ in range(n):
        np.fill_diagonal(h,diag+m@rng.uniform(-W,W,L))
        e=eigh(h,driver='evd',eigvals_only=True,check_finite=False)
        delta=np.diff(e[d//4:3*d//4]).mean()
        x=(e-np.median(e))/delta
        w=np.exp(-.5*(x[:,None]*[12,6]/d)**2)
        yield np.exp((-2j*np.pi)*u[:,None]*x[None,:])@(w/np.linalg.norm(w,axis=0))
print('L W taper ramp ratio-A ratio-B ratio-relaxation')
for row in sorted(json.load(open('averages.json')),key=lambda r:(r[0]['L'],r[0]['W'])):
    t=row[0]
    L,W,d=t['L'],t['W'],t['delta']
    var=np.var(list(spectra(L,W,t['n'])),axis=0,ddof=1)
    for m,rat in zip((12,6),(var/goe[:,None]).reshape(16,15,2).mean(1).T):
        if m==12:assert np.allclose(rat,t['ramp'],rtol=1e-7,atol=1e-8)
        r=next((d/s for j,s in enumerate(u[::15][:-2]) if s>2/t['D'] and np.all(abs(rat[j:]-1)<=.3)),None)
        vals=[r]
        for a in '01':
            f=t[a]['f']
            q=sum(f[:2])/2
            w=next((i*d for i in range(2,len(f)-1) if max(f[i:i+2])<q/2),None) if abs(f[1]-f[0])<=q/2 else None
            vals.append(r/w if r and w else None)
        z=t['0']['c']
        tt=next((s for j,s in enumerate(t['times'][:-5]) if s<2*math.pi/d and max(z[j:j+6])<math.exp(-1)),None)
        vals.append(r*tt/(2*math.pi) if tt and r else None)
        print(L,W,m,*['%.5f'%v if v else '-' for v in vals],flush=True)
