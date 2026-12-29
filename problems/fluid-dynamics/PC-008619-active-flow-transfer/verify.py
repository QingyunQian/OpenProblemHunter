"""Analyze temporal averages from two simulations. SPDX-License-Identifier: Apache-2.0"""
from pathlib import Path
import numpy as np
import sys

def report(path):
    d=np.load(path)
    m=d['shells']
    dk=float(d['dk'])
    k=m*dk
    k0=k*np.sqrt(-2*d['alpha'])
    full=d['budget']
    b=full[:,:,m]
    tri=d['tri']
    step=(len(b)-1)//(len(tri)-1)
    assert len(b)==len(d['sha256'])==len(np.unique(d['sha256']))
    detail=b[::step]
    assert abs(tri[:,:,:,:3].sum(3)-detail[:,1,:,None]).max()<2.e-9
    E,P,l,c=b.mean(0)
    z=tri.mean(0)
    sub=z[:,:,:3].sum(2)
    print('name',path.stem,'N_t',len(b),'N_tri',len(tri),'stride',step,'dk',round(dk,6))
    signed=-(l+c)/3.5
    q=slice(1,-1)
    print('global energy, high-k energy fraction and stationarity |budget-flux|/flux',
          np.round([full[:,0].mean(0).sum()*dk,full[:,0,-8:].sum()/full[:,0].sum(),
                    np.linalg.norm((P-signed)[q])/np.linalg.norm(P[q])],6))
    def ratios(e,p):
        t=k*e/abs(p)
        local=np.sqrt(k**3*e)
        return np.array([t*np.sqrt(k0*local),t*local,t*k0])
    def slope(y,q=q):
        return np.polyfit(np.log(k[q]),np.log(abs(y[q])),1)[0]
    def score(E,P,q):
        R=ratios(E,P)[:,q]
        return np.array([np.exp(np.log(R).mean(1)),np.log(R).std(1)])
    sweep=np.sqrt(z[:,1,3]/(2*detail[:,0].mean(0)*dk))/k0
    print('k E Pi -B/lambda Pi_sub IR4 UV4 band4 low_adv4 tau/tau_g low_adv_RMS/(k v0)')
    for j,a in enumerate(k):
        print(' '.join('%8.4f'%x for x in [a,E[j],P[j],signed[j],sub[j,1],
                             *z[j,1,:3],z[j,1,4],ratios(E,P)[0,j],sweep[j]]))
    for a in [q,slice(2,-2),slice(0,None)]:
        print('window: k1, k2, slopes E Pi tau, multipliers G local sweep, log scatter G local sweep')
        print(np.round([k[a][0],k[a][-1],slope(E,a),slope(P,a),slope(k*E/P,a),*score(E,P,a).ravel()],5))
    print('separation, IR UV band low-advector signed shares')
    for i,s in enumerate([2,4,8]):
        R=z[q,i].sum(0)/sub[q,i].sum()
        print(s,np.round(R[[0,1,2,4]],5))
    # Avoid the empty/m=0 low filter in this summary.
    resolved=(m+.5>=6)&(m>=m[1])&(m<=m[-2])
    print('nontrivial IR4: min mean max normalized sweeping RMS',
         np.round([np.min(sweep[resolved]),np.mean(sweep[resolved]),np.max(sweep[resolved])],5))
    print('four blocks: window energy, slopes E Pi tau, IR4 UV4 band4 low advector, G local sweep scatter')
    for B,w in zip(np.array_split(b[:-1],4),np.array_split(tri[:-1],4)):
        e,p=B.mean(0)[:2]
        f=w[:,:,1].mean(0)[q].sum(0)
        r=f/f[:3].sum()
        print(np.round([e[q].sum()*dk,slope(e),slope(p),slope(k*e/p),*r[[0,1,2,4]],*score(e,p,q)[1]],5))
    print('PASS')

if __name__=='__main__':
    files=list(map(Path,sys.argv[1:])) or [Path(__file__).with_name(n+'.npz') for n in ['c','d']]
    for path in files:report(path)
