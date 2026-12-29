"""Observed-box constraints in an explicitly enumerated two-layer model family."""
from pathlib import Path
from itertools import product
from hashlib import sha256
from urllib.request import urlopen
from io import StringIO
from math import log
import os
import csv
import numpy as np
from scipy.linalg import expm

root="https://raw.githubusercontent.com/ClimateIndicator/data/0f2765dc2e96c98aebceb78fb12cd28fcfb9ac6f/data/base/"
cache=os.environ.get("CLIMATE_DATA_DIR")
raw=sha256()
def data(name):
    p=name+".csv"
    d=(Path(cache)/p.split('/')[-1]).read_bytes() if cache else urlopen(root+p,timeout=150).read()
    raw.update(d)
    return list(csv.DictReader(StringIO(d.decode('utf-8-sig'))))
temps=data('global_mean_temperatures/annual_averages')
ocean=data('earth_energy_imbalance/earth_energy_imbalance')
forcing=[data('effective_radiative_forcing/ERF_'+s+'_aggregates') for s in ('p05','best','p95')]
print('Combined SHA256',raw.hexdigest())
assert raw.hexdigest()=='b9e134e8c1bfdaeb5fd812fc0e9e7c469a90f9fe5e6bf6d83903b827daa4a78c'
F=np.array([[float(r['total']) for r in d] for d in forcing])
assert F.shape==(3,276)
F-=F[:,:100].mean(axis=1,keepdims=True)
zgrid=np.arange(-1.,1.001,.25)
forcing=F[1,:,None]+np.abs(zgrid)*(F[(1+np.sign(zgrid)).astype(int)].T-F[1,:,None])
obs=np.array([float(r['GMST']) for r in temps])
assert len(obs)==176
def windows(x,start):
    return np.array([x[a-start:b-start+1].mean(axis=0) for a,b in
                     [(1971,1990),(1996,2015),(2016,2025)]])-x[1850-start:1901-start].mean(axis=0)
Tobs=windows(obs,1850)
O={int(r['timebound_lower']):[float(r['ocean_full-depth']),float(r['ocean_full-depth_error'])]
   for r in ocean if r['timebound_lower']}
yrs=[1971,2004,2024]
S=1.e21/(4*np.pi*6371000.**2*31557600.)
Hobs=S*np.diff([O[y][0] for y in yrs])/np.diff(yrs)
sig=S*np.sqrt([O[y][1]**2+O[z][1]**2 for y,z in zip(yrs,yrs[1:])])/np.diff(yrs)
print('GMST windows',np.round(Tobs,4),'OHC rates',np.round(Hobs,4),'endpoint scales',np.round(sig,4))
# Exact two-mode solution with piecewise constant annual forcing.
def modes(P):
    lam,g,C,D=P.T
    S=np.zeros((len(lam),2,2))
    S[:,0,0]=(lam+g)/C
    S[:,0,1]=S[:,1,0]=-g/np.sqrt(C*D)
    S[:,1,1]=g/D
    r,U=np.linalg.eigh(S)
    weights=U[:,0,:]**2/C[:,None]
    return r,weights

def hist(P):
    r,w=modes(P)
    # Integrate the step response. Storage is F*t - lambda * integral T.
    jumps=np.diff(forcing,axis=0,prepend=np.zeros((1,len(zgrid))))
    times=np.arange(1750,2026)
    def convolve(t,kernel):
        dt=np.clip(t-times,0,None)
        rr=r[:,:,None]
        K=(w[:,:,None]*(dt/rr+np.expm1(-rr*dt)/rr**2)).sum(axis=1)
        if kernel=='heat':
            K=dt[None,:]-P[:,0,None]*K
        return K@jumps
    def mean(a,b):
        return (convolve(b+1,'T')-convolve(a,'T'))/(b+1-a)
    T=np.stack([mean(a,b)-mean(1850,1900) for a,b in
                [(1971,1990),(1996,2015),(2016,2025)]],axis=2)
    heat=np.stack([convolve(y+.5,'heat') for y in yrs],axis=2)
    return T,.91*np.diff(heat,axis=2)/np.diff(yrs)

def ramp_check(lam,g,C,D):
    # state variables T, Td, F, integral T, constant. Unit doubling ERF.
    slope=log(1.01)/log(2.)
    M=np.array([[-(lam+g)/C,g/C,1/C,0,0],[g/D,-g/D,0,0,0],
                [0,0,0,0,slope],[1,0,0,0,0],[0,0,0,0,0.]])
    mid=1/slope
    return (expm(M*(mid+10))[3,4]-expm(M*(mid-10))[3,4])/20

def ramp(P):
    r,w=modes(P)
    mid=log(2.)/log(1.01)
    return (w*(mid/r-1/r**2+
            (np.exp(-r*(mid-10))-np.exp(-r*(mid+10)))/(20*r**3))).sum(axis=1)/mid

def analyze(step):
    out=[]
    P=np.array(list(product(np.arange(.5,2.501,step),(.45,.73,1.05),(5.,7.3,10.),(75.,106.,150.))))
    T,H=hist(P)
    errT=abs(T-Tobs).max(axis=2)
    errH=(abs(H-Hobs)/sig).max(axis=2)
    for change in (-.30,0.,.30):
        R=ramp(P+[change,0.,0.,0.])
        for i,iz in zip(*np.where((errT<=.15)&(errH<=1.5))):
            out.append([errT[i,iz],errH[i,iz],zgrid[iz],change,*P[i],R[i]])
    out=np.array(out)
    print('Feedback grid %.3f'%step)
    for t,h,tag in [(.10,1.,'main'),(.075,1.,'tighter T'),(.15,1.,'wider T'),(.10,1.5,'wider uptake')]:
        a=out[(out[:,0]<=t)&(out[:,1]<=h)]
        if not len(a):
            print(tag,'empty')
            continue
        print('%s history triples %d, central F2 %.4f ... %.4f, independent F2 %.4f ... %.4f'%
            (tag,len(a)//3,a[:,8].min()*3.93,a[:,8].max()*3.93,
             a[:,8].min()*3.46,a[:,8].max()*4.40))
        if tag=='main':
            for d in (-.3,0.,.3):
                q=a[a[:,3]==d]
                print('pattern %+.2f at 3.93 %.4f ... %.4f'%(d,q[:,8].min()*3.93,q[:,8].max()*3.93))
            for idx in [a[:,8].argmin(),a[:,8].argmax()]:
                _,_,z,d,lam,g,C,D,s=a[idx]
                T,H=hist(np.array([[lam,g,C,D]]))
                assert abs(s-ramp_check(lam+d,g,C,D))<1e-10
                iz=list(zgrid).index(z)
                print('endpoint z,d,lambda,g,C,D',np.round(a[idx,2:8],4),
                      'T',np.round(T[0,iz],4),'H',np.round(H[0,iz],4))
            linked=a[:,8]*(3.93+.47*a[:,2])
            print('co-moving doubled forcing %.4f ... %.4f'%(linked.min(),linked.max()))
for step in (.05,.025):
    analyze(step)
