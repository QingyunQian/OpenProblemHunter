"""Synthetic paired quadratures. Classical units. Bonferroni over both blocks and projections."""
import numpy as np
from scipy.stats import chi2
rng=np.random.default_rng(15852)
gain,etaX,etaY=1.44,.72,.56
alpha,beta=np.sqrt(gain),np.sqrt(gain-1)
pred=2*np.sqrt(etaX*etaY)*alpha*beta
def rows(x,y):
    # rows are the 4 components of X,Y. For each cross-product use two real variances.
    a,b=x.real,x.imag
    c,d=y.real,y.imag
    return np.array([a+c,a-c,b+d,b-d,a+d,a-d,b+c,b-c])
A=np.array([[1,-1,-1,1,0,0,0,0],[0,0,0,0,1,-1,1,-1]])/4
def sample(n,v,control):
    def z():return (rng.normal(size=n)+1j*rng.normal(size=n))/np.sqrt(2)
    signal=np.sqrt(v)*z()
    other=z()
    shared=z()
    x=7+3j+np.sqrt(etaX)*(alpha*signal+beta*other.conj())+.3*z()+.50*shared
    y=-4+2j+np.sqrt(etaY)*(alpha*other+beta*(signal if control else signal.conj()))+.4*z()+.35*shared.conj()
    return rows(x,y).var(axis=1,ddof=1)
def bounds(n,control=False):
    high=sample(n,2.5,control)
    low=sample(n,.5,control)
    inv=(n-1)/chi2.ppf([1-.05/32,.05/32],n-1)
    lo,hi=high*inv[0]-low*inv[1],high*inv[1]-low*inv[0]
    center=A@(high-low)
    mid=A@((lo+hi)/2)
    err=abs(A)@((hi-lo)/2)
    return np.array([center,mid-err,mid+err]).T
print('complex prediction',pred,'pessimistic Re from -3% on each net amplitude and -2% on variance step; +/-0.08 rad',pred*.97**2*.98*np.cos(.08))
for n in (500,2000,8000,32000):
    print('per state',n)
    for tag in (False,True):
        r=bounds(n,tag)
        print('ordinary control' if tag else 'paired',r)
        if n==32000:
            expect=np.array([0 if tag else pred,0.])
            assert np.all((r[:,1]<expect)&(expect<r[:,2]))
            if not tag:assert r[0,1]>.05
            else:assert r[0,2]<pred*.75
print('fixed-seed design check using 100 replicates at each size')
for n in (1000,4000,16000):
    x=np.array([bounds(n) for _ in range(100)])
    print(n,'lower above .05',np.sum(x[:,0,1]>.05),'within .35 on both coordinates',np.sum((x[:,0,1]>pred-.35)&(x[:,0,2]<pred+.35)&(x[:,1,1]>-.35)&(x[:,1,2]<.35)))
# Separate run for joint inference including a dark/common noise calibration.
n=32000
high=sample(n,2.5,False)
low=sample(n,.5,False)
def z():return (rng.normal(size=n)+1j*rng.normal(size=n))/np.sqrt(2)
shared=z()
dark=rows(.3*z()+.5*shared,.4*z()+.35*shared.conj()).var(axis=1,ddof=1)
lo,hi=(n-1)/chi2.ppf([1-.05/48,.05/48],n-1)
for name,p,m,r in [('noise step',high,low,1),('low vs dark',low,dark,.75)]:
    left=p*lo-m*hi
    right=p*hi-m*lo
    mid=A@((left+right)*.5)
    err=abs(A)@((right-left)*.5)
    expected=np.array([r*pred,0])
    print('joint',name,'expected',expected,'measured',A@(p-m),'lower',mid-err,'upper',mid+err)
    assert np.all(abs(mid-expected)<err)
    cal=r*pred*max(1-.97**2*.98*np.cos(.08),1.03**2*1.02-1,1.03**2*1.02*np.sin(.08))
    total=abs(mid-expected)+err+cal+.05
    print('coordinate error envelope',total)
    assert mid[0]-err[0]>.05 and max(total)<.28
