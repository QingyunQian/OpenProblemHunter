"""Test one-clock scaling and check crystal order on finite squares.
SPDX-License-Identifier: Apache-2.0
"""
import numpy as np,sys,hashlib
from pathlib import Path
path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('curves.npz')
print('sha256',hashlib.sha256(path.read_bytes()).hexdigest())
D=np.load(path)
drives=np.array([.76,.79,.82,.85])
def series(group,e,n):
    data=np.stack([D[group+format(e,'.2f')[1:]+'-'+str(k)] for k in range(101,101+n)])
    assert np.isfinite(data).all() and data.shape==(n,1601,10)
    assert np.max(abs(data[:,:,0]-np.arange(1601)/4))<1e-6
    assert np.max(abs(data[:,0,2]-.0001))<1e-8
    return data
T=np.arange(1601)/4
def cross(y,q):
    k=np.flatnonzero(y>=q)
    if not len(k):return np.nan
    i=k[0]
    if not i:return 0.
    return T[i-1]+.25*(q-y[i-1])/(y[i]-y[i-1])
def sustained(y,cond,length=80):
    where=np.flatnonzero(np.convolve((y>=cond).astype(int),np.ones(length,int),'valid')>=length)
    return T[where[0]] if len(where) else np.nan
def curves(a):
    e=a[:,:,1].mean(0)
    return e/e[-200:].mean()
def clocks(y):
    return np.array([cross(y,.4),cross(y,.6),cross(y,.9),sustained(y,.4),sustained(y,.9)])
all_data=[]
np.set_printoptions(precision=4,suppress=True)
for e in drives:
    A=series('m',e,10)
    all_data.append(A)
    C=A[:,-200:].mean(1)
    good=(C[:,9]>=.6)&(C[:,8]>=.95)&(C[:,7]>=10)
    print('drive',e,'mean late enstrophy, top-three, core count, polarity fraction, bond order, ordered runs')
    print(C[:,[1,3,7,8,9]].mean(0),good.sum())
    print('late core stats by seed',np.round(C[:,[7,8,9]],3))
    print('ensemble t40,60,90,persistent40,persistent90',clocks(curves(A)))
    print('ordered subset same',clocks(curves(A[good])) if good.any() else 'none')
    # First 20 time units of continuously coherent, predominantly single-sign vortices.
    t6=np.array([sustained((a[:,9]>=.60)&(a[:,7]>=10)&(a[:,8]>=.95),1) for a in A])
    print('order times',t6)
    if e<.85:
        B=series('r',e,2)
        assert np.allclose(B[:,0,:7],A[:2,0,:7],rtol=5e-5,atol=1.e-6)
        print('matched seeds base and refined t40,t90, late enstrophy and orientational order')
        for h in [A[:2],B]:
            print(np.r_[clocks(curves(h))[[0,2]],h[:,-200:,1].mean(),h[:,-200:,9].mean()])
data=np.array(all_data[:3])
x=np.log(drives[:3])
def beta(q):
    return (x-x.mean())@np.log(q)/np.sum((x-x.mean())**2)
tau=np.arange(0,14.001,.05)
def compare(D):
    Y=np.array([curves(a) for a in D])
    t=np.array([clocks(y)[:3] for y in Y])
    S=np.stack([np.interp(tau*v[0],T,y) for v,y in zip(t,Y)])
    delta=S-S.mean(0)
    if t[:,0].max()*tau[-1]>T[-1]:
        return np.r_[t.ravel(),beta(t),np.nan,np.nan],S
    return np.r_[t.ravel(),beta(t),np.sqrt(np.mean(delta**2)),np.ptp(S,axis=0).max()],S
fit,S=compare(data)
print('t40,t60,t90 by drive, log-log slopes, shared-curve RMS, maximum spread',fit)
print('tau, normalized enstrophy by drive at t=tau*t40')
print(np.round(np.column_stack([tau,S.T])[::10],4))
print('t90/t40',fit[2:9:3]/fit[0:9:3])
def scatter(a):return np.sqrt(np.mean((a-a.mean(0))**2))
common=fit[:9:3].mean()
unscaled=np.stack([np.interp(tau*common,T,curves(z)) for z in data])
print('shared clock unscaled RMS',round(scatter(unscaled),5))
print('RMS early tau<=1, 1..8, 8..14',np.round([scatter(S[:,tau<=1]),scatter(S[:,(tau>=1)&(tau<=8)]),scatter(S[:,tau>=8])],5))
print('medians of individual first and sustained crossings and order times')
for A in data:
    m=[np.r_[clocks(a[:,1]/a[-200:,1].mean()), sustained((a[:,9]>=.60)&(a[:,7]>=10)&(a[:,8]>=.95),1)] for a in A]
    print(np.nanmedian(m,0))
print('t40 a^-7.6 prediction ratios relative to a=.76')
print((drives[:3]/.76)**(-7.6))
rng=np.random.default_rng(83111)
out=[]
for _ in range(1000):
    # Same random initial velocity for all three drives in one seed block.
    ix=rng.integers(10,size=10)
    results,_=compare(data[:,ix])
    out.append(results)
print('bootstrap replicates with last scaled sample outside horizon',np.sum(np.max(np.array(out)[:,:9:3],axis=1)*tau[-1]>400))
print('paired bootstrap 10%,90% quantiles in same order')
print(np.nanpercentile(out,[10,90],axis=0))
# Inertial comparison, van Kan et al. Fig. 3c. Vertical plot distances read
# from the lower-left panel. Use representative clustered marker readings per drive.
gamma=np.array([.8,.85,.9,.95,1.])
yy=np.array([533,599,669,706,755])
it=1e4*np.exp((701-yy)*np.log(4)/(701-520))
print('inertial digitization sigma*t40, log slope',np.round(it,1),round(np.polyfit(np.log(gamma),np.log(it),1)[0],3))
print('PASS')
