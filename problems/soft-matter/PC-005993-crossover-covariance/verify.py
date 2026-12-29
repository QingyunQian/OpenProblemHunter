"""Kob-Andersen virial and energy slopes, LJ branch of Table I.
SPDX-License-Identifier: Apache-2.0
"""
from pathlib import Path
import numpy as np
import sys,hashlib
file=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('samples.txt.gz')
print('sha256',hashlib.sha256(file.read_bytes()).hexdigest())
X=np.loadtxt(file)
assert X.shape==(36000,15) and np.isfinite(X).all()
assert np.max(abs(X[:,5]-X[:,7]-X[:,8]-X[:,9]))<1.e-7
assert np.max(abs(X[:,6]-4*X[:,7]-2*X[:,8]))<1.e-7
rho=np.array([1.2,1.4,1.6])
T=np.array([.68,1.43,2.68])
K=np.array([3.1,2.8,2.75])
x=np.log(rho)
def local(y):
    return np.polyval(np.polyder(np.polyfit(x,np.log(y),2)),x)
gamma=local(T)
np.set_printoptions(precision=4,suppress=True)
print('secants',np.diff(np.log(T))/np.diff(x))
print('local quadratic T, K slopes',gamma,local(K))
print('published power law values',.287*rho**4.757)
def measure(Y,t,g):
    u,w=Y[:,5:7].T
    u=u-u.mean()
    w=w-w.mean()
    slope=(u@w)/(u@u)
    assert abs(slope-np.linalg.lstsq(np.stack([u,np.ones_like(u)],1),w,rcond=None)[0][0])<1e-9
    pearson=np.corrcoef(u,w)[0,1]
    perp=w-slope*u
    excess=np.mean(u*u)/(320*t*t)
    # Pair probe is fixed in reduced coordinates locally at the base density.
    b=Y[:,13]
    response=-np.mean((b-b.mean())*perp)/(b.mean()*t)
    return np.array([slope,pearson,excess,(g-slope)*excess,
                     (4.757-slope)*excess,perp.std()/(np.sqrt(320)*t),response])
extra=Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('extra.txt.gz')
print('long sample sha256',hashlib.sha256(extra.read_bytes()).hexdigest())
Z=np.loadtxt(extra)
assert Z.shape==(12000,15) and (Z[:,2]==6054).all()
assert np.max(abs(Z[:,5]-Z[:,7]-Z[:,8]-Z[:,9]))<1.e-7
assert np.max(abs(Z[:,6]-4*Z[:,7]-2*Z[:,8]))<1.e-7
S=[]
for r,t,g in zip(rho,T,gamma):
    rows=X[X[:,0]==r]
    assert len(rows)==12000 and (rows[:,1]==t).all()
    groups=[]
    print('rho T',r,t)
    for seed in [6051,6052,6053]:
        z=rows[rows[:,2]==seed]
        assert np.array_equal(z[:,4],np.arange(10,40001,10))
        assert (z[:,3]==1+(seed==6053)).all()
        assert abs(z[:,10].mean()-1)<.03 and z[-1,11]>.3
        print('seed',seed,'gamma, R, kinetic ratio, final MSD, second-half minus first-half U/N',
              np.round(np.r_[measure(z,t,g)[:2],z[:,10].mean(),z[-1,11],
                             (z[2000:,5].mean()-z[:2000,5].mean())/320],5))
        groups.extend(np.split(z,4))
    arr=measure(rows,t,g)
    print('gamma R CvEx/N dSlocal/N dSfit/N residual ABresponse',arr)
    print('last halves equivalent',measure(np.vstack(groups[2:4]+groups[6:8]+groups[10:12]),t,g))
    jack=np.stack([measure(np.vstack(groups[:i]+groups[i+1:]),t,g) for i in range(len(groups))])
    print('delete-block jackknife spreads',np.std(jack,axis=0)*np.sqrt(len(jack)-1))
    long=Z[Z[:,0]==r]
    assert len(long)==4000 and (long[:,1]==t).all() and long[-1,11]>.3
    print('long control, kinetic ratio and final MSD',long[:,10].mean().round(5),long[-1,11].round(5))
    print('long control metrics',measure(long,t,g))
    print('long control last half',measure(long[2000:],t,g))
    S.append(arr)
S=np.array(S)
print('local gamma_a minus measured gamma_eq',gamma-S[:,0])
print('fit minus gamma_eq',4.757-S[:,0])
print('log T deviations from local isomorph steps, trapezoids',np.diff(np.log(T))-.5*np.diff(x)*(S[:-1,0]+S[1:,0]))
print('PASS')
