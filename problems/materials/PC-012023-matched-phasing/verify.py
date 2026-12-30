"""Continuous-site library, kinematic scattering, paired trials. Python + NumPy."""
from itertools import product, combinations
import numpy as np
rng=np.random.default_rng(1202307)
# Fractional coordinates. Four true sites and three nearby alternatives per site.
p=np.array([[.097,.123,.167],[.184,.302,.415],[.371,.139,.338],[.319,.369,.144]])
sites=np.vstack([p,p+np.eye(3)[0]*.033,p+np.eye(3)[1]*.033,p+np.eye(3)[2]*.033])
# Break all exact translation copies of the four-site structure.
sites[4:]+=rng.uniform(-.008,.008,(12,3))
candidates=np.array(list(combinations(range(len(sites)),4)))
assert np.array_equal(candidates[0],np.arange(4))
print("sites",len(sites),"hypotheses",len(candidates))
print(sites)
n=480
snrs=np.array([.5,1.,2.,4.])
print("axis R kept total max_d2 retained_fraction SNR cone spread change_pp paired_SE_pp")
for R in [3,5,8]:
    h=np.array([a for a in product(range(-R,R+1),repeat=3)
                if a>(0,0,0) and sum(x*x for x in a)<=R**2])
    d=(h*h).sum(1)
    assert len(np.unique(np.vstack([h,-h])%1000,axis=0))==2*len(h)
    phase=np.exp(2j*np.pi*sites@h.T)
    y=abs(phase[:4].sum(0))**2
    assert len(np.unique(np.round(y,9)))==len(y)
    library=abs(phase[candidates].sum(1))**2
    assert np.allclose(library[0],y)
    diff=library[1:]-y
    assert (np.linalg.norm(diff,axis=1)>1e-6).all()
    sq=diff*diff
    for axis in ([0,0,1],[1,0,0],[1,1,0],[1,1,1]):
        angle=(h@axis)**2/d/np.dot(axis,axis)
        for frac in (.2,.5,.8):
            m=int(np.floor(frac*len(y)+.5))
            keep=np.lexsort((np.arange(len(d)),np.round(angle,12)))[:m]
            outer=d[keep].max()
            mask=np.zeros((2,n,len(h)),bool)
            mask[0][:,keep]=True
            for k in np.unique(d):
                ii=np.flatnonzero(d==k)
                count=(d[keep]==k).sum()
                mask[1][:,ii]=rng.random((n,len(ii))).argsort(1).argsort(1)<count
                assert np.all(mask[:,:,ii].sum(-1)==count)
            e=rng.normal(size=(n,len(h)))
            scale=np.sqrt((mask*y**2).sum(2)/m)
            errs=mask*e*scale[:,:,None]
            D=sq@mask.reshape(2*n,-1).astype(float).T
            Z=2*diff@errs.reshape(2*n,-1).T
            assert D.min()>1e-7
            critical=np.max(Z/D,axis=0).reshape(2,n)
            # Independent direct least squares on the first pair.
            for a in range(2):
                sel=mask[a,0]
                obs=y+errs[a,0]/2
                loss=np.sum((library[:,sel]-obs[sel])**2,axis=1)
                assert (np.argmin(loss)==0)==(critical[a,0]<2)
            for snr in snrs:
                u,v=(critical<snr).astype(int)
                print(''.join(map(str,axis)),R,m,len(h),outer,round(m/len(h),5),snr,
                      u.sum(),v.sum(),round(100*(u-v).mean(),3),
                      round(100*(u-v).std(ddof=1)/np.sqrt(n),3))
