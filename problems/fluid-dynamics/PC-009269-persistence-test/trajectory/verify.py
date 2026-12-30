import numpy as np
import os
def slope(x,y):
    return np.polyfit(np.log(x),np.log(y),1)[0]
def block(h):
    p,v=h.transpose(1,0,2,3).astype(float)
    a=np.arange(0,len(v)-301,12)
    u=v[a]
    e=(u*u).sum(1)
    lags=np.array([3,4,6,8,12,16,24,32,48,64,96,128,192,256,300])
    obs=[]
    for j in lags:
        d=abs(v[a+j]-u)
        obs.append([np.mean(np.sum((p[a+j]-p[a])**2,axis=1)),*(np.mean(d**r)*2 for r in [2,4,6])])
    ms,s2,s4,s6=np.array(obs).T
    c=np.ones_like(e,dtype=bool)
    stay=[np.mean(e)]
    real=[np.mean(e)]
    for j in range(1,301):
        cross=(v[a+j]*u).sum(1)
        c&=cross>0
        stay.append(np.mean(c*e))
        real.append(np.mean(cross))
    def green(corr):
        return np.array([(.004**2)*(k*corr[0]+2*np.dot(np.arange(k-1,0,-1),corr[1:k])) for k in lags])
    b=slice(8,14)
    return np.array([np.mean(e),slope(lags[b],ms[b]),slope(lags[b],green(real)[b]),slope(lags[b],green(stay)[b]),green(stay)[13]/ms[13],*[slope(s2[j],y[j]) for j in [slice(1,7),slice(3,9)] for y in [s4,s6]],slope(lags[1:7],s2[1:7])])
print('case, speed^2, mu, GK, persistence model mu and MSD factor, ESS4,6 early,late,xi2')
for i in range(6):
    import time
    for _ in range(320):
        if os.path.isfile('real%d.end'%(i if i>3 else i%2)):break
        time.sleep(3)
    assert os.path.exists('check%d.npy'%i)
    h=np.load('check%d.npy'%i)[1500:]
    x=np.stack([block(z) for z in np.split(h,4)])
    print(i,'mean',*x.mean(0).round(4),'range',*np.ptp(x,axis=0).round(4),flush=True)
