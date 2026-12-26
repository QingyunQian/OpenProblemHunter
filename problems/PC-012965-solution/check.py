# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.optimize import minimize
from scipy.stats import beta as betadist

counts=np.loadtxt("counts.txt",dtype=int).ravel()
V=len(counts)
assert V==4096
rank=np.arange(1,V+1,dtype=float)
rng=np.random.default_rng(12965)

def fit(y):
    obs=y/y.sum()
    def fun(x,dist=False):
        a,l=x
        t=rank-1+np.exp(l)
        v=np.log(t)
        wt=np.exp(-a*v)
        p=wt/wt.sum()
        if dist:return p
        return a*(obs@v)+np.log(wt.sum()),np.array([(obs-p)@v,
            a*np.exp(l)*((obs-p)@(1/t))])
    res=minimize(fun,[1.,0.],jac=True,bounds=[(.1,3.),(-3.,6.)],
        method='L-BFGS-B',options=dict(ftol=1.e-13,gtol=1.e-10))
    assert res.success or np.max(abs(res.jac))<1.e-6
    a,l=res.x
    return a,np.exp(l)-1,fun(res.x,True)

def reorder(A,B):
    return B[np.lexsort((rng.random(V),-A))]

def residual(y,p):
    return np.log((y+.5)/(y.sum()*p+.5))

def stat(x,k):
    v=x[...,:k]
    t=v-v.mean(axis=-1,keepdims=True)
    c=(t[...,:-1]*t[...,1:]).sum(axis=-1)/(t*t).sum(axis=-1)
    return c,k*(k+2)*c*c/(k-1)

A=rng.binomial(counts,.5)
B=counts-A
na,nb=A.sum(),B.sum()
y=reorder(A,B)
a,b,p=fit(y)
d=residual(y,p)
print("totals, held-out rank-fit parameters",na,nb,round(a,8),round(b,8))
print("first 10 ranked held-out counts",y[:10])
print("first 10 residuals",np.round(d[:10],5))
# Simultaneous exact intervals for all underlying labeled probabilities.
xx=np.sort(B)[::-1]
tail=.01/(2*V)
lo=betadist.ppf(tail,xx,nb-xx+1)
hi=betadist.isf(tail,xx+1,nb-xx)
for i in range(30):
    for j in range(i+1,60):
        k=2*j-i
        if lo[j]>np.sqrt(hi[i]*hi[k]):
            print("99% midpoint violation",i+1,j+1,k+1,"counts",xx[[i,j,k]],
                "bounds",np.round([hi[i],lo[j],hi[k],np.sqrt(hi[i]*hi[k])],8))
            break
    else:continue
    break
else: print("none")
D=[]
for _ in range(999):
    z=reorder(rng.multinomial(na,p),rng.multinomial(nb,p))
    D.append(residual(z,fit(z)[2]))
D=np.array(D)
for k in (25,50,100):
    c,Q=stat(d,k)
    c0,Q0=stat(D,k)
    print("k,c,Q,null Q95,exceedances",k,round(c,6),round(Q,5),round(np.quantile(Q0,.95),4),sum(Q0>=Q))
for i,j in [(0,10),(10,25),(25,100),(100,500),(500,2000),(2000,4096)]:
    w=D[:,i:j]
    mse=np.mean(w*w,axis=1)
    print(i+1,j,"null bias, mean variance, null MSE and 95% point, observed MSE",
        np.round([w.mean(),w.var(axis=0,ddof=1).mean(),mse.mean(),np.quantile(mse,.95),
            np.mean(d[i:j]**2)],7))
print("null covariance of first five fitted residuals * 10000")
print(np.round(np.cov(D[:,:5].T)*1e4,4))
# Stability of empirical diagnostic across random token allocations.
q=[]
for _ in range(48):
    A2=rng.binomial(counts,.5)
    y2=reorder(A2,counts-A2)
    r2=residual(y2,fit(y2)[2])
    q.append([stat(r2,k)[1] for k in (25,50,100)])
print("empirical Q10,50,90% over resplits")
print(np.round(np.quantile(q,[.1,.5,.9],axis=0),4))
