import numpy as np
from pooled import simulate
def one(seed):
    a,h,d=simulate(seed=seed,T=40.)
    out=[]
    for k in range(4,10):
        sel=abs(np.sqrt(h)-k)<.5
        x=a[:,0,sel]
        y=x.copy()
        for q in np.unique(h[sel]):
            j=h[sel]==q
            y[:,j]-=x[:,j].mean()
        def rate(w):
            ls=np.arange(int(np.ceil(8/(k*d))))
            ls=ls[(ls*d*k>=6)&(ls*d*k<8)]
            rho=np.array([np.mean(w[:-i]*w[i:]) for i in ls])/np.mean(w*w)
            return -np.polyfit(ls*d,np.log(rho),1)[0] if rho.min()>=.025 else np.nan
        p=rate(y);m=rate(x-x.mean(0))
        out.append([p,m,m-p])
    print("seed",seed,np.array(out),flush=True)
    return out
results=np.array([one(s) for s in [12233,777,31,808,121,983,704,77]])
def summary(z):
    z=z[np.isfinite(z)]
    if len(z)<2:return len(z),None
    return len(z),np.round([np.mean(z),np.std(z,ddof=1),np.std(z,ddof=1)/np.sqrt(len(z)),min(z),max(z)],5)
for j in range(6):
    for i,k in enumerate(["pooled","separate","paired difference"]):
        print("summary",j+4,k,summary(results[:,j,i]))
print("paired pooled 9 vs 4",summary(results[:,-1,0]-results[:,0,0]))
