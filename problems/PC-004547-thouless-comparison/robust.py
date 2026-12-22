"""Allow a conditional standardized mean error r and second moment at most 1+r."""
import numpy as np
a=np.load('within.npz')['rows']
theta=np.array([.05,.1,.2,.4])
for k in range(4):
    fs=[]
    for s in range(935000,935300):
        b=a[(a[:,0]==s)&(a[:,1]==k)]
        if len(b)==0:
            fs.append(np.ones_like(theta))
            continue
        t=b[:,4]/np.sqrt(b[:,6])
        fs.append(np.mean((1+theta*t[:,None])**2,axis=0))
    def upper(r):
        denom=1+2*r*theta+(1+r)*theta**2
        e=np.prod(np.array(fs)/denom,axis=0).mean()
        return min(1.,4/e)
    print(k,*(("%.7g"%upper(r)) for r in [0,.001,.005,.01,.02,.05,.1]))
