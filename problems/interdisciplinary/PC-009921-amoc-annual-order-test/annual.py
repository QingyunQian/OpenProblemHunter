"""Annual direct-state test. Python 3 with NumPy and h5py, no random draws."""
from pathlib import Path
from hashlib import sha256
import numpy as np
import h5py
import math

def isotonic_ll(x,y):
    # Maximum nondecreasing Bernoulli likelihood. Merge predictor ties first.
    vals=[]
    for t,b in sorted(zip(x,y)):
        if vals and vals[-1][0]==t:
            vals[-1][1]+=int(b)
            vals[-1][2]+=1
        else:
            vals.append([t,int(b),1])
    stack=[]
    for _,k,n in vals:
        stack.append([k,n])
        while len(stack)>1 and stack[-2][0]*stack[-1][1] > stack[-1][0]*stack[-2][1]:
            a,b=stack.pop()
            stack[-1][0]+=a
            stack[-1][1]+=b
    answer=sum(k*math.log(k/n) for a,n in stack for k in (a,n-a) if k)
    # Independent first-block formula: take longest prefix minimizing average,
    # remove it and repeat. Uses integer cross-multiplication.
    i=0
    score=[]
    while i<len(vals):
        best=0
        st=tot=0
        for j in range(i,len(vals)):
            st+=vals[j][1]
            tot+=vals[j][2]
            if not best or st*den<=num*tot:
                best,num,den=j+1,st,tot
        i=best
        score.append(sum(k*math.log(k/den) for k in (num,den-num) if k))
    if abs(math.fsum(score)-answer)>1e-8:
        raise ValueError('monotone likelihood check')
    return answer

def forecast(z,start,d):
    # Next value Gaussian predictive density with running ridge AR fit.
    X=np.array([[1.0]+[z[i-j] for j in range(1,d+1)] for i in range(d,len(z))])
    A=np.eye(d+1)*3
    A[0,0]=.01
    v=np.zeros(d+1)
    yy=0.
    out=[]
    for i in range(d,len(z)):
        x=X[i-d]
        if i>=start:
            b=np.linalg.solve(A,v)
            sigma=math.sqrt(max(.01,(2.+yy-v@b)/(2+i-d)))
            out.append([x@b,sigma])
        v+=x*z[i]
        yy+=z[i]**2
        A+=np.outer(x,x)
    return np.array(out).T

def logmean(arr):
    return np.logaddexp.reduce(arr)-np.log(len(arr))

def test(path):
    qe=path=='QE'
    f=Path(path+'.nc')
    with h5py.File(f) as ds:
        z=np.array(ds['Transport'])
        years=np.array(ds['time'])
    if not np.all(np.diff(years)==1.) or not np.all(np.isfinite(z)):
        raise ValueError('invalid data')
    cut=slice(0,1700) if qe else slice(2,502 if int(path)<1600 else 102)
    z,years=z[cut],years[cut]
    h=len(z)//3
    # Common affine coordinates for all densities. Units from past data only.
    z=(z-z[:h].mean())/z[:h].std()
    x,y=z[h-1:-1],z[h:]
    design=np.array([x**j for j in range(4)]+([np.arange(len(y))/len(y)] if qe else [])).T
    b,_,rank,_=np.linalg.lstsq(design,y,rcond=None)
    if rank != design.shape[1]:
        raise ValueError('rank')
    residual=y-design@b
    ll0=-len(y)/2*(1+math.log(2*math.pi*np.mean(residual**2)))
    lagcorr=np.corrcoef(residual[:-1],residual[1:])[0,1]
    lls=[]
    other=[]
    for d in [1,2,5,10,20]:
        pred,s=forecast(z,h,d)
        lls.append(float(np.sum(-np.log(s)-.5*math.log(2*math.pi)-.5*((y-pred)/s)**2)))
        if not qe:
            logs=[]
            for t in np.quantile(z[:h],[.25,.5,.75]):
                target=y>t
                p=np.array([.5*math.erfc((t-m)/(sd*math.sqrt(2))) for m,sd in zip(pred,s)])
                p=np.clip(p,1e-8,1-1e-8)
                logs.append(float(np.log(np.where(target,p,1-p)).sum())-isotonic_ll(x,target))
            if path=='1550': print('order components',d,*['%.7f'%a for a in logs])
            other+=logs
    print(path,sha256(f.read_bytes()).hexdigest())
    print('score window',int(years[h]),int(years[-1]),'n',len(y),
          'r1 %.6f'%lagcorr,'logE %.6f'%logmean([a-ll0 for a in lls]),
          'order logE',('%.6f'%logmean(other)) if other else '-')
    print('AR log ratios:',' '.join('%.5f'%(a-ll0) for a in lls))

print("numpy",np.__version__,"h5py",h5py.__version__)
for p in ['0600','1500','1550','1600','1650','1700','QE']:
    test(p)
