import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np, glob, re
rng=np.random.default_rng(582)
def cross(t,a):
    mask=a>=.9
    i=mask.argmax(-1)
    j=np.maximum(i-1,0)
    b=np.arange(len(i))
    return np.where(mask.any(-1), t[j]+(t[i]-t[j])*(.9-a[b,j])/(a[b,i]-a[b,j]+1e-26),np.inf)
def timings(z):
    t=z['t'];y=z['y']
    r=len(y)
    mean=y.mean(0)[None,:]
    w=rng.multinomial(r,np.full(r,1/r),size=1000)/r
    b=cross(t,w@y)
    return cross(t,mean)[0],*np.quantile(b,[.025,.975],method='nearest'),np.mean(np.isinf(b))
A={}
for f in sorted(glob.glob('series/N*')):
    n,g,ref=re.search(r'N(\d+)-G([\d.]+)-h(\d+)',f).groups()
    z=np.load(f)
    assert np.max(z['err'])<3e-5 and np.all(np.isfinite(z['y']))
    a=timings(z)
    A[int(n),float(g),int(ref)]=a
print('g N time bootstrap95 censored')
for (n,g,r),a in sorted(A.items(),key=lambda x:x[0][1]):
    print('%5g %4d h%d %6.1f [%6.1f %6.1f] %.3f'%(g,n,r,*a))
gs=sorted(set(g for n,g,r in A))
for n in sorted(set(n for n,g,r in A)):
    for lo,hi in [(.15,1),(1,8),(8,64)]:
        x=np.array([g for g in gs if lo<=g<=hi and (n,g,1) in A])
        if len(x)<2:continue
        y=np.array([A[n,g,1][0] for g in x])
        slope,intercept=np.polyfit(np.log(x),np.log(y),1)
        print(n,lo,hi,'slope, coeff, max rel error',round(slope,3),round(np.exp(intercept),2),round(max(abs(np.exp(intercept)*x**slope/y-1)),4))
print('signed net transfer by H multiplicity, then phase harmonic. Parentheses are standard errors')
for f in sorted(glob.glob('series/flux*')):
    z=np.load(f)
    b=z[:,:,1:10].reshape(len(z),3,3,3)
    assert np.max(abs(b.sum((2,3))-z[:,:,10]))<.0007
    print(f,'closure %.2g'%z[:,:,-1].max())
    for i in [0,2]:
        parts=np.c_[b[:,i].sum(2),b[:,i].sum(1),z[:,i,10]]
        print(i,' '.join('%.3f(%.3f)'%(m,s)for m,s in zip(parts.mean(0),parts.std(0,ddof=1)/len(z)**.5)))

for g in [.25,1.,4.,16.,64.]:
    a,b=[np.load('series/N440-G%g-h%d.npz'%(g,r)) for r in (1,3)]
    y=np.load('series/paired%g.npy'%g)
    z=b['y']
    print('paired dense check g',g,'max indicator change %.6f rms %.6f crossing %.2f %.2f'%(
        abs(y-z).max(),np.sqrt(((y-z)**2).mean()),cross(a['t'],y.mean(0)[None])[0],cross(b['t'],z.mean(0)[None])[0]))
assert len(A)==47
print('max energy error',max(np.max(np.load(f)['err']) for f in glob.glob('series/N*')))
