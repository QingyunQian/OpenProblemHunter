# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.special import jv,hankel1,factorial
from scipy.linalg import svd,svdvals
from scipy.optimize import root
np.random.seed(3458)
centers=[]
while len(centers)<7:
    z=np.random.uniform(-6.,6.,size=2)
    if all(np.linalg.norm(c-z)>3.5 for c in centers):centers.append(z)
centers=np.array(centers)
def model(b):
    n=len(centers)
    m=np.arange(-b,b+1)
    a=abs(m)
    q=np.arange(-2*b,2*b+1)
    ij=m[None,:]-m[:,None]+2*b
    D=centers[:,None,:]-centers
    dist=np.linalg.norm(D,axis=2)
    dist[dist==0]=1.
    phase=np.exp(1j*np.arctan2(D[:,:,1],D[:,:,0])[:,:,None]*q)
    phase[np.arange(n),np.arange(n),:]=0.
    scale=(1.1**a/factorial(a))
    Id=np.eye(n*len(m))
    def matrix(k,h):
        r=1.05+h
        y=r*k
        H=hankel1(a,k)
        J=jv(a,k)
        U=jv(a,y)
        # Equal logarithmic derivatives after matching the field.
        num=jv(a+1,k)*U-r*jv(a+1,y)*J
        den=-(hankel1(a+1,k)*U-r*jv(a+1,y)*H)
        T=num/den
        G=hankel1(q,dist[:,:,None]*k)*phase
        G=G[:,:,ij].transpose(0,2,1,3)
        return Id-(G*(T/scale)[None,:,None,None]*scale).reshape(Id.shape)
    return matrix
def solve(fun,start):
    def f(t):
        z=fun(*t)
        power,log=np.linalg.slogdet(z)
        res=power*np.exp(np.clip(log,-100,6))
        return [res.real,res.imag]
    r=root(f,start,tol=2.e-11)
    return r.x,np.linalg.norm(r.fun)
def track(b,steps,kind,detail=False):
    M=model(b)
    (kt,gt),err=solve(lambda k,g:M(k,-1j*g),(1.66,.29))
    assert err<1.e-9
    beta=.01
    center=1.66000949
    if kind=="lorentz":
        def chi(k):
            return 2*center*beta/(k*k-center*center+2j*beta*k)
        (kt,gt),err=solve(lambda k,g:M(k,g*chi(k)),(center,.29))
        assert err<1.e-7
    def both(z,f):
        if kind=="flat":
            return z,-1j*gt*f
        return np.sqrt(center**2-beta**2+2*beta*center*f*gt/z)-1j*beta,z
    def func(z,f):return M(*both(z,f))
    z=kt+0j if kind=="flat" else gt*chi(kt)
    gstep=1./steps
    overlap=1.
    minsep=np.inf
    dmin=np.inf
    dmax=0.
    minslope=np.inf
    maxres=0.
    jump=0.
    def wind(z,f):
        phase=[]
        for q in range(24):
            B=func(z+.008*np.exp(2j*np.pi*q/24),f)
            phase.append(np.linalg.slogdet(B)[0])
        alpha=np.angle(np.roll(phase,-1)*np.conj(phase))
        assert abs(alpha.sum()/(2*np.pi)-1)<1.e-6
        return max(abs(alpha))
    for i in range(steps+1):
        f=1-i*gstep
        if i:
            r,err=solve(lambda x,y:func(x+1j*y,f),[pred.real,pred.imag])
            z=complex(*r)
            assert err<1.e-7
            dmax=max(dmax,abs(pred-z))
        m=func(z,f)
        U,S,V=svd(m,full_matrices=False)
        v=V[-1].conj();w=U[:,-1].conj()
        if i:overlap=min(overlap,abs(last @ v))
        last=v.conj()
        h=1.e-6
        dz=(func(z+h,f)-func(z-h,f))/(2*h)
        df=(func(z,f+h)-func(z,f-h))/(2*h)
        den=w @ dz @ v
        slope=-(w @ df @ v)/den
        k,bias=both(z,f)
        deriv=(both(z+slope*h,f+h)[0]-both(z-slope*h,f-h)[0])/(2*h)
        pred=z-gstep*slope
        minsep=min(minsep,S[-2])
        dmin=min(dmin,abs(den))
        minslope=min(minslope,deriv.imag)
        maxres=max(maxres,S[-1])
        if detail and i%(steps//8)==0:
            print(f'{f:.3f} {k.real:.10f} {k.imag:.10f} {bias.real:.10f} {bias.imag:.10f} {wind(z,f):.4f}')
        if kind=="lorentz" and f>0:assert abs(bias-gt*f*chi(k))<1.e-9
        if i:assert k.imag<0
    print(kind,b,steps,*(f'{d:.10g}' for d in [kt,gt,k.real,k.imag,minsep,dmin,overlap,dmax,minslope,maxres]))
    assert overlap>.97 and minsep>1.e-5 and dmin>1.e-4 and maxres<1.e-8
    if kind=="lorentz":print("minimum singular value passive at line pole",f'{svdvals(M(k,0.))[-1]:.9f}')

print('unit radius centers')
for x,y in centers:print(f'{x:.11f} {y:.11f}')
for b,N in [(4,40),(6,40),(8,40),(8,80),(10,80)]:
    for law in ('flat','lorentz'):
        track(b,N,law,b==8 and N==80)
M=model(8)
xy=(1.66,0.)
for f in np.linspace(.95,0.,20):
    xy,tol=solve(lambda x,y:M(x+1j*y,-1j*f*.2900593004),xy)
    assert tol<1.e-8
print('unpredicted coarse track',*(f'{t:.10g}' for t in xy))
print('second passive candidate residual',f'{svdvals(M(complex(*xy),0.))[-1]:.3g}')

# Track the two candidates separately in reverse, testing the near approach.
x=[np.array([1.53749198,-.38684804]),np.array([1.60170154,-.35361474])]
def F(u,v):return M(u+1j*v,-1j*f*.2900593004)
for f in np.arange(0.,.301,.01):
    y=[]
    for r in x:
        z,t=solve(F,r);y.append(z)
        assert t<1.e-7
    x=y
    print(f'{f:.2f}',*(f'{z:.6f}' for z in np.r_[*y,np.linalg.norm(y[1]-y[0])]))
