# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.special import gamma,gammainc
from pathlib import Path

eps=.95
rate=.5
def KL(p,q):
    if p<=0:return -np.log(1-q)
    assert p<1.00000000001
    if p>=1:return -np.log(q)
    return p*np.log(p/q)+(1-p)*np.log((1-p)/(1-q))
def quantities(a):
    m=np.arange(len(a))
    D=m[:,None]-m
    B=np.outer(a,a.conj())*.5*gamma(1+(m[:,None]+m)/2)*np.sinc(D/2)
    qdot=np.sum(abs(B*D))
    # Boundary current at x=0. The same current is produced by the
    # rotating unit vortices in this finite holomorphic family.
    coef=m[1:,None]*np.outer(a[1:],a.conj())
    L=np.sum(abs(coef*D[1:])*gamma((m[1:,None]+m)/2))/np.pi
    def q(t):return np.real(np.sum(B*np.exp(-1j*t*D)))
    def flux(t):
        c=a*np.exp(-1j*t*m)
        b=c*(1j**m)
        f=-np.convolve(m[1:]*c[1:]*(1j**m[:-1]),b.conj()).imag/np.pi
        roots=np.polynomial.polynomial.polyroots(f)
        ends=np.r_[-np.inf,np.sort(roots.real[abs(roots.imag)<1.e-7]),np.inf]
        p=(np.arange(len(f))+1)*.5
        primitive=.5*(gamma(p)*gammainc(p,ends[:,None]**2))
        primitive[ends<0,::2]*=-1
        inc=np.diff(primitive @ f)
        return np.maximum(inc,0).sum()
    roots=np.polynomial.polynomial.polyroots(a)
    z=.1+.63j
    assert abs(np.sum(1/(z-roots))-np.polyval(np.polyder(a[::-1]),z)/np.polyval(a[::-1],z))<1.e-8
    return q,flux,qdot,L
def bound(a,h):
    q,out,C,L=quantities(a)
    q0=q(0.)
    b=1-eps*q0
    goal=rate*KL((b+eps)*q0,q0)
    total=0.
    for i in range(round(2.4/h)):
        t=(i+.5)*h
        total+=h*(out(t)+L*h/4)
        low=q(t)-C*h/2
        high=q(t)+C*h/2
        p=b*low+eps*max(q0-total,0.)
        if high>=1 or p<=high or KL(p,high)<=goal:break
    return i*h
def first(a,loss,dt,shift=0.):
    q=quantities(a)[0]
    u=q(0.)
    b=1-eps*u
    goal=rate*KL((b+eps)*u,u)
    for i,x in enumerate(loss):
        t=(i+1)*dt
        v=q(t)
        p=b*v+eps*u*(1-x)
        r=eps*u*abs(shift)
        lo=max(0.,p-r)
        hi=min(1.,p+r)
        val=max(KL(lo,v),KL(hi,v)) if shift>=0 else KL(np.clip(v,lo,hi),v)
        if val<goal:
            return round(t,4)
    return np.inf
rows=np.loadtxt('walk.txt')
print('M q0 coarse-bound fine-bound early empirical late drift max-count-difference')
for j,line in enumerate(Path('inputs.txt').read_text().splitlines()):
    u=np.fromstring(line,sep=' ')
    m,N,K,dt=u[:4]
    a=u[4:].view(complex)
    data=rows[2*j:2*j+2]
    err=np.sqrt(np.log(2*8*K/.01)/(2*N))
    loss=data[1,1:]/N
    b=bound(a,.001)
    q0=quantities(a)[0](0)
    estimates=[first(a,loss,dt,shift) for shift in (-err,0.,err)]
    print(len(a),f'{q0:.4f}',f'{bound(a,.002):.3f}',f'{b:.3f}',*estimates,
          f'{max(data[:,0]):.2g}',int(max(abs(data[0,1:]-data[1,1:]))))
