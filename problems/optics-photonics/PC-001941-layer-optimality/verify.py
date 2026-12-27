"""Reconstruct optimal stacks, compare direct propagation and probe weak loss."""
import math as m
import cmath
import numpy as np
PI=m.pi

def solve(N,L):
    K=N*N-1
    def t(x):
        return m.atan2(m.sin(x),N*m.cos(x))/N
    def data(p,h):
        lam=m.tan(h)
        a=.5*m.asin(min(1,2*lam/K))
        b=PI/2-a
        if 2*lam>=K:
            a=b=0.
        d=lambda x: 1+K*m.cos(x)**2
        G=.5*(p*m.log(d(h))+m.log(d(a)/d(b)))
        T=p*(PI/2-h+PI/(2*N)+t(h))+t(b)-t(a)
        return T,G,a,b
    peaks=[]
    for p in range(m.floor(N*L/PI)+1):
        lo,hi=0.,PI/2
        for _ in range(65):
            mid=(lo+hi)/2
            if data(p,mid)[0]>L:
                lo=mid
            else:
                hi=mid
        time,gain,a,b=data(p,hi)
        peaks.append((gain,p,hi,a,b,max(0,L-time)))
    gain,p,h,a,b,pad=max(peaks)
    seq=[(N,t(PI/2)-t(a)),(1,PI/2-h),(N,t(h)+t(a))]*p
    seq.extend([(N,t(b)-t(a)),(1,pad)])
    assert abs(sum(x for n,x in seq)-L)<1.e-8
    return gain,p,seq

def transfer(seq,gamma=0):
    A=np.eye(2,dtype=complex)
    for n,x in seq:
        y=cmath.sqrt(n*n+1j*gamma)
        c,s=cmath.cos(y*x),cmath.sin(y*x)
        A=np.array([[c,s/y],[-y*s,c]])@A
    return A

rng=np.random.default_rng(1941)
U=np.array([[1,1],[1j,-1j]])/m.sqrt(2)
for N,L in [(2,.15),(4,3.2),(8,14.7),(12,64.)]:
    peak,p,seq=solve(N,L)
    A=transfer(seq)
    lognorm=m.log(np.linalg.norm(A,ord=2))
    assert abs(lognorm-peak)<1.e-9
    attenuation=peak+m.log1p(m.exp(-2*peak))-m.log(2)
    assert abs(attenuation-m.log(abs((U.conj().T@A@U)[1,1])))<1.e-9
    gamma=1.e-8/L
    delta=m.expm1(N*N*m.exp(PI/2)*gamma*L)
    weakened=m.log(abs((U.conj().T@transfer(seq,gamma)@U)[1,1]))
    assert m.log1p(-2*delta)<=weakened-attenuation<=m.log1p(2*delta)
    for j in range(200):
        alt=list(zip(rng.uniform(1,N,20),rng.dirichlet(np.ones(20))*L))
        assert m.log(np.linalg.norm(transfer(alt),ord=2))<peak+1.e-10
    print("N=%d L=%g p=%d log-norm %.12g attenuation %.12g"%(N,L,p,peak,attenuation))
