# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import expm
from numpy import diag, sqrt, eye, pi
from numpy.linalg import solve, norm, eigh

D, A = (pi/2)**2+.4, .01
R = np.array([[0,1,-1],[1,0,1],[-1,1,0]])/2.
I = eye(3)
def inner(E,b,c,H=1.,Z=1.,G=1.,test=False):
    # Y at the outer edge of the well, in the asymptotic eigenbasis
    T = I*(D+E) - diag([-H*A,0,Z*b])-G*c*R
    v,U = eigh(T)
    w = sqrt(v)
    Y = (U*(w/np.tan(w))) @ U.T
    if test:
        # Independent first-order full transfer, in uncoupled spin frame
        B = np.array([[1,1,0],[-1,1,0],[0,0,sqrt(2)]])/sqrt(2)
        O = 0*I
        J = expm(np.block([[O,I],[-B@T@B.T,O]]))
        V = B.T @ solve(J[:3,3:].T,J[3:,3:].T).T @ B
        assert norm(V-Y)<2e-13
    return Y

def outer(E,b,Y):
    k = sqrt([E+A,E])
    d = Y[2,2]+sqrt(b-E)
    L = Y[:2,:2]-np.outer(Y[:2,2],Y[2,:2])/d
    g = d-Y[2,:2] @ solve(Y[:2,:2]-1j*diag(k),Y[:2,2])
    return L,g

def scat(E,L):
    k = sqrt([E+A,E])
    P = diag(np.exp(-1j*k))
    K = diag(1/sqrt(k)) @ L @ diag(1/sqrt(k))
    S = P @ solve(K-1j*eye(2),K+1j*eye(2)) @ P
    assert norm(S.conj().T @ S-eye(2))<1e-10
    return S

def peak(E,c,*a):
    def f(b,u):
        g=outer(E,b,inner(E,b,c,*a))[1]
        return g.real+u*g.imag
    return np.array([brentq(f,E+.0001,.2,args=(u,),xtol=1e-15) for u in (-1,0,1)])

# Reference spins and rotation settings in short range
variants = dict(full=(1,1,1),noh=(0,1,1),noz=(1,0,1),
                ft=(0,0,1),loss=(1,1,.9),mild=(.999,.999,.999),
                all=(0,0,0))

def rates(E,b,c,*a):
    Y=inner(E,b,c,*a,test=True)
    L,g=outer(E,b,Y)
    S=scat(E,L)
    # Reference calculation uses a common unit-Wronskian pair.
    # Direct closed elimination and full matching agree.
    k=sqrt([E+A,E])
    M=Y+diag([-1j*k[0],-1j*k[1],sqrt(b-E)])
    P=diag(np.exp(-1j*k))
    S2=P@(eye(2)+2j*diag(sqrt(k))@solve(M,I[:,:2])[:2,:]@diag(sqrt(k)))@P
    assert norm(S-S2)<1e-10
    return abs(eye(2)[:,1]-S[:,1])**2/k[1]

print("E c model center FWHM shift/FWHM rel_width rel_in(b=.06) rel_el(b=.06) rel_in(at true center) rel_el(at true center)")
for E in (.001,.002,.004):
  for c in (.01,.02,.04,.08):
    l,x,r=peak(E,c)
    w=r-l
    check=[x, .06]
    grid=np.r_[np.linspace(.023,.08,51), np.linspace(x-2*w,x+2*w,41)]
    truth=np.array([rates(E,b,c) for b in check])
    for name,a in variants.items():
        if name=='all':
            assert np.max(rates(E,.06,c,*a)[0])<1e-25
            continue
        ll,xx,rr=peak(E,c,*a)
        ww=rr-ll
        for y,u in zip((ll,xx,rr),(-1,0,1)):
            V=inner(E,y,c,*a,test=True)
            L,g=outer(E,y,V)
            assert abs(g.real/g.imag+u)<2e-8
            assert abs(norm(scat(E,L)-scat(E,V[:2,:2]))**2-4/(1+u*u))<5e-8
        est=np.array([rates(E,b,c,*a) for b in check])
        e=est/truth-1
        if name in ('full','ft') or (E==.002 and c==.02):
            print(f"{E:.3f} {c:.2f} {name:5}",' '.join(f"{t:.8g}"
              for t in [xx,ww,(xx-x)/w,ww/w-1,*e[1],*e[0]]))
    if E==.002 and c==.02:
        print("in/elastic at true center and .06")
        print(truth)
        for name in ('noh','noz','ft','loss','mild'):
            a=variants[name]
            d=np.array([abs(rates(E,b,c,*a)-rates(E,b,c)) for b in grid])
            print(name,"grid max absolute in/elastic",d.max(axis=0))
