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

E0, b0, c = .002,.05,.02
Y = inner(E0,b0,c,test=True)
ref,_ = outer(E0,b0,Y)
d = Y[2,2]+sqrt(b0-E0)
t = norm(Y[:2,2])
print("reference Y, open Y, d, coupling norm")
print(Y,ref,d,t,sep="\n")
print("eigenvalues of reference open Y",eigh(ref)[0])

def compare(E,b):
    y = inner(E,b,c,test=True)
    L,g = outer(E,b,y)
    S = scat(E,L)
    S0 = scat(E,ref)
    # Solve all channels without truncating, eliminating at infinity
    k = sqrt([E+A,E])
    M = y+diag([-1j*k[0],-1j*k[1],sqrt(b-E)])
    P = diag(np.exp(-1j*k))
    Sa = P@(eye(2)+2j*diag(sqrt(k))@solve(M,I[:,:2])[:2,:]@diag(sqrt(k)))@P
    assert norm(S-Sa)<1e-10
    err = abs((abs(eye(2)-S0)/abs(eye(2)-S))**2-1)
    return np.array([norm(L-ref,2), norm(S0-S,2), max(err.diagonal()), err[1,0]])

def ratio(E,b):
    return max(compare(E,b)[1:]/[.005,.01,.1])-1

u,x,v = peak(E0,c)
print("half point, center, half point and FWHM", u,x,v,v-u)
print("errors: op Y, op S, max elastic relative, inelastic relative")
for b in [.025,.035,u,x,v,.04,.047,b0,.06]:
    print("%.9f"%b,compare(E0,b))
for E in [.0015,.002,.0025]:
    print("sample E and boundaries bracketing b0",E,
        *(brentq(lambda b:ratio(E,b),*j) for j in ((.041,b0),(b0,.095))))
for e,h in [(.00005,.0001),(.0003,.001)]:
    z=np.array([compare(E,b) for E in np.linspace(E0-e,E0+e,21)
        for b in np.linspace(b0-h,b0+h,21)])
    print("box half sizes",e,h,"sampled maxima",z.max(axis=0))

e,h=.0003,.001
r=.000020
ds=.60*e+r
dmin=.03649-.0031-.00078
DL=ds+(.0154*r+.00767**2*.00388/.03649)/dmin
D12=r+(.011*r+.00543**2*.00388/.03649)/dmin
print("dmin,DL,D12",dmin,DL,D12)
print("elastic bound estimates")
for k in [sqrt(.0017),sqrt(.0117)]:
    print(k,2*np.sin(k+np.arctan(k/.221)))
