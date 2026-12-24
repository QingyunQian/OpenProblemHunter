"""Separate numerical regression tests, including a negative control for G."""
import numpy as np
from math import sqrt

def adj(A): return A.conj().T
def sq(A): return np.vdot(A,A).real
def sym(A): return A+adj(A)
def tr(A): return np.trace(A).real
rng=np.random.default_rng(90312)
def draw(d,n):
    return rng.standard_normal((d,n))+1j*rng.standard_normal((d,n))
def unitary(d): return np.linalg.qr(draw(d,d))[0]
pairs=[(i,j) for i in range(3) for j in range(3) if i!=j]
def row(M,i): return np.hstack([M[i,j] for j in range(3) if i!=j])
def rows(M): return [row(M,i) for i in range(3)]
def trial(d,a):
    r=4
    I=np.eye(d,dtype=complex)
    X=I[:,:r]
    z=np.diag(np.exp(2j*np.pi*np.arange(r)/r))
    shift=np.roll(np.eye(r),1,axis=0)
    U=[np.kron(unitary(d//r),b) for b in [np.eye(r),z,shift]]
    # Input mixing on the orthogonal complement preserves the balanced compression.
    right=I.copy()
    right[r:,r:]=unitary(d-r)
    U=[u@right for u in U]
    W={(i,j):adj(U[i])@U[j] for i,j in pairs}
    C={k:adj(X)@M@X for k,M in W.items()}
    assert all(abs(np.trace(c))<1e-12 for c in [*C.values(),*W.values()])
    H=rows(C)
    S=[m@adj(m) for m in H]
    F=sum(sq(B) for B in S)
    L=sum(sq(B) for B in H)
    def energy(Y):
        blocks=rows({k:adj(Y)@M@Y for k,M in W.items()})
        return sum(sq(m@adj(m))+a*sq(m) for m in blocks)
    def linear(D):
        return {k:adj(D)@M@X+adj(X)@M@D for k,M in W.items()}
    def compression(D):
        return {k:adj(D)@M@D for k,M in W.items()}
    def inner(A):
        return 2*sum(np.vdot(S[i]@C[i,j]+C[i,j]@S[j]+a*C[i,j],A[i,j]).real for i,j in pairs)
    def first(D):
        E=rows(linear(D))
        return sum(sq(sym(q@adj(g)))+2*sq(adj(g)@q)+a*sq(q) for q,g in zip(E,H))
    def tangent(D):
        t=[np.trace(B) for (i,j),B in linear(D).items() if i<j]
        return np.r_[np.real(t),np.imag(t)]
    V=6*sqrt(F*(9+2*sqrt(1.5*L)+1.5*L))+2*a*(3+sqrt(1.5*L))
    G=4*sqrt(2*F*L)+2*a*sqrt(12*L)
    T=14*r*L+2*r*sqrt(F*L/2)-4*r*F-L*L+a*(12*r*r-2*r*L)
    base=2*(2*L-F)+2*a*(6*r-L)
    def column(v):
        return sum((first(np.outer(y,v.conj()))+first(1j*np.outer(y,v.conj())))/2 for y in I[r:])
    total=sum(column(v) for v in np.eye(r))
    assert base*r-1e-9<=total<=T+1e-9
    assert min(column(v) for v in unitary(r))>=base-1e-9
    H0=sym(draw(d,d))
    def replacement(y):
        basis=[np.outer(y,v) for v in np.vstack([np.eye(r),1j*np.eye(r)])]
        B=np.array([np.r_[tangent(D),np.vdot(H0@X,D).real] for D in basis]).T
        D=sum(c*Y for c,Y in zip(np.linalg.svd(B,full_matrices=True)[2][-1],basis))
        assert np.linalg.norm(tangent(D))<1e-10 and abs(sq(D)-1)<1e-10
        assert first(D)<=V+1e-9
        return D
    omitted=0
    for _ in range(6):
        N=draw(d,r)
        N[:r]=0
        N/=sqrt(sq(N))
        left,sig,right=np.linalg.svd(N,full_matrices=False)
        repl=[(s**2,compression(replacement(y))) for s,y in zip(sig,left.T)]
        A=compression(N)
        delta={k:sum(w*B[k] for w,B in repl)-A[k] for k in pairs}
        assert all(abs(np.trace(B))<1e-10 and np.linalg.norm(B,2)<=1+1e-10 and sq(B)<=2+1e-10 for B in delta.values())
        assert abs(inner(delta))<=G+1e-9
        # Direct finite differences on the exact Stiefel retraction.
        M=adj(N)@N
        lam,P=np.linalg.eigh(M)
        def fd(t):
            Z=(P/(1+t*t*lam)**0.5)@adj(P)
            return (energy((X+t*N)@Z)+energy((X-t*N)@Z)-2*energy(X))/(2*t*t)
        approx=(4*fd(.001)-fd(.002))/3
        predicted=first(N)+inner(A)-inner({k:(M@b+b@M)/2 for k,b in C.items()})
        assert abs(approx-predicted)<2e-6
        if abs(approx-(predicted-inner(A)))>1e-5: omitted+=1
    return omitted

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Enable assertions")
    misses=sum(trial(d,a) for a in [.406,.398] for d in [12,16,24,72] for _ in range(3))
    assert misses>100
    print("24 balanced frames, 144 normalized directions, 576 one-row replacements passed")
    print("Omitting the quadratic compression fails the finite difference test in %d/144 cases"%misses)
