# SPDX-License-Identifier: Apache-2.0
"""Direct second-order projection, finite Fock space. Units meV."""
from itertools import combinations
from math import comb,sqrt,pi
import numpy as np

def example():
    e=1.602176634e-19
    h=6.62607015e-34
    b=.2
    l=sqrt(h/(2*pi*e*b))
    E=sqrt(2)*1.e6*h/(2*pi*l*e)*1000
    w=h*.42e12*1000/e
    M=20000
    K=M//2
    g=.001
    print("l/nm, E, photon, area/um^2",l*1.e9,E,w,M/4*h/(e*b)*1.e12)
    print("bare spin split, Coulomb scale times dielectric",2*.05788382*b,1439.965/(l*1.e9))
    print("mu(+)",-g*g/(w+E))
    print("A, B (dark then bright, + helicity)",g*g*shifts(E,w,M,K,1))
    print("dilute electron at zero, + and -",g*g*(1/(E-w)-1/(E+w)),0)
    return E,w

def shifts(E,w,M,K,pol):
    if pol==-1:
        return shifts(E,w,M,M-K,1)[::-1]
    a=2/(w+E)-.5/(w+(sqrt(2)-1)*E)
    b=-1/(w+E)+.5/(w+(sqrt(2)+1)*E)
    return np.array([[a,a-K/(w+E)],[b,b+(M-K)/(E-w)]])

M=4
def bit(n,j):
    return 1<<((n+2)*M+j)

def hop(x,i,o):
    if x&i or not x&o:return None,0
    x^=o
    s=-1 if ((x&(o-1)).bit_count()+(x&(i-1)).bit_count())%2 else 1
    return x|i,s

def sectors(K):
    sea=(1<<(2*M))-1
    def base(k):
        if not 0<=k<=M:return
        for c in combinations(range(M),k):
            yield sea+sum(bit(0,j) for j in c)
    return (list(base(K)),[x|bit(1,j) for x in base(K-1) for j in range(M)],
            [x^bit(-1,j) for x in base(K+1) for j in range(M)])

def energy(x,E):
    return E*sum(sqrt(n)*((x&bit(n,j)!=0)+(x&bit(-n,j)==0))
                 for n in (1,2) for j in range(M))

def second(states,initial,E,w,pol):
    # Assemble by one-body fermion hops into a common one-photon space.
    core={}
    for k,x in enumerate(states):
        assert abs(energy(x,E)-initial)<1.e-10
        for n in range(-2,3):
            for r in range(-2,3):
                if abs(r)-abs(n)!=pol:continue
                # Dirac spinors with signed lower component
                small=n if pol==1 else r
                coeff=1. if small==0 else np.sign(small)/sqrt(2)
                for j in range(M):
                    z,t=hop(x,bit(r,j),bit(n,j))
                    if t:core.setdefault(z,np.zeros(len(states)))[k]+=t*coeff
    return sum(np.outer(v,v)/(initial-w-energy(z,E)) for z,v in core.items())

def images(G,states,n,m):
    R=np.zeros((len(states),len(G)))
    for j in range(M):
        for k,x in enumerate(G):
            z,t=hop(x,bit(n,j),bit(m,j))
            if t:R[states.index(z),k]+=t
    return R

def check(E,w):
    for pol in (1,-1):
        old=None
        for K in range(M+1):
            G,A,B=sectors(K)
            C=second(G,0.,E,w,pol)
            np.testing.assert_allclose(C,np.eye(len(G))*C[0,0],atol=1.e-12)
            if old is not None:assert abs(C[0,0]-old+pol/(E+w))<1.e-12
            old=C[0,0]
            if not K or K==M:continue
            sub=second(A+B,E,E,w,pol)-np.eye(len(A+B))*old
            expect=np.zeros_like(sub)
            for s,t,Q,c,(dark,bright) in zip(
                    (0,len(A)),(len(A),len(A+B)),
                    (images(G,A,1,0),images(G,B,0,-1)),(K,M-K),
                    shifts(E,w,M,K,pol)):
                np.testing.assert_allclose(Q.T @ Q,c*np.eye(comb(M,K)),atol=1.e-12)
                expect[s:t,s:t]=dark*np.eye(t-s)+(bright-dark)*(Q @ Q.T)/c
            np.testing.assert_allclose(sub,expect,rtol=1.e-12,atol=1.e-12)
    print("all ground/optical matrix checks pass for w/E",w/E)

if __name__=="__main__":
    E,w=example()
    check(E,w)
    check(E,1.3*E)
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    import charge
    charge.run()
