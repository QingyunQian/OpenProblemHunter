"""Physical MHV check: dense cofactor vs stationary action through order 5.
Complex Euclidean Fourier modes in spatial Coulomb gauge, gYM=1.
SPDX-License-Identifier: Apache-2.0
"""
from itertools import combinations, product
from functools import lru_cache
import numpy as np
from numpy.linalg import norm
dot=np.dot  # bilinear, no complex conjugation
eye=np.eye(4)

def pieces(I):
    for r in range(len(I)):
        for cut in combinations(range(1,len(I)),r):
            yield tuple(I[i:j] for i,j in zip((0,)+cut,cut+(len(I),)))

def run(n,neg):
    p=np.array([[1,2,0],[-2,1,3],[0,-3,1],[3,1,4]],float)[:n-1]
    p=np.vstack([p,-p.sum(axis=0)])
    @lru_cache(None)
    def k(I):
        return p[list(I)].sum(axis=0)
    def basis(I):
        u=k(I)/norm(k(I))
        v=np.cross(u,np.eye(3)[np.argmin(abs(u))])
        v=v/norm(v)
        return np.array([np.r_[0.,v],np.r_[0.,np.cross(u,v)],eye[0]])
    def unit(i):
        a,b,_=basis((i,))
        f=(a+(-1 if i in neg else 1)*1j*b)/np.sqrt(2)
        assert abs(dot(p[i],f[1:]))<1e-12
        return (i,),norm(p[i]),f
    def D(t):
        return np.r_[-t[1],1j*k(t[0])]
    def vertex(L):
        # Cyclic trace coefficient of i tr(dA[A,A]) or tr([A,A]^2)/4.
        if len(L)==3:
            R=0j
            for i in range(3):
                a,b,c=(L[(i+j)%3][2] for j in range(3))
                R+=1j*(dot(D(L[i]),b)*dot(a,c)-dot(D(L[i]),c)*dot(a,b))
        else:
            a,b,c,d=[t[2] for t in L]
            R=2*dot(a,c)*dot(b,d)-dot(a,b)*dot(c,d)-dot(a,d)*dot(b,c)
        return R/sum(t[1] for t in L)

    # Matrix entries from the ordered Euler derivative D_mu F_{mu nu}.
    def expand(L):
        I=sum((t[0] for t in L),())
        E=sum(t[1] for t in L)
        a,b,*rest=[t[2] for t in L]
        if len(L)==2:
            x,y=map(D,L)
            src=-1j*(dot(x+2*y,a)*b-dot(2*x+y,b)*a+(x-y)*dot(a,b))
        else:
            c,=rest
            src=2*dot(a,c)*b-dot(a,b)*c-dot(b,c)*a
        q=norm(k(I))
        assert E>q+1e-10
        for j,d in enumerate(basis(I)):
            if j==2:
                yield E,j,dot(src,d)/q**2
            else:
                r=dot(src,d)/(E**2-q**2)
                yield E,j,-r
                yield q,j,r
    def labels(I):
        if len(I)==1:
            yield I,0,0
        else:
            for pi in pieces(I):
                for j in range(2+(len(pi)>1)):
                    yield I,pi,j
    def mode(l):
        I,pi,j=l
        if len(I)==1:
            return unit(I[0])
        return I,sum(norm(k(t)) for t in pi),basis(I)[j]
    S=tuple(range(n-1))
    states=[()]+[w for parts in pieces(S) if len(parts)>=2
                  for w in product(*(list(labels(I)) for I in parts))]
    assert len(states[-1])==n-1
    T=np.eye(len(states),dtype=complex)
    for j,w in enumerate(states[1:],1):
        if len(w)<=3:
            T[0,j]-=vertex([mode(t) for t in w]+[unit(n-1)])
        for i,u in enumerate(states[1:j],1):
            if len(w)-len(u) not in (1,2):
                continue
            m=next(a for a,t in enumerate(u) if len(t[0])>1)
            end=m+1+len(w)-len(u)
            if u[:m]!=w[:m] or u[m+1:]!=w[end:]:
                continue
            I,E,h=mode(u[m])
            for energy,l,value in expand([mode(t) for t in w[m:end]]):
                if abs(E-energy)<1.e-10 and l==u[m][2]:
                    T[i,j]-=value
    cof=(-1)**(len(T)-1)*np.linalg.det(T[:-1,1:])

    # Independent low-point expansion: solve ONLY for quadratic fields
    # by integrating the cubic trace variation by parts. No graph matrix.
    def response(I):
        if len(I)==1:
            return [unit(I[0])]
        X,Y=map(unit,I)
        a,b=X[2],Y[2]
        x,y=D(X),D(Y)
        z=-x-y
        c=1j*(dot(x-z,b)*a+dot(a,b)*(y-x)+dot(z-y,a)*b)
        q=norm(k(I))
        E=X[1]+Y[1]
        aux=c[0]*eye[0]/q**2
        spatial=c[1:]-k(I)*dot(k(I),c[1:])/q**2
        h=np.r_[0.,spatial]/(E**2-q**2)
        return [(I,E,aux-h),(I,q,h)]
    terms=0j
    # A cyclic partition is unique by its set of start positions.
    for count in (3,4):
        for start in combinations(range(n),count):
            blocks=[tuple(a%n for a in range(i,j)) for i,j in
                    zip(start,start[1:]+(start[0]+n,))]
            if max(map(len,blocks))>2:
                continue
            weight=0.5 if n==4 and count==3 else 1
            terms+=weight*sum(vertex(L) for L in product(*map(response,blocks)))
    assert abs(cof-terms)<1.e-11 and abs(cof)>1.e-9,(cof,terms)
    return len(T),cof,abs(cof-terms)

for n in (3,4,5):
    data=[run(n,h) for h in combinations(range(n),2)]
    print("n=%d matrix=%d MHV choices=%d (--+...)=(%+.10g%+.10gj) max error <1e-11" %
          (n,data[0][0],len(data),data[0][1].real,data[0][1].imag))
