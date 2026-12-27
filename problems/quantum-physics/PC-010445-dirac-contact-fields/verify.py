"""Exact finite-label algebra test for the continuum field rule."""
from fractions import Fraction as F
from itertools import product

pos=((-5,-1,1),(-4,2,6))
spin=(0,1)
single=lambda d:[None]+list(product(pos[d],spin))
basis=list(product(single(0),single(1)))
ident={(v,v):1 for v in basis}

def adj(A):
    return {(b,a):x for (a,b),x in A.items()}  # real test scattering matrix

def add(A,B,w=1):
    D=A.copy()
    for k,x in B.items():
        D[k]=D.get(k,0)+w*x
        if not D[k]:
            del D[k]
    return D

def mul(A,B):
    D={}
    for (a,b),x in A.items():
        for (c,e),y in B.items():
            if b==c:
                D[a,e]=D.get((a,e),0)+x*y
    return {k:x for k,x in D.items() if x}

def put(v,d,u):
    return (v[0],u) if d else (u,v[1])

def initial():
    return {(d,x,i):{(put(v,d,None),v):1 for v in basis if v[d]==(x,i)}
            for d in (0,1) for x,i in product(pos[d],spin)}

def scatter(a,b,i,j):
    return int((a,b)==(i,j))-F((2*a+b+1)*(2*i+j+1),15)

def direct(t):
    S={}
    for v in basis:
        R,L=v
        if R and L and 0<L[0]-R[0]<2*t:
            for a,b in product(spin,repeat=2):
                S[((R[0],a),(L[0],b)),v]=scatter(a,b,R[1],L[1])
        else:
            S[v,v]=1
    assert mul(adj(S),S)==ident
    return {u:mul(adj(S),mul(A,S)) for u,A in initial().items()}

def evolve(P,t,h):
    Q={}
    for (d,x,a),op in P.items():
        M=op.copy()
        for y in pos[1-d]:
            if not 2*t<(1-2*d)*(y-x)<2*(t+h):
                continue
            for b,i,j in product(spin,repeat=3):
                u=scatter(a,b,i,j) if d==0 else scatter(b,a,j,i)
                w=u-int((a,b)==(i,j))
                E=mul(adj(P[1-d,y,b]),P[1-d,y,j])
                M=add(M,mul(E,P[d,x,i]),w)
        Q[d,x,a]=M
    return Q

def bell():
    # CNOT applied to (|00>+|10>)/sqrt(2).
    psi={(i,i):1 for i in spin}
    X=[[0,1],[1,0]]
    Z=[[1,0],[0,-1]]
    def corr(A,B):
        return F(sum(psi[a,b]*psi[i,j]*A[a][i]*B[b][j]
                     for (a,b),(i,j) in product(psi,repeat=2)),2)
    assert corr(X,X)==corr(Z,Z)==1
    assert corr(X,Z)==corr(Z,X)==0
    # Bob settings (Z+X)/sqrt(2), (Z-X)/sqrt(2).
    numerator=2*(corr(Z,Z)+corr(X,X))
    assert numerator>0 and numerator**2/2==8

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    P=initial()
    t=0
    for h in (1,2,1,3):
        P=evolve(P,t,h)
        t+=h
        assert P==direct(t)
        print("time",t,"fields",len(P),"basis size",len(basis))
    bell()
    print("CHSH squared 8, PASS")
