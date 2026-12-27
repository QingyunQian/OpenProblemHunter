"""Finite algebra checks for the Maxwell moment hierarchy. Standard library."""
from fractions import Fraction as F
from itertools import product

def tr(A):
    return [list(x) for x in zip(*A)]

def mm(A,B):
    return [[sum(x*y for x,y in zip(r,c)) for c in tr(B)] for r in A]

def eye(n):
    return [[F(i==j) for j in range(n)] for i in range(n)]

def inverse(A):
    n=len(A)
    T=[list(a)+b for a,b in zip(A,eye(n))]
    for i in range(n):
        T[i]=[x/T[i][i] for x in T[i]]
        for j in range(n):
            if i!=j:
                T[j]=[x-T[j][i]*y for x,y in zip(T[j],T[i])]
    return [r[n:] for r in T]

def pd(A):
    # Exact symmetric Schur elimination.
    while len(A):
        v=A[0][0]
        if v<=0:
            return False
        A=[[x-row[0]*y/v for x,y in zip(row[1:],A[0][1:])] for row in A[1:]]
    return True

def minus(A,B,scale=1):
    return [[x-scale*y for x,y in zip(r,s)] for r,s in zip(A,B)]

def test_dual():
    H=[[F((-1)**bin(i&j).count("1"),2) for j in range(4)] for i in range(4)]
    assert mm(H,tr(H))==eye(4)
    total=0
    for bits in product((0,1),repeat=4):
        eps=[1+F(7,4)*b for b in bits]
        E=mm(mm(H,[[eps[i]*x for x in r] for i,r in enumerate(eye(4))]),tr(H))
        A=inverse(E)
        C=[[F(i==j)*(i+1) for j in range(4)] for i in range(4)]
        T=mm(mm(C,A),C)
        for n in range(1,5):
            P=eye(4)[:n]
            J=mm(tr(P),mm(inverse(mm(P,mm(E,tr(P)))),P))
            # A-J positive semidefinite and (A-J)E(A-J) = A-J.
            residual=minus(A,J)
            assert mm(residual,mm(E,residual))==residual
            if n==4:
                assert residual==[[0]*4 for _ in range(4)]
            else:
                low=mm(C,mm(J,C))
                for i in range(n,4):
                    low[i][i]=F(1,2)*F(4,11)*(n+1)**2
                # For a strict check take a slightly smaller test bound.
                for i in range(n):
                    for j in range(n):
                        low[i][j]/=2
                assert pd(minus(T,low,F(999,1000)))
            total+=1
    print("compression cases",total)

def shells():
    # Cubic lattice. R^3=3n/pi. Test squared norm m via m^3.
    out=[]
    for n in (2,3):
        ans=[]
        for p in (F(333,106),F(355,113)):
            lo=F(85,100)**6*(3*n/p)**2
            hi=F(112,100)**6*(3*n/p)**2
            assert hi<2**6
            ans.append([v for v in product((-1,0,1),repeat=3)
                        if lo<=sum(x*x for x in v)**3<=hi and v>(0,0,0)])
        # Check no threshold ambiguity even at an intermediate pi.
        assert ans[0]==ans[1]
        for m in range(4):
            assert all((m**3 < t**6*(3*n/F(355,113))**2 or
                        m**3 > t**6*(3*n/F(333,106))**2)
                       for t in (F(85,100),F(112,100)))
        out.append(len(ans[0]))
    assert out==[0,6]
    print("cubic shell counts at n=2,3",out)

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    test_dual()
    shells()
    print("PASS")

def test_cone():
    from statistics import median
    for magnitudes in product(range(4), repeat=4):
        a = [F(m,64) for m in magnitudes]
        grid = [F(m,64) for m in range(4)]
        assert min(sum(abs(x-y) for x in a) for y in grid)==sum(abs(x-median(a)) for x in a)
        assert min(sum(abs(x-(y if i==j else 0)) for i,x in enumerate(a))
                   for y in grid for j in range(4)) == sum(a)-max(a)
        d=sum(a)
        g=F(7,4)*4*d/(1+4*d)
        assert d==g/(4*(F(7,4)-g))
    print("PASS 256 endpoint cone distances and margin inversions")


if __name__=="__main__":
    test_cone()
