"""Auxiliary exact tests for the adaptive multimode lower bound. Python 3 and SymPy."""
import sympy as s
from itertools import product
from fractions import Fraction as F

def pd(d,a):
    A=s.Matrix(d,d,lambda i,j: ((i+1)*(j+2)+a*i+j**2)%7-3)
    return s.eye(d)+A*A.T

def symmetric(d,a):
    A=s.Matrix(d,d,lambda i,j: (i*i+j*a+1)%5-2)
    return A+A.T

def psd(M):
    # exact positive semidefiniteness via a symmetric pivot
    assert M==M.T
    while M.rows:
        d=M[0,0]
        assert d>=0
        if d:
            M=M[1:,1:]-M[1:,:1]*M[:1,1:]/d
        else:
            assert not any(M[0,:])
            M=M[1:,1:]

for n,m in [(2,2),(3,2),(2,3)]:
    d=n*m
    for delta in [s.Rational(1,3),s.Rational(1,101)]:
        P=pd(d,2)
        Z=symmetric(d,3)
        H=symmetric(n,2)/13
        U=s.kronecker_product(s.eye(m),H)
        L=s.eye(d).col_join(U)
        J=s.zeros(d).col_join(s.eye(d))
        O=s.zeros(d).row_join(s.eye(d)).col_join((-s.eye(d)).row_join(s.zeros(d)))
        M=P.row_join(P*Z).col_join((Z*P).row_join(Z*P*Z+delta**2*P.inv()))
        assert M*O*M==delta**2*O
        Q=M+delta**2*J*J.T
        C=L*L.T+Q
        V=C.inv()
        D=P*(s.eye(d)+P).inv()
        S=(U-Z)*D*(U-Z)+delta**2*D.inv()
        assert S.inv()==J.T*V*J
        # Cyclic derivative of tr atan, moving square roots past the inverse.
        gradient=delta*D*(delta**2*s.eye(d)+(U-Z)*D*(U-Z)*D).inv()
        assert gradient==delta*S.inv()
        psd(s.eye(d)-L.T*V*L)
        psd(s.eye(d)/(delta**2)-S.inv())
        w=s.Matrix(range(1,n+1))
        K=s.eye(n)-w*w.T/w.dot(w)
        A=J*s.kronecker_product(s.eye(m),K)
        assert (A.T*V*A).trace()==(S.inv()*s.kronecker_product(s.eye(m),K)).trace()
        x=s.Matrix(s.symbols('x:'+str(d)))
        y=s.Matrix(s.symbols('y:'+str(2*d)))
        u=-L.T*V*A*x
        score=(y-L*x).dot(Q.inv()*(A*x+L*u))-x.dot(u)+u.jacobian(x).trace()
        assert s.expand(score-y.dot(V*A*x)+(L.T*V*A).trace())==0
print("Pure entangled seeds, Schur complement, trace derivative and compensated divergence: exact")

for n,k in [(5,3),(8,4),(10,5)]:
    X=s.Matrix(n,k,lambda i,j: 100+int(i==j)+i*j)
    G=X.T*X
    W=1+G.trace()*G.inv().trace()
    for signs in product([0,1],repeat=k-1):
        groups=[[0]]
        for j,a in enumerate(signs,1):
            if a:groups.append([])
            groups[-1].append(j)
        def perp(ix):
            if not ix:return s.eye(n)
            D=X[:,ix]
            return s.eye(n)-D*(D.T*D).inv()*D.T
        B=perp(list(range(k)))
        for group in groups:
            A=perp([j for j in range(k) if j not in group])
            assert A*A==A
            psd(perp(list(range(group[0])))-A)
            B+=A
        psd(W*B-s.eye(n))
print("Leave-one-batch projections: frame inequality and nesting for all ordered contiguous partitions tested")

for sizes in product(range(1,7),repeat=5):
    for h in range(1,8):
        blocks=[]
        for size in sizes:
            if blocks and blocks[-1]+size<=h:blocks[-1]+=size
            else:blocks.append(size)
        assert all(u+v>h for u,v in zip(blocks,blocks[1:]))
        assert len(blocks)<=1+2*sum(sizes)/h
for i in range(20):
    a=F(4,3)*(1-F(1,4)**i)
    p=1+F(3,4)*a
    q=1+max(F(3,4)*a,p/2)
    assert max(a,F(2,3)*q)==F(4,3)*(1-F(1,4)**(i+1))
print("Block packing and exponent updates: exact")
