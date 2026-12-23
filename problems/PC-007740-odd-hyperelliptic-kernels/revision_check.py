"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
# Ambient matrices preserve the zero-sum hyperplane. The extra column
# direction is discarded when the connection is printed.
def demo(m):
    def mat(f):return [[f(i,j) for j in range(m)] for i in range(m)]
    def plus(*args):return mat(lambda i,j:sum(a[i][j] for a in args))
    def scale(c,a):return mat(lambda i,j:c*a[i][j])
    def mul(a,b,*rest):
        y=mat(lambda i,j:sum(a[i][k]*b[k][j] for k in range(m)))
        return mul(y,*rest) if rest else y
    def comm(a,b):return plus(mul(a,b),scale(-1,mul(b,a)))
    def norm(a):return max(abs(t) for row in a for t in row)
    def inv(a):
        u=[row[:]+e[:] for row,e in zip(a,I)]
        for j in range(m):
            p=max(range(j,m),key=lambda k:abs(u[k][j]))
            u[j],u[p]=u[p],u[j]
            u[j]=[v/u[j][j] for v in u[j]]
            for k in range(m):
                if k!=j:u[k]=[v-u[k][j]*w for v,w in zip(u[k],u[j])]
        return [r[m:] for r in u]
    I=mat(lambda i,j:float(i==j))
    def R(a,b,q):
        return mat(lambda i,j:((i==a)-(i==b))*(q[b]*(j==a)-q[a]*(j==b)))
    q=list(range(1,m+1))
    z=[-.5]*m
    P=scale(-1,R(0,1,z))
    Q=plus(I,scale(-1,P))
    def h(b,k):return plus(*(scale(-1/(j-1)**(k+1),R(1,j,b)) for j in range(2,m)))
    N=mul(Q,h(z,0),P)
    S=plus(scale(3,P),mul(Q,h(q,0),P))
    check(norm(mul(N,N))<1e-14 and norm(N)>.1)
    terms=[]
    coeff=[I]
    for k in range(1,15):
        a=h(z,k-1)
        terms.append(plus(mul(Q,h(z,k),P),mul(P,a,P),mul(Q,a,Q),mul(P,h(z,k-2),Q) if k>1 else scale(0,I)))
        y=plus(*(mul(terms[j],coeff[k-1-j]) for j in range(k)))
        u=plus(scale(1/k,y),scale(1/k**2,comm(N,y)),scale(1/k**3,comm(N,comm(N,y))))
        check(norm(plus(scale(k,u),scale(-1,comm(N,u)),scale(-1,y)))<1.e-10)
        coeff.append(u)
    a=[-.5+.01*t for t in q]
    C=mat(lambda i,j:a[i]*(i==j)-a[i]*a[j]/sum(a))
    check(norm(comm(C,P))>1e-4)
    for x in (.01,.0001,1e-6):
        U=plus(*(scale(x**k,v) for k,v in enumerate(coeff)))
        D=plus(Q,scale(1/x,P))
        H=plus(*(scale(1/(x-j+1),R(1,j,q)) for j in range(2,m)))
        def frame(l):return mul(U,plus(I,scale(l,N)))
        F0=frame(log(x))
        B=mul(plus(Q,scale(x,P)),plus(R(0,1,q),scale(x,H)),D)
        A=mul(inv(F0),B,F0)
        J=plus(I,scale(2j*pi,N))
        check(norm(plus(frame(log(x)+2j*pi),scale(-1,mul(F0,J))))<1e-9)
        err=norm(plus(A,scale(-1,S),scale(3*log(x),N)))
        if x==1e-6:check(err<.01)
        print("g",(m-1)//2,"x",x,"residual %.4g"%err,"xA on e_i-e_m")
        for row in A[:-1]:print(" ".join("%.5f"%(v-row[-1]) for v in row[:-1]))
for m in [3,5]:demo(m)
print("Issue 5161 revision checks passed")
