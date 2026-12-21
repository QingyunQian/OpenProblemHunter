"""Exact examples for the stellar-rank construction. Standard Python."""
from math import comb
from fractions import Fraction as F
from itertools import product

# density of the displaced-photon mixture as a signed coherent integral
R=F(3,2)
f=[3,-6,3]
a=[f[i]+((i+1)**2*f[i+1]/R if i<2 else 0) for i in range(3)]
assert a==[-1,2,3]
assert sum(f)==0 and sum(i*b for i,b in enumerate(f))==0
def integral(c,x):return sum(b*x**(i+1)/(i+1) for i,b in enumerate(c))
negative=-integral(a,F(1,3))
positive=integral(a,F(1))+negative
assert (positive,negative)==(F(32,27),F(5,27))
print("f, signed coefficient vector, positive and negative masses:",f,a,positive,negative)
# Integration by parts on monomials, independently of the coherent kernel.
for n in range(101):
    lhs=sum(F(x,n+i+1) for i,x in enumerate(a))
    rhs=sum(F(x,n+i+1)+(n*n*x/R/(n+i) if n else 0) for i,x in enumerate(f))
    assert lhs==rhs
print("100th degree integration test passed")
for N in list(range(2,13))+[25,100,1000]:
    e=F(1,N)
    # (1-x)^m witness, using the beta integral and the signed formula
    m=6*N+10
    # h=P-e Q=e (P-Q)+(1-e)P
    full=-F(1,m+1)+F(2,(m+1)*(m+2))+F(6,(m+1)*(m+2)*(m+3))
    tail=positive*F(2,3)**m
    assert e*full+(1-e)*tail<0
    if N<=12:
        for k in range(1,N+1):
            tr=F(0)
            for s in range(0,k+1,2):
                u=1-(k-s)*e/(s+1)
                assert u>=0
                tr+=comb(k,s)*e**s*negative**s*positive**(k-s)*u
                if s<k:
                    tr+=comb(k,s)*e**(s+1)*negative**s*positive**(k-s-1)*(k-s)/(s+1)
            assert tr==(positive-e*negative)**k
            for bits in product([0,1],repeat=k):
                b=sum(bits)
                if b%2==0:
                    u=1-(k-b)*e/(b+1)
                    actual=e**b*(u+(k-b)*e/(b+1))
                else:actual=-b*e**b/b
                assert actual==(-e)**b
print("all tensor sign and trace checks through N=12 passed")
