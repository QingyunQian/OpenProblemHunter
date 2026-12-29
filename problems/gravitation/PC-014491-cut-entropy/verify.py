"""Exact regression for the weighted inverse estimate and EFT powers."""
from fractions import Fraction as F
from math import prod
def moment(k,p): # integral x^k (1-x)^p on [0,1]
    return F(prod(range(1,p+1)), prod(range(k+1,k+p+2)))
def ff(j,r):
    return prod(range(j-r+1,j+1)) if j>=r else 0
def gram(deg,p,r=0,trace=False):
    return [[F(0) if min(i,j)<r else ff(i,r)*ff(j,r)*(
              int(i+j==2*r) if trace else moment(i+j-2*r,p))
             for j in range(deg+1)] for i in range(deg+1)]
def positive(A):
    A=[row[:] for row in A]
    for i in range(len(A)):
        assert A[i][i]>0
        for j in range(i+1,len(A)):
            t=F(A[j][i])/A[i][i]
            for k in range(i,len(A)):
                A[j][k]-=t*A[i][k]
for p in [0,2,8,20]:
    A=gram(7,p)
    for r in (0,1,2,3):
        for trace in (False,True):
            B=gram(7,p,r,trace)
            # Check a deliberately loose inverse bound on the entire polynomial space.
            positive([[10**28*x-y for x,y in zip(u,v)] for u,v in zip(A,B)])
print("32 exact polynomial inverse and endpoint bounds, including zero weights at an endpoint")
for M in range(1,21):
    for N in range(2,31):
        beta=F(1,2*(2*M+1))
        J=(N+1)*2*(2*M+1)
        assert 1-beta*(2*M+1)>0 and beta*J>=N
        assert 1+beta*(J-2*M-1)>=N
print("580 derivative and remainder-order pairs checked")
