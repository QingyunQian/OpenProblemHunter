"""Exact mass-gap, tower, phase-polynomial and polarization checks."""
from fractions import Fraction as Q
from math import comb

def sym(n,d):
    return comb(n+d-1,n) if n >= 0 else 0

def st(n,d):
    return sym(n,d)-sym(n-2,d)

def critical(s,t,D):
    return (s-1-t)*(s+t+D-4)

def coeff(s,k,D,m2):
    return Q((s-k)*(s+k+D-3),(k+1)*(2*k+D-2))*(m2-critical(s,k,D))

count=0
for D in range(3,13):
    for s in range(2,25):
        for t in range(1,s):
            m2=critical(s,t,D)
            gap=critical(s,0,D)-m2
            assert gap==t*(t+D-3)
            M2=m2+gap+Q(1,7)
            assert coeff(s,t,D,m2)==0
            assert all(coeff(s,k,D,m2)>0 for k in range(t+1,s))
            assert all(coeff(s,k,D,M2)>0 for k in range(s))
            assert sum(st(j,D-2) for j in range(s+1))==st(s,D-1)
            count+=1
print("PASS",count,"tower, gap and polarization fixtures")

# Check the quotient-jet recurrence for arbitrary rational scalar jets.
# A derivative of X=rho*epsilon has the binomial coefficients of Leibniz's rule.
for n in range(1,19):
    r=[Q(2*i+3, i+1) for i in range(n+1)]
    e=[Q((-1)**i,i+2) for i in range(n+1)]
    X=[sum(comb(j,k)*r[j-k]*e[k] for k in range(j+1)) for j in range(n+1)]
    A=[]
    for j in range(n+1):
        A.append(r[0]**j*X[j]-
                 sum(comb(j,k)*r[0]**(j-k-1)*r[j-k]*A[k] for k in range(j)))
        assert A[j]==r[0]**(j+1)*e[j]
print("PASS phase polynomial through 18 derivatives")
