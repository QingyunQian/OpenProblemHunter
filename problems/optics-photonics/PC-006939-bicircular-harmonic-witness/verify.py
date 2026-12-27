"""Selection rules, covariance, and photon-count certificate. Exact arithmetic."""
from fractions import Fraction as F
from math import comb
from itertools import product

def check_channels():
    # Net absorptions in a,b,c. Negative means emission.
    channels=[((3,1),(-1,1,1)),((3,-1),(3,1,-1)),
              ((4,-1),(2,1,0)),((3,-1),(-1,0,2)),
              ((5,1),(1,2,0))]
    for (q,h),(a,b,c) in channels:
        assert q==a+2*(b+c) and h==b-a-c
    for a,b,c in product(range(-8,9),repeat=3):
        q,h=a+2*b+2*c,b-a-c
        assert (q+h-c)%3==0
    print("five vertices and 17^3 absorption triples checked")

def check_gaussian():
    # Matrix taking (b,c,X,L,Y) to (X',L',Y',C',B').
    # Use rational cos,sin and cosh,sinh. Input and output have all
    # position quadratures first, followed by all momentum quadratures.
    h,k=F(3,5),F(4,5)
    d,e=F(5,4),F(3,4)
    def block(sign):
        return [[0,k,h,0,0],[k,0,0,h,0],
                [0,sign*e*h,-sign*e*k,0,d],
                [0,d*h,-d*k,0,sign*e],[h,0,0,-k,0]]
    A,B=block(1),block(-1)
    for i,j in product(range(5),repeat=2):
        assert sum(x*y for x,y in zip(A[i],B[j]))==(i==j)
    # Squeezed input exp(-2r)=1/4 on (b+c)/sqrt(2).
    def cov(M,i,j,s):
        return (sum(x*y for x,y in zip(M[i],M[j]))+
                (s-1)*sum(M[i][:2])*sum(M[j][:2])/2)/2
    for i,j in ((0,1),(1,2),(0,2)):
        assert cov(A,i,j,F(1,4))!=0
        assert cov(B,i,j,F(4))!=0
    print("symplectic and three cross-covariance checks passed")

def check_count():
    # Ratio of the probability of (2j,m) to that of (0,m),
    # after removing x^(2j). m=0 or 2 detected photons.
    for j in range(50):
        c=F(comb(2*j,j),4**j)
        ratio=F(comb(2*j+2,j+1)*comb(2*j+2,2),2*4**j)
        assert ratio==c*(2*j+1)**2
        # Coefficient of z^j in (1+2z)(1-z)^(-5/2).
        term=c*(2*j+1)*(2*j+3)/3
        if j:
            prev=F(comb(2*j-2,j-1),4**(j-1))
            term+=2*prev*(2*j-1)*(2*j+1)/3
        assert ratio==term
    upper=F(16,31)
    lower=F(2,3)*F(15,16)**3
    print("conditional bounds after division by x^2",upper,lower)
    assert lower>upper
    print("PASS")

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    check_channels()
    check_gaussian()
    check_count()
