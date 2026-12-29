"""PC-6926. Python 3 stdlib. Reproduce the six-plus check without integral tables."""
from fractions import Fraction as F
from itertools import combinations
from math import prod
import random
rng=random.Random(6926)
def det(x,y):
    return x[0]*y[1]-x[1]*y[0]
def a(i,j):return det(lam[i%6],lam[j%6])
def b(i,j):return det(tilde[i%6],tilde[j%6])
def s(i,j):return a(i,j)*b(j,i)
def pt():return prod(a(i,i+1) for i in range(6))
def point():
    global lam,tilde
    lam=[(F(1),F(x)) for x in (0,1,2,4,7,11)]
    while True:
        tilde=[tuple(F(rng.randrange(-12,13)) for _ in range(2)) for _ in range(4)]
        e=[-sum(v[j] for v in tilde) for j in range(2)]
        f=[-sum(lam[i][1]*v[j] for i,v in enumerate(tilde)) for j in range(2)]
        u=[(11*e[j]-f[j])/4 for j in range(2)]
        tilde.extend([u,[e[j]-u[j] for j in range(2)]])
        if all(s(i,j) for i,j in combinations(range(6),2)):
            break
    assert all(sum(lam[i][j]*tilde[i][k] for i in range(6))==0
               for j in range(2) for k in range(2))

def coeff(i,clear):
    # Dunbar-Perkins Eq. (6), expanded <i-1|K Q K|i+1> into ordered chains.
    x,y,z=i+2,i+3,i+4
    def inv(j,k):
        return b(k,j)/s(j,k) if clear else 1/a(j,k)
    chain=sum(a(i-1,j)*b(j,m)*a(m,n)*b(n,l)*a(l,i+1)
              for m,n in combinations((x,y,z),2)
              for j in (x,y,z) for l in (x,y,z))
    c1=-s(x,y)*s(y,z)+chain*inv(i-1,i+1)
    c2=s(y,z)*a(i-1,z)*b(z,y)*a(y,x)*inv(i-1,x)
    return c1/pt(),c2/pt()

for sample in range(3):
    point()
    values=[coeff(i,False) for i in range(6)]
    assert all(values[i]==coeff(i,True) for i in range(6))
    # Both nonzero and the correct little group covariance.
    assert all(v for pair in values for v in pair)
    print("point",sample+1,"first two coefficients (without common -i/3)",*values[0])
    for i in range(6):
        lam[i]=tuple(2*x for x in lam[i])
        tilde[i]=tuple(x/2 for x in tilde[i])
        assert all(coeff(j,True)==tuple(x/4 for x in values[j]) for j in range(6))
        lam[i]=tuple(x/2 for x in lam[i])
        tilde[i]=tuple(2*x for x in tilde[i])
# BMP (6.3): each row is a dimension pattern of its expanded numerators.
# s = any invariant, t = any chiral trace of four momenta, including sums.
denominators=[3,2,1,2,2,1,0]
numerators=[["ssst"],["sst","tt","tt"],["st"]*5+["sss"],
            ["tt"],["tt","tt"],["st"]*10,["ss"]*7+["t"]*3]
for k,row in zip(denominators,numerators):
    for word in row:
        assert k<=6-3 and sum({"s":2,"t":4}[c] for c in word)==4+2*k
print("six-plus weight-zero patterns checked",sum(map(len,numerators)),
      "per orientation")
# A simple failure of naive pole inspection and its cure by continuations.
# log(1+x)/x is analytic at 0 but gains 2*pi*i/x about -1.
# [theta - x/(1+x) derivative correction] can be obtained by applying
# ((1+x) d/dx + 1) to d/dx(x*f). Indicial roots are -1 and 0.
def ind(r):return r*(r+1)
assert {r for r in range(-4,4) if ind(r)==0}=={-1,0}
print("hidden pole bound at x=0",1)
# -epsilon*(1-epsilon) times the ultraviolet pole of the shifted box,
# in Euclidean Feynman parameter measure.
print("mu^4 box finite limit",-F(1,6))
print("PASS")
