def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import combinations
# Pair ordering q1,p1,q2,p2. Orthogonal rows with dense symplectic pairing.
# Build a rational orthogonal reflection and verify the Pfaffian comparison.
v=[1,2,3,5]
U=[[F(i==j)-F(2*x*y,sum(t*t for t in v)) for j,y in enumerate(v)] for i,x in enumerate(v)]
def sym(x,y):return x[0]*y[1]-x[1]*y[0]+x[2]*y[3]-x[3]*y[2]
for i in range(4):
    for j in range(4):
        check(sum(a*b for a,b in zip(U[i],U[j]))==(i==j))
        if i!=j:check(sym(U[i],U[j])!=0)
C=[[sym(x,y) for y in U] for x in U]
w=[C[0][1]*C[2][3],-C[0][2]*C[1][3],C[0][3]*C[1][2]]
check(max(map(abs,w))<abs(sum(w))==1)
print("non-pairing Pfaffian contributions",*w)
# Fisher upper drift for a normalized Gaussian with position variance s and chirp b
for s in (F(1,5),F(1,2),F(3)):
    for b in (-2,0,3):
        I=1/s
        P=I/4+b*b*s
        cost=(s-1+I/4+b*b*s)/2
        drift=-F(1,2)+I/4-cost
        check(drift==I/8-s/2-b*b*s/2 and drift<=(P-s)/2)
print("Gaussian drift including nonzero currents passed")
