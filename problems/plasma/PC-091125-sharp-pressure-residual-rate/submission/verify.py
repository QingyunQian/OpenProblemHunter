"""Exact algebra checks for the half-frequency kernel and doubled interpolation."""
from fractions import Fraction as Q
from math import prod, comb, log, exp, pi, sqrt

def sign_kernel(x,y):
    # Temperatures x^2,y^2, so powers 3/2 and 5/2 are integral.
    return (x**5+y**5-Q(5,2)*(x**3*y*y+y**3*x*x))/2

for y in range(1,51):
    for x in range(4*y,4*y+25):
        assert sign_kernel(x,y)>=Q(1,4)*x**5
for n in range(1,25):
    a=Q(9,10)
    assert sum(comb(n,j)*a**j*(1+a)**(n-j) for j in range(n+1))==(1+2*a)**n
print("symmetric positive-tail tests",1250,"finite-difference costs",24)

for n in [1,2,4,7,10]:
    a=Q(7,8)
    lambdas=[Q(j+1,2*(n+1)) for j in range(n)]
    v=[2*x+a for x in lambdas]
    sigma=[x/2 for x in v]
    def B(s):
        return prod((s-u)/(s+u) for u in sigma)
    r=[-2*u*prod((u+w)/(u-w) for w in sigma if w!=u) for u in sigma]
    G=[[1/(x+y) for y in sigma] for x in sigma]
    inv=[[r[i]*r[j]*G[i][j] for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(n):
            assert sum(G[i][k]*inv[k][j] for k in range(n))==int(i==j)
    for s in [Q(3),Q(7,3),Q(4,13)]:
        assert B(s)==1+sum(b/(s+u) for b,u in zip(r,sigma))
    # B(s/2)^2/(s+a+z): simple pole -a-z and double poles -v_i.
    z=Q(23,7)
    lead=1/B((a+z)/2)**2
    c2=[4*b*b/(a+z-u) for b,u in zip(r,v)]
    c1=[]
    for i,u in enumerate(v):
        reg=1+sum(2*r[j]/(w-u) for j,w in enumerate(v) if i!=j)
        c1.append(4*r[i]*reg/(a+z-u)-c2[i]/(a+z-u))
    for s in [Q(0),Q(5,17),Q(7,2),Q(11)]:
        assert B(s/2)**2/(s+a+z)==lead/(s+a+z)+sum(c1[j]/(s+u)+c2[j]/(s+u)**2 for j,u in enumerate(v))
    print("Gram inverse and doubled partial fractions OK, n =",n)

# Independent approximate value using the arithmetic-geometric mean.
a,b=1.0,sqrt(3)/2
for j in range(7):
    a,b=(a+b)/2,sqrt(a*b)
kappa=4*a/pi
assert 1.1864<kappa<1.1865
print("2/K(1/2) approximately %.9f, previous general rate %.9f"%(kappa,2/pi))
