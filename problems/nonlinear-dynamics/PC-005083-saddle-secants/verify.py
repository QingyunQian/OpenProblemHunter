"""An explicit two-regime check at four affine branches and secant estimates."""
from fractions import Fraction as F
from itertools import product

a,b=F(3,10),F(1,10)
assert 4*a>1 and 4*a*b<1
rho=F(1,3)
assert 2-2*rho/(1-rho)>0
eta=F(1,1000)
theta=( (a+eta)*(b+eta)+eta**2 )/(a-2*eta)**2
assert theta < F(1,2)
assert (b+2*eta)/(a-2*eta) < 1
mats=[(a,eta,-eta,b),(a,-eta,eta,b)]
count=0
for word in product(range(2),repeat=6):
    A,B,C,D=1,0,0,1
    h=F(0)
    R=F(1)
    for i in word:
        e,f,g,k=mats[i]
        A,B,C,D=A*e+B*g,A*f+B*k,C*e+D*g,C*f+D*k
        R*=e+h*g
        h=(f+h*k)/(e+h*g)
    assert R==A and h==B/A
    assert 0 < (A*D-B*C)/R**2 <=theta**len(word)
    assert abs(h) < 1 and abs(C/A)<1
    count+=1
print("PASS:", count,"coupled products, cone contraction <=",theta,
      "affine 4-branch example has 4a =",4*a,"and 4ab =",4*a*b)
