def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import product
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def wedge(x,y):return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])
for r,g,f in product([F(1,2),F(1,11),F(3,17)],[-2,0,3],[1,3]):
    d=(2,-1)
    q=(3,4)
    D=(f/r**2,d[0]/r,d[1]/r)
    B=(g,r*q[0],r*q[1])
    c=wedge(D,B)
    p=tuple(f*x-g*y for x,y in zip(q,d))
    check((1+dot(D,D)+dot(B,B)+dot(c,c))*r**4==f*f+r**2*(dot(d,d)+dot(p,p))+r**4*(1+g*g+(d[0]*q[1]-d[1]*q[0])**2)+r**6*dot(q,q))
    E=[r*r*((1+dot(B,B))*x-dot(D,B)*y) for x,y in zip(D,B)]
    H=[r*r*((1+dot(D,D))*y-dot(D,B)*x) for x,y in zip(D,B)]
    check(E[0]==f+r*r*(f*dot(q,q)-g*dot(d,q)))
    check(H[0]==r*r*g+g*dot(d,d)-f*dot(d,q))
    for i in (0,1):
        check(E[i+1]/r==(1+g*g+r*r*dot(q,q))*d[i]-(f*g+r*r*dot(d,q))*q[i])
        check(H[i+1]*r==(f*f+r*r*dot(d,d)+r**4)*q[i]-(f*g+r*r*dot(d,q))*d[i])
print('18 exact nonlinear constitutive tests passed')
