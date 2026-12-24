def check(value):
    if not value: raise ArithmeticError("test failed")

from math import cos,sin,factorial,comb
from cmath import exp
def mul(A,B):
    return [[sum(x*y for x,y in zip(a,b)) for b in zip(*B)] for a in A]
def add(A,B,w=1):
    return [[x+w*y for x,y in zip(a,b)] for a,b in zip(A,B)]
def comm(A,B):return add(mul(A,B),mul(B,A),-1)
def q(t):return [[cos(t),1j*sin(t)],[-1j*sin(t),-cos(t)]]
Z=q(0)
def meas(A):return [[x/2 for x in row] for row in add(mul(Z,A),mul(A,Z))]
def norm(A):return max(abs(x) for row in A for x in row)
for T,u,v,w in [(1,.7,.2,.9),(2,1,.5,3),(.4,.1,.02,8)]:
    B=comm(q(u),q(T))
    check(norm(meas(B))<1e-13)
    z=exp(1j*w*(u-v))
    C=meas(add([[z.conjugate()*x for x in row] for row in mul(B,q(v))],mul(q(v),B),-z))
    target=4*sin(T-u)*sin(v)*z.real
    check(norm(add(C,[[1,0],[0,1]],-target))<1e-13)
    print("scalar contraction",round(target,8))
from fractions import Fraction as F
for m in range(25):
    for p in range(m//2+1):
        r=m-2*p
        cnt=comb(m,r)
        for j in range(1,2*p,2):cnt*=j
        check(F(cnt*2**(m+r),factorial(m))==F(2**p*4**r,factorial(p)*factorial(r)))
print("Wick factors through order 24 checked")
