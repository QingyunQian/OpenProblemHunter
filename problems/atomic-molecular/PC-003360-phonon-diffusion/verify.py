"""Checks on the uncovered-block argument, hbar=m=1.
Illustrative acoustic disk omega=c*q, g^2 dmu = q^4 exp(-2q)dq/c.
The other example is a square lattice with U=0.
"""
from math import exp,pi,sqrt,cos
from random import Random
rng=Random(3360)
c=1.3
for n in (1000,4000,16000):
    A=B=0.
    for i in range(n):
        q=24*(i+.5)/n
        w=q**4*exp(-2*q)/c*(24/n)
        A+=w/(c*q)
        B+=w/(c*q)**2
    print("n",n,"A %.10f B %.10f P_lower %.10f"%(A,B,exp(-2*(A+B))))
assert abs(A-6/(16*c*c))<1.e-9 and abs(B-2/(8*c**3))<1.e-9
# Uniform winding minorization in the centered square.
for s in (.3,1.,3.):
    a=exp(-(1+sqrt(.5))**2/(2*s))
    # sum over square shells in max norm
    Z=1+sum(8*k*exp(-(k-.5)**2/(2*s)) for k in range(1,40))+1.e-11
    p=a/Z
    minimum=1.
    for _ in range(500):
        x,y=rng.random()-.5,rng.random()-.5
        den=1.
        for u in (x,y):
            den*=sum(exp(-(u+k)**2/(2*s)) for k in range(-25,26))
        for i,j in ((0,0),(1,0),(0,1)):
            minimum=min(minimum,exp(-((x+i)**2+(y+j)**2)/(2*s))/den)
    print("block",s,"certificate %.9g sampled %.9g"%(p,minimum))
    assert minimum>=p
# Whole-interval Poisson mean bounding the dependent coverage event.
for w in (.15,.5,1.,3.):
    l,h,t=.7,1.7,4.
    dx=t/1200
    val=0.
    for i in range(1200):
        x=(i+.5)*dx
        if x<=h:
            val+=dx*(exp(-w*(max(l,x)-x))-exp(-w*(t-x)))/w
    assert val<(h-l)/w+1/w**2
print("finite-window coverage inequalities passed")
