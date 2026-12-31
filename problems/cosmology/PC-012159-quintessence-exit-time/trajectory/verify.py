"""Finite checks. No external dependencies."""
from fractions import Fraction as F
from math import sqrt, sin, exp, log
s=sqrt(2)
for j in range(1,101):
    x=F(j,100)
    for r in [F(0),F(1,10)]:
        m=(2-x*x-4*r)/3
        for b in [F(3,2),F(4,3)]:
            y=3-x*x/2-3*m-3*r
            assert x*(-2*x+b*y)-3*m/2-4*r == -1-3*x*x/2+b*x*(1+x*x/2)+r*(b*x-2)
print("boundary identity checked on 400 rational states")
def trial(delta,vary,h):
    def fun(a):
        x,m,r,p=a
        q=x*x/2+1.5*m+2*r-1
        b=s+delta*(1+vary*sin(p)**2)
        return (-(2-q)*x+b*(3-x*x/2-3*m-3*r),(2*q-1)*m,(2*q-2)*r,x)
    def add(a,b,k):
        return tuple(x+k*y for x,y in zip(a,b))
    a=(.1,.3,.0001,0.)
    n=0.
    b=s+delta
    K=b-a[0]+3*b*(a[1]+a[2])
    while a[0]**2+3*a[1]+4*a[2]<2:
        assert b-a[0]<=K*exp(-n)+1e-10
        k=fun(a)
        l=fun(add(a,k,h/2))
        m=fun(add(a,l,h/2))
        r=fun(add(a,m,h))
        a=add(a,[u+2*v+2*w+x for u,v,w,x in zip(k,l,m,r)],h/6)
        n+=h
        assert n<=log(K/delta)+h
    return n
print("delta, variable slope, N_exit on two grids, fine N_exit-log(1/delta)")
for vary in (0,1):
    for power in (2,4,6,8):
        delta=10.**-power
        a,b=[trial(delta,vary,h) for h in (.01,.005)]
        assert abs(a-b)<.011
        print("%g %d %.3f %.3f %.4f"%(delta,vary,a,b,b-log(1/delta)))
