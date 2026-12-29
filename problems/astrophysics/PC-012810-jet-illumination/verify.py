"""Axisymmetric photon budgets, delay selection and a finite capacity cap."""
from math import sqrt,expm1,exp
G=10.
B=sqrt(1-1/G**2)
P=4.
Q=100.
def integral(z,region,n=5000,cap=1.e100):
    lo,hi=region
    v=uv=lag=prompt=0.
    for j in range(n):
        u=lo+(hi-lo)*(j+.5)/n
        s=sqrt((1-z)**2+2*z*(1-u))
        w=(u-z)/s
        r=Q*((1-B)/(1-B*w))**P/s**2
        x=min(r,cap)
        delay=s+z-u
        assert delay>=-1.e-14
        v+=x
        uv+=r
        lag+=x*delay
        # prompt fraction by 0.1 R/c, for exponential response time 0.01 R/c
        if delay<.1:prompt+=x*(-expm1(-(0.1-delay)/.01))
    return v/n,uv/n,lag/v+.01,prompt/v
equ=(-.25,.25)
pol=(.98,1.)
def frac(y):return y/(1+y)
for z in [0,.5,.8,1.2,2.]:
    for region in [equ,pol]:
        a=integral(z,region,20000)
        b=integral(z,region,160000)
        assert abs(a[0]/b[0]-1)<.0001
        if z==0:
            u,v=region
            V=Q*(1-B)**P*((1-B*v)**(1-P)-(1-B*u)**(1-P))/((P-1)*B*(v-u))
            assert abs(V/b[0]-1)<1.e-7
    for cap in [1.e100,3.]:
        m=integral(z,equ,160000,cap)
        n=integral(z,pol,160000,cap)
        mid=.95*m[0]+.05*n[0]
        print("z, cap, eq, pol, frac5%, min w for 10%, polar lag, prompt",
              z,cap,*("%.7g"%v for v in (m[0],n[0],frac(mid),
               (1/9-m[0])/(n[0]-m[0]),n[2],n[3])))
print("exterior no-go for z>=1.2",Q*(1-B)**P/.2**2)

for Q,width,cap in [(100,.02,1e100),(100,.1,1e100),(100,.3,1e100),(10,.02,1e100),(100,.02,1),(100,.02,3),(100,.02,10)]:
    def obs(n):
        a=integral(.8,equ,n,cap)[0]
        b=integral(.8,(1-width,1.),n,cap)[0]
        return frac(.95*a+.05*b)
    f1,f2=obs(160000),obs(320000)
    print('input test',Q,width,cap,f2,abs(f1-f2))
    assert abs(f1-f2)<1e-5
