def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp,sqrt,tanh,sinh
alpha=tanh(3)/6
def calc(t,a,c):
    h=1-c*t*sqrt(a)
    u=t*sqrt(a+t*t/4)+t*t/2
    w=u-t*t
    A=exp(-h/a)/(1+u/a)
    B=exp(h/a)/(1-w/a)
    p=(B-1)/(B-A)
    check(0<p<1)
    m=p*(h+u)-(1-p)*(h+w)
    m2=p*((h+u)**2+u*u)+(1-p)*((h+w)**2+w*w)
    return a*m-alpha,a*(m2/(2*alpha)-1)
r=6/sinh(6)
der=(1-3*r+2*alpha*(1+r))/(12*alpha*(1-r))
for c in (0,1,2):
    t=1.e-5
    lo,hi=.1,.2
    for j in range(60):
        mid=(lo+hi)/2
        if calc(t,mid,c)[0]>0:hi=mid
        else:lo=mid
    err,S=calc(t,mid,c)
    val=(S-calc(0,1/6,c)[1])/t
    check(abs(err)<1e-14 and abs(val-(1-c)*der/sqrt(6))<.0001)
    print(c,round(val,6),round((1-c)*der/sqrt(6),6))
from statistics import NormalDist
for tau0 in (.25,1.,2.):
    for c0 in (.5,1.,1.5):
        q0=NormalDist().cdf(-c0/(2*tau0)**.5)
        check(abs((2*tau0)**.5*NormalDist().inv_cdf(1-q0)-c0)<1e-12)
print("9 response quantile calibrations")
