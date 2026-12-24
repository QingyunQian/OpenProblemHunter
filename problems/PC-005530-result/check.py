def check(value):
    if not value: raise ArithmeticError("test failed")

from math import cos,sin
for a in [16,48]:
    for j in range(-70,71):
        k=j/100.
        p,q=3-cos(k),1-cos(k)
        u=[(p if x<a else q)**(x-a) for x in range(1,65)]+[0]
        r=[u[x]-(p if x<a else q)*u[x-1] for x in range(1,65)]
        check(max(map(abs,r[:-1]))<1e-14 and r[-1]==-q*u[-2])
        check(abs(-r[-1]-q**(65-a))<=1e-14*q**(65-a))
        check(abs(k-sin(k))<=abs(k)**3/6)
    w=.05
    check(1000*((w*w/2)**(65-a)+w**3/6)<.021)
print("282 sectors; both programmed lanes and finite flight bound checked")
for center in (0.,.25,.99,1.,1.5,2.):
    check((center-1<0<center+1)==(abs(center)<1))
    if abs(center)<1:check((center-2)*(center+2)<0)
check(1000*((.05**2/2)**17+.05**3/6+1e-5)<.031)
print("internal-gap endpoints and perturbed flight bound verified")
