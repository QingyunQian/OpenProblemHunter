def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,tan,sqrt,sin,cos
def mode(j):
    lo=j*pi;hi=lo+pi/2
    for _ in range(65):
        k=(lo+hi)/2
        if k*tan(k)<1:lo=k
        else:hi=k
    c=1/sqrt(1+sin(2*k)/(2*k))
    return [sqrt(2)*c*k*sin(k)/(k*k-(pi*m)**2) for m in range(201)]
a,b=mode(0),mode(1)
for p in [0,.1,.5,.9,1]:
    for theta in [0,.3,1.2,pi]:
        z=complex(cos(theta),sin(theta))*sqrt(1-p)
        exact=[abs(sqrt(p)*x+z*y)**2 for x,y in zip(a,b)]
        D=[p*x*x+(1-p)*y*y for x,y in zip(a,b)]
        pred=[d+(exact[0]-D[0])*x*y/(a[0]*b[0]) for x,y,d in zip(a,b,D)]
        check(max(abs(x-y) for x,y in zip(exact,pred))<1e-14)
        check(abs(1-exact[0]-2*sum(exact[1:]))<16/(3*200**3))
print("20 independent amplitude comparisons through mode 200 and tail checks passed")
