def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt,cos,sin,pi
from itertools import product
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def cross(x,y):return tuple(x[j]*y[k]-x[k]*y[j] for j,k in ((1,2),(2,0),(0,1)))
def scale(x,z):return tuple(z*a for a in x)
for w in (1/3,2/3):
    for j,f in enumerate(([(1/sqrt(6),0,0),(0,1/sqrt(6),0),(0,0,1/sqrt(6))],
                [scale((cos(pi/8),1j*sin(pi/8),0),sqrt(.4)),(0,0,1/sqrt(10))])):
        for sign in (1,-1):
            a={k:(x,y,z*sign) for k,(x,y,z) in enumerate(f,1)}
            a.update({-k:tuple(b.conjugate() for b in x) for k,x in a.items()})
            check(abs(sum(dot(a[k],a[-k]) for k in a)-1)<1e-12)
            if j:
                check(all(abs(dot(a[k],cross(a[l],a[m])))<1e-12 for k,l,m in product(a,repeat=3) if k+l+m==0))
            x=dot(a.get(-3,(0,0,0)),cross(a[1],a[2])).real
            y=(dot(a[-2],cross(a[-1],a[1]))*dot(a[1],a[1])).imag
            check(abs(w*6*sqrt(6)*x+(1-w)*25*sqrt(10)*y/2-sign*(w,1-w)[j])<1e-12)
print("two weights, two extremizers and both reflected inputs verified")
