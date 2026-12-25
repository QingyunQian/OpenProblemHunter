def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sin,cos,pi,sqrt
def f(x):
    return 1-x*x/10+x**4/280 if abs(x)<.01 else 3*(sin(x)-x*cos(x))/x**3
def integrate(m,l,b):
    v=d=0
    for i in range(m):
        z=-1+(i+.5)*2/m
        g=[(.5*f(b*sqrt(2+2*j*z)),l*(z+j)) for j in (-1,1)]
        for k in range(2*m):
            y=sqrt(1-z*z)*sin(pi*k/m)
            weight=(z*z+y*y)*2*pi/m**2
            v+=weight*(sum(a*t for a,t in g)*sin(l*y))**2
            d+=.5*weight*sum(a*(cos(l*y)-cos(t)) for a,t in g)**2
    return v,d
l=pi/2
x=integrate(160,l,.4)
y=integrate(320,l,.4)
check(all(a>0 and abs(a-b)<.0005 for a,b in zip(x,y)))
check(integrate(16,0,0)==(0,0))
print("stiffness %.6f recoil %.5f decoherence %.5f"%(2*l*l*f(.8),*y))

from math import pi,cos,sin
def dip(theta):
    return 2+cos(theta)**2,cos(theta)*sin(theta)
for i in range(33):
    th=pi*i/32
    h=1.e-5
    grad=[(b-a)/(2*h) for a,b in zip(dip(th-h),dip(th+h))]
    check(abs(sum(x*x for x in grad)-1)<1.e-8)
check(abs(sum((v-w)**2 for v,w in zip(dip(0),dip(pi/2)))-1)<1.e-13)
print("anisotropic point control for the perpendicular rotation and orthogonal axes checked")
