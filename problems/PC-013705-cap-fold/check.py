from math import sqrt
p0=-1j
for x in [-.9,-.1,0,.1,1,9]:
    for s in [1,-1]:
        u=s*complex(x)**.5
        N=u+p0
        qi=1+x+2*N*p0-N*N
        if abs(qi)>1e-12 or abs((p0-N)**2-x)>1e-12: raise ArithmeticError
    print("x",x,"cap closed")
for h in [1e-3,1e-6,1e-9]:
    x=sqrt(h)
    print("h",h,"leading gradient ratio %.9f"%(h/(4*x**1.5)))

# For H=1, m^2=2 a regular conformally coupled mode is
# f(tau)=tan(tau/2)^(l+1)/sin(tau). Its logarithmic derivative
# is (l+1-cos(tau))/sin(tau).
from math import cos,sin,pi
for ell in range(7):
    for tau in (.1,.4,.9,pi/2):
        q=(ell+1-cos(tau))/sin(tau)
        qp=1-q*cos(tau)/sin(tau)
        residual=qp+q*q+3*q*cos(tau)/sin(tau)-2-ell*(ell+2)/sin(tau)**2
        if q<=0 or abs(residual)>1.e-9:raise ArithmeticError
print("28 exact-mode equation samples with positive equator derivative")
