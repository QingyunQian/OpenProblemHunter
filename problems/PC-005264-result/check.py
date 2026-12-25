def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt, sin, cos, atan2, pi
def angle(a,b):return atan2(a[0]*b[1]-a[1]*b[0],sum(x*y for x,y in zip(a,b)))
def field(z,t,eta,straight):
    return [sum(cos(w*(z*(1 if straight else sqrt(1-r*r*eta*eta))-t)+j*w)/3 for w,r in [(1,1),(2,.7),(3,.8)]) for j in (0,1)]
def rho(z,t,eta,h):
    a,b=[field(z,u,eta,True) for u in (t,t+h)]
    return sum(x*x for x in a+b)*angle(a,b)/(2*h)
for eta in [.2,.1,.05,.025]:
    z,t=1.4,.56
    check(abs(rho(z,t,eta,.27)-rho(z+.88,t+.88,eta,.27))<1e-12)
    err=sum((a-b)**2 for a,b in zip(field(z,t,eta,True),field(z,t,eta,False)))**.5
    check(0<err<=sqrt(2)*3*z*eta**2/(1+sqrt(1-eta**2)))
    print(eta,'error %.8f'%err)
s=.001
check(abs(((2+s*s)*angle([1,0],[1,s])-2*s)/s**3-1/3)<1e-6)

from math import pi,sin,cos,atan2
# Discrete version of the integrated bound under a norm-preserving phase change
z=[complex(1+.3*cos(j),.4*sin(j)) for j in range(31)]
for d in (.01,.15,.5):
    zp=[t*complex(cos(d*sin(j)),sin(d*sin(j))) for j,t in enumerate(z)]
    def charge(v):return sum((abs(x)**2+abs(y)**2)/2*atan2((x.conjugate()*y).imag,(x.conjugate()*y).real) for x,y in zip(v,v[1:]+v[:1]))
    check(abs(charge(zp)-charge(z))<=(2*pi*d+4*min(.49999,d))*sum(abs(t)**2 for t in z))
    print('discrete delay charge difference %.8f'%abs(charge(zp)-charge(z)))
