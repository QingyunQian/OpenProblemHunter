"""Independent floating-point cross-check. The proof uses certify.py instead."""
from math import log, sqrt, pi, exp
from cmath import exp as cexp

def check(A,c):
    k = 2*pi
    a,d = 0.985,0.98
    t = exp(-k*d)
    W0 = -t+A*t*t-2*d*k*t*(1-2*A*t)/3
    def vf(x,u=0):
        z = cexp(1j*k*u-k*x)
        w = W0+z-A*z*z
        D = 1j*(k*z*(1-2*A*z)+1.5*w/x)
        return (4*x*x*abs(D)**2/3-3*abs(w)**2)/(2*x)**3
    h = 1e-4
    dv = (vf(a-2*h)-8*vf(a-h)+8*vf(a+h)-vf(a+2*h))/(12*h)
    Z = dv*a**3/2
    def V(x,u=0):
        return vf(x,u)+Z/x**2
    L2 = -3/V(a)
    def mass(f):
        return (-f(2*h)+16*f(h)-30*f(0)+16*f(-h)-f(-2*h))*L2*(2*a*a/3)/(12*h*h)
    radial,axion = mass(lambda z: V(a+z)),mass(lambda z: V(a,z))
    assert radial>0 and axion>0
    # Integrate in sigma. y=F*(L/r)^2, z=log(r/L). Use H^2 and its derivative.
    def rhs(x,z,y):
        t = exp(-k*x)
        w = W0+t-A*t*t
        p = k*t*(2*A*t-1)
        H2 = w*w/(8*x**3)-Z/(3*x*x)
        dH2 = w*p/(4*x**3)-3*w*w/(8*x**4)+2*Z/(3*x**3)
        dx_dz = -2*x*x*dH2/(3*H2)
        speed2 = 1.5*(dx_dz/x)**2
        return 1/dx_dz,(exp(-2*z)-L2*V(x)-(3+speed2/2)*y)/dx_dz
    def integrate(n):
        z = log(300)
        y = (1-1/300)/300**2-L2*V(c)*(1-1/300**3)/3
        step = (a-c)/n
        for j in range(n):
            x = c+j*step
            def pair(f,yz): return f*yz[0]+z, f*yz[1]+y
            one = rhs(x,z,y)
            two = rhs(x+step/2,*pair(step/2,one))
            three = rhs(x+step/2,*pair(step/2,two))
            four = rhs(x+step,*pair(step,three))
            z,y = pair(step/6,[u+2*v+2*w+t for u,v,w,t in zip(one,two,three,four)])
            assert y>0
        return z,1+exp(-2*z)-y
    coarse = integrate(2048)
    z,scaled = integrate(8192)
    print("A",A,"Z %.10g m^2L^2 %.7f %.7f end log(r/L) %.8f mu*L^2/r^3 %.10g"%
          (Z,radial,axion,z,scaled))
    assert z>log(300) and scaled<-0.00010
    assert abs(z-coarse[0])<2e-5 and abs(scaled-coarse[1])<1e-7

for A,c in ((147,1.04350),(150,1.05150),(160,1.07850)):
    check(A,c)
