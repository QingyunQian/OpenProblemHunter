from math import pi,sin,cos,exp
from scipy.special import iv,jv
from scipy.integrate import quad
def harmonic(n, beta, quantum):
    a=4
    phi=a/beta
    x=n*3*pi/4
    u,v=(a*cos(x),phi*sin(x)) if quantum else (a,phi*x)
    # Eq. (3), Fourier coefficient of order 2n including analytic continuation
    f=1.0
    for i in range(1,2*n+1): f*=(u-v)/(2*i)
    total=f
    for j in range(1,130):
        f*=(u*u-v*v)/(4*j*(j+2*n))
        total+=f
    direct=quad(lambda t:exp(-u*cos(t))*cos(2*n*t-v*sin(t)),0,2*pi,epsabs=1.e-12)[0]/(2*pi)
    assert abs(total-direct)<1.e-8,(total,direct)
    if quantum and n==2: assert abs(total-jv(4,phi))<1e-12
    return abs(direct)*(iv(n,a)/iv(0,a))**2/iv(0,a)
for beta in [1,9.2,-1.3,1e10]:
    a,b,c,d=[harmonic(n,beta,q) for q in (True,False) for n in (1,2)]
    print("beta",beta,"Q1 Q2 C1 C2",a,b,c,d,"jitter-free residual",b*c**4-d*a**4)
