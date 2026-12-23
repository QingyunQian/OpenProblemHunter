from math import pi,erf
from scipy.integrate import quad
def weight(r):
    return 4*pi*r*r*(3/(4*pi))**2*pi*(4+r)*(2-r)**2/12
for x in (.25,1.,1.9,2.,3.,6.):
    F=x*x/2-3*x**3/16+x**5/160 if x<=2 else 1.2-1/x
    z=quad(lambda r:weight(r)*(1/r-1/x),0,min(2,x))[0]
    assert abs(z-F)<1e-11
    def H(r):
        v=quad(lambda t:erf(t/.1),abs(x-r),x+r)[0]/(2*x*r)
        return weight(r)*(erf(r/.1)/r-v)
    y=quad(H,0,2,points=[x] if x<2 else [])[0]
    print(x,z,y)
    assert 0<y<F
