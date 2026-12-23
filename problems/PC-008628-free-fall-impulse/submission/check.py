from math import log,exp
from scipy.integrate import quad
G=6.67430e-11
h=1.054571817e-34
m=2.8e-14
r=1.5e-6
T=.005
F=lambda x:x*x/2-3*x**3/16+x**5/160 if x<=2 else 1.2-1/x
for z in (2,4,6,10):
    J=8*m*z*r/T
    speed=J/(4*m)
    a=G*m*m*T/(r*h)*(.65+1.2*(z-2)-log(z/2))/z
    num=G*m*m/h/r*quad(lambda t:F(min(t,T-t)*speed/r),0,T,points=[T/2,2*r/speed,T-2*r/speed])[0]
    print(z,a,J,exp(-a))
    assert abs(num-a)<1e-9
