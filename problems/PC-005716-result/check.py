def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,sqrt,sin,cos
def J(m,x):
    a=1 if m==0 else x/2
    t=a
    for j in range(1,32):
        t*=-x*x/(4*j*(j+m))
        a+=t
    return a
u=2.404825557695773
v=3.8317059702075125
check(max(abs(J(0,u)),abs(J(1,v)))<1e-13)
def quad(f,r,n):
    return sum(f((j+.5)*r/n)*(j+.5)*r*r/n**2 for j in range(n))
b=[sqrt(9*j*j*(1+24/(25-j*j))-w*w) for j,w in enumerate((u,u,v),1)]
ell=pi/(b[2]-b[1]-b[0])
check(1.782<ell<1.784)
f=lambda r:J(0,u*r)*J(1,u*r)*J(1,v*r)
a=quad(f,1,2048)
check(a>0 and abs(a-quad(f,1,4096))<1e-10)
bound=20*(2/pi-.04*ell-.01)
check(bound>11)
print('overlap %.8f coherence %.6f lower gain %.5f'%((b[1]-b[0])*a/u,ell,bound))
