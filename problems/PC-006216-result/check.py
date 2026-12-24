def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,sqrt,exp,log
c=299792458
hc=1.973269804e-7
hb=hc/c
R=1/(2*pi)
m=510998.95
E=200000
s=.10
d=1e-7
g=1+E/m
b=sqrt(1-1/g**2)
B=b*g*m/(R*c)
T=1/(b*c)
def radiated(k):
    g=1+k/m
    b=sqrt(1-g**-2)
    return 4*pi/3*hc/137.035999*g**4*b**3/(b*g*m/(B*c))
w=radiated(E+8*s)
print('field T, period ns, dT/dE fs/eV, U eV',*[float('%.8g'%a) for a in (B,T*1e9,T/(E+m)*1e15,w)])
for N in [1,10,50,100]:
    dt=.02e-15
    D=.10e-15
    a=N*s*dt/hb
    u=N*s*s*D/hb
    V=exp(-a*a/(2*(1+u*u)))/(1+u*u)**.25
    err=sqrt(2)*N*N*(d+c*(N-1)/2*(abs(dt)+s*sqrt(2/pi)*abs(D)))*w/hc+3e-15
    print(N,'V %.8f err %.8g time fs %.7g slope fs/eV %.7g'%(V,err,hb*sqrt(-2*log(.9))/(N*s)*1e15,hb*sqrt(.9**-4-1)/(N*s*s)*1e15))
    check(0<V<=1)
