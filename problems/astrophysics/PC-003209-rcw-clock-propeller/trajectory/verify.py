import numpy as np
pi=np.pi
I=1e45
M=1.4*1.98847e33
GM=6.6743e-8*M
c=2.99792458e10
yr=365.25*86400
R=1.e6
P=24030.42
S=1.01
ds=1.097e-12
print('evolution slope',P*ds/S,'fraction',ds/S,1.6e-9/P)
for xi in [1,.7,.5]:
    for age in [2000,1500]:
        mu=np.sqrt(4*I*np.sqrt(2)*GM*P/age/yr/2/pi/xi**3.5)
        print('bound',xi,age,2*mu/R**3)
from scipy.integrate import quad
from scipy.optimize import brentq
B=1.e15
xi=.7
mu=B*R**3/2
b=8*pi*pi*mu**2/(3*I*c**3)
a=2*pi*mu**2*xi**3.5/(4*I*np.sqrt(2)*GM)
def time(u):
    return (u-1)/a-b*np.log((a*u+b)/(a+b))/a**2
def flux(p):
    r=(GM*(p/pi)**2)**(1/3)
    return r,xi**3.5*mu**2/np.sqrt(2*GM)/r**3.5
u=brentq(lambda q:q*q+2*b*(2000*yr-time(q))-P*P,1,P)
print("a,b,stop,active yr,off pdot",a,b,u,time(u)/yr,b/P)
for p in (1,u):
    r,dot=flux(p)
    print('P,r,light ratio,flux, dissipated scale',p,r,r*2*pi/(p*c),dot,GM*dot/(2*r))
mass=quad(lambda z:flux(np.exp(z))[1]*np.exp(z)/(a+b/np.exp(z)),0,np.log(u))[0]
print("mass (Msun)",mass/1.98847e33)
assert time(u)<2000*yr and b/P<1.6e-9 and abs(u*u+2*b*(2000*yr-time(u))-P*P)<.01
for f in [1.5,2,3,5,10,30,100]:
    print(f,4*(f-1)/f**2)
print('fractional beat drift interval per year',*(yr*(ds/S+i*1.6e-9/P) for i in [-1,1]))
