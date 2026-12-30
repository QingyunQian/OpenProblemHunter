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
for B in [1e16,2e16,3e16]:
    mu=B*R**3/2
    a=2*pi*mu**2/(I*np.sqrt(2)*GM)*.25
    b=8*pi*pi*mu**2/(3*I*c**3)
    print('B,active yr,Pdot off',B,P/a/yr,b/P)
    for p in [.2,1.,5.,P]:
        r=(GM*(p/pi)**2)**(1/3)
        dot=mu**2/np.sqrt(2*GM)/r**3.5
        print(p,r,r*2*pi/(c*p),dot, .75*dot*p/a/1.98847e33)
