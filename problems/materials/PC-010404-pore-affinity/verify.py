"""Illustrative slit prediction for aqueous calcite. SI except lengths marked nm."""
from math import pi,cos,radians,log,exp,sqrt
T=298.
v=6.13e-29
g=.103
t=1.380649e-23*T
C=16*pi*g**3*v**2/(3*t**3)
s0=4.
b0=C/s0**2
print("coefficient, bulk barrier",C,b0)
def f(theta):
    y=cos(radians(theta))
    return (2+y)*(1-y)**2/4
def calc(H,angle,delta=4.,site=.3):
    x=s0-delta/H
    r=2*g*v/(t*x)*1e9
    assert H>2*r and x>0
    B=C/x**2
    a=2*site/H
    L=log(1-a+a*exp(B*(1-f(angle))))
    S=b0-B
    Y=log((1-a)*exp(-B)+a*exp(-B*f(angle)))+b0
    assert abs(Y-L-S)<1.e-9
    # At absolute crossover the normalized total equals the bulk rate.
    fcrit=1-log(1+(exp(-S)-1)/a)/B
    if fcrit>0:
        assert abs(log(1-a+a*exp(B*(1-fcrit)))+S)<1.e-8
    return x,r,S,L,Y,fcrit
for H in [6,12,24,48]:
    for theta in [90,120,140,155]:
        print(H,theta,'s, r*, sol, wall, total, fcrit',
              ' '.join('%.5f'%v for v in calc(H,theta)))
    for th in [120,140]:
        yy=[calc(H,th,d,l)[4] for d in [3.,5.] for l in [.1,.6]]
        print('sensitivity',H,th,'%.3f %.3f'%(min(yy),max(yy)))
