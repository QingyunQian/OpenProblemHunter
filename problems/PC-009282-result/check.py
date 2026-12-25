def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,sinh,log
for B in (30,40,45):
 e=.11576764*B/1.676
 print(B,'LL meV',e,'5pct change meV',-log(.95)*e/(2*pi))
 print([round(x/sinh(x),7) for x in [14.694*1.676*t/B for t in (.1,.5,1,2,4,8,12)]])
 from math import exp
 check(abs(exp(-2*pi*(-log(.95)*e/(2*pi))/e)-.95)<1.e-12)
for E in (-3,-.3,0,.7,4):
 M=100;w=10
 xi=E-w*w/(E+M)
 check(abs((E-xi)*(E+M)-w*w)<1.e-10)
 check(abs(xi+w*w/M-(1+w*w/M**2)*E)<=w*w*E*E/(M**2*(M-abs(E)))+1.e-12)
