def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt,exp
from cmath import exp as ce
for d,v,y in [(1.,.7,.2),(.6,1.2,1.3),(1.,1.,3.)]:
    for t,u in [(.3,.4),(-.4,.2),(0,0)]:
        for E in (1e-4,1e-6):
            a=t*E
            q=E*sqrt(1-t*t-u*u)/v
            m=u*E-d*q*q
            k=sqrt(q*q+2*m/d+v*v/d**2)
            s=(E-a)/(m-d*k*k-v*k)
            r=(m+d*q*q-1j*v*q)/(E+a)
            b=-(r-s)/(r.conjugate()-s)
            U=1+b
            check(abs(abs(b)-1)<1e-12)
            check(abs(r+b*r.conjugate()-s*U)<1e-12)
            z=ce(1j*q*y)
            B=r*(z-1)+b*r.conjugate()*(z.conjugate()-1)+s*U*(1-exp(-k*y))
            limit=y/v-d/(2*v*v)*(1-exp(-v*y/d))
            check(abs(B/(U*(E-a))-limit)<100*E)
        print(d,v,y,t,u,round(limit,6))
