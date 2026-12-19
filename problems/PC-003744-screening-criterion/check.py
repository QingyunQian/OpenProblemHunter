from math import sqrt
for D in (.01,100.):
    for t in (1/16,1/2):
        F=lambda z:1/(z+t)+D/((z-1)**2+1)
        moat=F(1)>F(0)
        osc=sqrt(t)>sqrt((sqrt(2)-1)/2)
        if moat!=(D>1) or osc!=(t>.25):raise ArithmeticError
        print(D,t,"moat",moat,"leading oscillations",osc)

from cmath import sqrt as root
for r in (1.,1e-4,1e-8):
    for d in (-.9,-.3,0,.5,1.,1.25):
        w=-d+root(d*d-1)
        p=root(w*r**.5)
        if abs((r+2*d*r**.5*p*p+p**4)/r)>1e-12:raise ArithmeticError
        if d<1:
            if abs(abs(p.real)-r**.25*((1-d)/2)**.5)>1e-12:raise ArithmeticError
            if abs(abs(p.imag)-r**.25*((1+d)/2)**.5)>1e-12:raise ArithmeticError
        elif abs(p.real)>1e-12:raise ArithmeticError
print("18 vanishing-stiffness pole checks")
