from fractions import Fraction as F
for i in range(1,21):
    v=F(i,9)
    m=F(2-i,5)
    t,s=F(i,3),F(1,7)
    y,z=F(1-i,3),F(3,2)
    def update(m,v,t,y):
        return (m+2*v*y)/(1+4*v*t),v/(1+4*v*t)
    if update(*update(m,v,t,y),s,z)!=update(m,v,t+s,y+z):
        raise ArithmeticError
    a,b=m,v
    if (a+b)**2/2-a*a-b*b!=-(a-b)**2/2:
        raise ArithmeticError
print("20 exact posterior composition and coherence exponent checks")
