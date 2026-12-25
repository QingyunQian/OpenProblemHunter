def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt
K,D,h=6.47,2,.003
g=sqrt(K*D)
p=.65
for i in range(-500,501):
    e=i/10000
    z=(sqrt(D**2+4*g*g*e*e)-D)/2
    check(abs(z+z*z/D-K*e*e)<1e-14)
    check(abs(z-K*e*e)<.000131)
    u=p*e
    f=K/p**2*u*u*e*e/(e*e+h*h)
    check(abs(f-K*e*e)<.000059)
print("1001 loading values checked")
print("upper errors in mK",round(1000*K*K*.05**4/D,6),round(1000*K*h*h,6))

for offset in (.1,.2,.3):
    shear=K/(4*p*p)*offset**2/(offset**2+h*h)
    amin=offset*sqrt(K/(4*p*p*.09)-1)
    check(3.82<shear<3.83 and amin>.64)
    check(.05**2/(.05**2+amin**2)<.01)
    check(4*p*p*.09*(1+h*h/offset**2)<.153)
    print('bias %.3f full-difference curvature %.6f minimum scale %.6f'%(offset,shear,amin))
