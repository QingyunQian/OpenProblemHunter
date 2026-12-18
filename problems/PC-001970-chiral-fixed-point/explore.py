from fractions import Fraction as Q
import math
r=Q(2,11); x=Q(11,2)-r
D=3*x*x/(1+x)-Q(25,2)
G=(Q(2,3)+r*4/25)/(D+Q(1,50))
B=(4-G/(2*r))*2/25
Y=3*G/(1+x)
H=(3*G/2+3*B)/(r+Q(1,2))
print('r x D A B Y W')
for z in (r,x,D,G,B,Y,H):print(z,float(z))
u=(-1+math.sqrt(1+4*x))/4*float(Y)
v=(-(4*u+Y)+math.sqrt((4*u+Y)**2-12*u**2))/2
z=(6*G-4*r*H+math.sqrt((4*r*H-6*G)**2-16*(3*G**2/4-2*r*H**2)))/8
print("U,V,Z,U+V,portal derivative",u,v,z,u+v,2*Y+2*r*H-3*G+4*z+4*v+8*u)
if (Q(2,3)+25*G/2+r*B/2-x**2*Y)!=0 or -4+25*B/2+G/(2*r)!=0: raise ArithmeticError
