def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
r=4
s=Q(1,2)
for delta in [0,Q(1,10),1,2]:
 B=1+(r+s)/2
 d=r/(2+s)
 K=1+s+r-d
 a=2*d-1+2*K*(B+delta**2/B)
 p=(a+1+s-2*K)/r
 z=p+a+1+d
 u=-K
 v=-delta*u/B
 check(u*u+v*v<=a and p>0)
 check(B*u-delta*v==d-(a+1)/2)
 check(r*p+(1+s)*d-a-u==0)
 I=(a+1+2*u+2*d)/z
 H=4*d/z
 check(H<I*I and I+s*(1+d)/z==r*(p+1)/z)
 print(delta,'double, intensity, current, g2',*[str(x) for x in (d/z,I,s*(1+d)/z,H/(I*I))])
 if delta==0:
  check(d/z>Q(45,1000) and Q(395,1000)<H/(I*I)<Q(397,1000))
