# SPDX-License-Identifier: Apache-2.0
"""Check the null curvature reductions and generating optical profiles."""
import sympy as s
from scipy.integrate import quad
from math import pi,acos,cos,sqrt
p,d,h,hy,t=s.symbols("p d h hy t",real=True)
# d=(AB)'/(AB), dy/dr=y*d, y*d(ln h)/dy=hy
a,b=(1-p)*d,p*d
dd=d*d*(p-hy-1)
radial=s.expand(-dd-a*a-b*b+a*b+b*b)
assert s.expand(radial-d*d*(hy+2*p*(1-p)))==0
print("radial null curvature",s.factor(radial))
# In the angular direction the difference of log derivatives obeys
# -(a-b)' - (a+2b)(a-b)
da,db=s.symbols("da db")
angular=-(da+a*a)-2*a*b+(db+b*b)+a*b+b*b
assert s.expand(angular+(da-db)+(a+2*b)*(a-b))==0
print("angular flux derivative identity checked")
for Y in (16,32,128):
    D=(2/3)*(1-Y**(-1.5))
    C=(1-D)/(1+D)
    assert 0<C<.25 and abs(C+(1+C)*D-1)<1.e-14
    def angle(j):
        if j>=1:
            return (1+C)/sqrt(j)*quad(lambda a:sqrt(max(0,cos(a))),0,acos(j/Y))[0]
        return acos(j)+C*j*sqrt(1-j*j)+(1+C)*j*quad(
            lambda x:sqrt(x)/sqrt(1-j*j*x*x),1/Y,1,epsabs=1.e-13)[0]
    print("Y",Y,"C %.10f"%C)
    for j in (.01,.02,.2,.9,1.,2.,Y/2):
        deficit=pi/2-angle(j)
        assert deficit>0
        if j<.1:
            print("j",j,"deficit/j^3 %.9f"%(deficit/j**3))
    for n in range(1,100):
        assert 1/(2*n+1)+C/(2*n-1) > (1+C)/(2*n+1.5)
