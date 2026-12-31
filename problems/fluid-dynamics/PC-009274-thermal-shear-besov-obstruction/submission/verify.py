"""Scaling and shear checks for the fixed-law example."""
from fractions import Fraction as Q
from math import pi,sin,cos
alpha=Q(3,4)
temp=2*Q(15,8)-1
exponents=(temp-3*alpha,1+temp-5*alpha,8-5*alpha-1)
assert exponents==(Q(1,2),0,Q(13,4))
print("temperature, n*temperature, injection, start-cost powers",temp,*exponents)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
for k in ((1,2,3),(1,0,0),(0,1,-3)):
    x,y,z=k
    for p in ((-y,x,0),(z,0,-x)):
        assert dot(k,p)==0
        value=0
        for i in range(3):
            for j in range(3):
                for l in range(3):
                    for m in range(3):
                        S=(i==l)*(j==m)+(i==m)*(j==l)-Q(2,3)*(i==j)*(l==m)
                        value+=p[i]*k[j]*p[l]*k[m]*S
        assert value==dot(p,p)*dot(k,k)
print("transverse stress contractions OK")
for A in (2,4,16,64,256):
    for t in (.5,.75,1.):
        phi=A*t+t*t/2
        X=2*phi*sin(.5/A)
        assert .45<X<1.25
        vals=[1-cos(phi*(sin(2*pi*j/2048+1/A)-sin(2*pi*j/2048))) for j in range(2048)]
        assert sum(vals)/len(vals)>=X*X/8-1e-12
        if t==.5:print("A, normalized squared increment at t=1/2",A,"%.10g"%(sum(vals)/len(vals)))
