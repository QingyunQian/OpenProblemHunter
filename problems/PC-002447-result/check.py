def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
for i in range(1,51):
    r=F(i,7)
    # y=(1+r^2)^(-1/2), multiply radial Laplacian by (1+r^2)^(5/2)
    check(-(1+r*r)+3*r*r-2*(1+r*r)==-3)
    # a=1, 4 pi G(y)=6 y^2, z1=1-r^2. z2 uses positive part of z1
    if r>1:
        z=1-6*(F(1,2)-F(2,4)+F(1,6)-(F(1,3)-F(2,5)+F(1,7))/r)
        check(z==F(16,35)/r)
print("critical solution and exact first even bracket verified")

# Integrated force for a clipped Einstein denominator and the critical kernel.
for j in range(1,8):
    d=F(1,2**j)
    for l in range(101):
        s=F(l,100)*d
        val=d/2+s*s/(2*d)
        check(d/2<=val<=d and val>=s)
    check(d/2+d*d/(2*d)==d)
# Exact differentiation of the Pohozaev expression, using y''=-2y'/r-K*y**4.
for j in range(1,18):
    r,y,p,k=F(j,7),F(18-j,3),-F(j,5),F(8,3)
    u=-2*p/r-k*y**4
    dp=3*r*r*(p*p/2+k*y**5/5)+r**3*(p*u+k*y**4*p)+r*y*p+r*r*(p*p+y*u)/2
    check(dp==k*r*r*y**5/10)
print("metric extension and subcritical Pohozaev identity verified")

# SPDX-License-Identifier: Apache-2.0
from fractions import Fraction as F
from itertools import product
def check(b):
    if not b:raise ArithmeticError("virial identity failed")
samples=0
for i,j,k,l in product(range(1,8),repeat=4):
    s=F(i,9)
    a=1-s
    h=F(j,9)
    u=F(k,6) # 4 pi r^2 rho
    v=F(l,7) # 4 pi r^2 integral rho
    b=(1-s*s)/2
    # dots mean differentiation in log r
    da=(u-b)/s
    dh=-((1-h)*b+v)/(s*s)
    dv=2*v+u*dh
    Q=(a*(a-h)/2+v)/s # functional / r
    dQ=((2*a-h)*da/2-a*dh/2+dv+Q*da)/s
    check(Q+dQ+a*Q/(2*s)==(6*v-u*h)/(2*s))
    w=a/h
    dw=da/h-w*dh/h
    check(dw==u/(s*h)-w*(1-w)*(1+s)/(2*s*s)+w*v/(s*s*h))
    samples+=1
print("exact GR derivative identities",samples)
for model,c,p in [('N',F(0),F(0)),('RP',F(5,16),-F(5,12)),('GR',F(33,16),-F(11,4))]:
    check(c+F(3,4)*p==0)
    print(model,"slope threshold",p)
