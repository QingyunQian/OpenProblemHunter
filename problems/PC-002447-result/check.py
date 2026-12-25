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
