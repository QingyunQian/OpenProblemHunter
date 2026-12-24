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
