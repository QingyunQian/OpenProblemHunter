def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
# Costs of the chosen square and spherical meshes as exponents of k.
l=F(3,10)
check(min(2*l/3,F(1,2)-l)==F(1,5))
h=F(1,16); b=F(3,16); w=b+F(1,8)
check(min(2*h,b-h,w-b,1-2*w,(1-2*b)/5)==F(1,8))
for N in range(1,61):
    T=F(11*N,10)
    for m in range(N+1):
        check(2*m+(N-m)**2/T>=N*N/T)
print("square and sphere scale balances and heavy-tile bounds passed")
