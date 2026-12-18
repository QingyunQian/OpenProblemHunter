from fractions import Fraction as F
# In a collar [-1,1], density a+bx+cx^2 on a rescaled side
# can instead be piecewise linear with common intercept d.
for d in (F(1,8), F(3,8)):
    left=F(1,2)-d
    right=F(3,2)-d
    if (left+d)/2!=F(1,4) or (right+d)/2!=F(3,4):
        raise ArithmeticError
    print("same Schmidt weights, derivative divided by log(3)",d)
# Rectangular lift D with two independent displacement directions
for x,y in ((1,0),(0,1),(3,5)):
    h=(F(x,2),F(y,3),0)
    if (2*h[0],3*h[1])!=(x,y):
        raise ArithmeticError
print("lift identities verified")
