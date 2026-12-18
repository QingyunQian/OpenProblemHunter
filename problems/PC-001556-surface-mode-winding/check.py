from fractions import Fraction as F
p=F(1,4)
opened=[n for n in range(-10,11) if (n+p)**2<1]
a=F(3,4)
dw=-(2+F(1,3))/a-3
dg=-F(1,6)/a
rad=F(1,2)/(F(9,4)+F(15,4))
if opened!=[-1,0] or a*a!=(1+p)**2-1:
    raise ArithmeticError
if dw!=-F(55,9) or dg/dw!=F(2,55) or -rad/dw!=F(3,220):
    raise ArithmeticError
print("open orders",opened,"slope",dw,"loss",dg/dw,"radiation divided by sqrt(15)",-rad/dw)
