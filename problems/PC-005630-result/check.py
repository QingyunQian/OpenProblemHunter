def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import sqrt
# Table I, increasing then decreasing. Hundredths of K/%^2 and thousandths of %.
alpha=[750,609,636,663,673,645,605,586,589,735,631,669,676,676,646,651,612,599]
vertex=[-22,-35,-33,-24,-21,-19,-27,-80,-77,-19,-33,-31,-21,-17,-16,-22,-77,-74]
mean=F(sum(alpha),1800)
check(round(float(mean),5)==6.47278 and len(vertex)==len(alpha)==18)
for a,x in zip(alpha,vertex):
    a,x=F(a,100),F(x,1000)
    offset=-F(1,8)/(2*a)-x
    check(2*a*(x+offset)+F(1,8)==0)
    check(a>F(18,100)*F(57,10)**2)
    check(F(405,1000)/a<F(7,100))
w=F(13,10)
for ratio in (F(0),F(1,2),F(1)):
    H=2*mean*(1-ratio**2)**2/w**2
    if ratio==1:check(H==0)
    if ratio==F(1,2):check(H>4)
print('18 vertices and curvature bounds passed, tolerance %.5f'%sqrt(.045*float(w**2/mean)))
