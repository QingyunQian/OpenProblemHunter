from fractions import Fraction as F
from math import factorial
def check(x):
    if not x: raise ArithmeticError()
def e(x,n):
    return sum(x**k/factorial(k) for k in range(n+1))
d=F(1,10)
a=1-d**2/24
v=(1/(4*F(15,100)*60)+60*d*d/20)/a**2+F(1,100)
check(v<F(68,1000) and e(-5*v,5)>F(7,10))
check(F(15,10000)+F(317,100)*F(5,10000)+F(8,10000)<F(4,1000))
check(F(3,10**8)*1000*F(64,10)/a<F(2,10000))
B=1+2*(1-F(97,100)*F(5,2))*e(F(-5,4),17)+(1-F(97,100)*5)*e(F(-5,2),17)
check(B<F(-13,100))
check(e(F(53,10),20)>200)
R=F(313,10000)
check(R**2>F(30,7)**2*2*F(53,10)/200000)
check(2*(R+F(30,7)*F(4,1000))<F(1,10))
print('V < .068, attenuation > .70, B < -.13, statistical radius < .0313, doubled total margin < .10')
