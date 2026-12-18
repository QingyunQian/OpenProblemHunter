from fractions import Fraction as F
def S(a,b,d):
    return sum(F(1,d+i*a+j*b) for i in (-1,1) for j in (-1,1))
last=100
for d in (20,100,1000):
    r=(S(1,1,d)+S(2,2,d)-2*S(1,2,d))*d**5/9
    if not 24<r<last:raise ArithmeticError
    last=r
    print(d,float(r))
if last>F(2401,100):raise ArithmeticError
