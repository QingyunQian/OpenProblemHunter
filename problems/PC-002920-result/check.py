def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
# pi^2 < 10 and cosine lower bound give a rational risk certificate
m=100;N=100;w=F(1,25);eta=F(4,5);c=1-w*w/2
V=1+eta*(-F(3,4)*c*c+3*w*w)+eta*N/80000
D2=4*eta*(N-F(9,16))*(F(3,4)*c)**2
ratio=V*(3*m*eta*N+10/w**2)/(m*D2)
check(ratio<F(69,100))
print("certified ratio upper bound",ratio,float(ratio))
