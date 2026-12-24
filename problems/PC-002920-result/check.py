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
c=1-F(1,200)
Vstar=1-F(3,4)*F(4,5)*c*c+F(3,100)+F(N,80000)
cap=Vstar*(3*m*N+10/(F(4,5)*F(1,25)**2))/(4*m*(N-F(9,16))*(F(3,4)*c)**2)
check(cap<F(76,100))
for w0,eta0 in ((F(1,25),F(1,4)),(F(1,25),F(1,2)),(F(3,200),F(4,5))):
    check((1-F(3,4)*eta0)*F(4,3)*(1+9/(3*m*eta0*N*w0*w0))>1)
n=F(3*N,4)
c=1-w*w/2
V1=1+eta*(-F(3,4)*c*c+3*w*w)+2*eta*n/80000
single=V1*(3*m*eta*N+10/w**2)/(4*m*eta*(n-F(9,16))*c*c)
check(single<F(52,100))
print("uniform ratio",float(cap),"single high bin",float(single),"three exclusions certified")
