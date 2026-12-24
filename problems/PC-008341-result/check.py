def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
M,n,b=1000,Q(1,1000),Q(1,1000000)
B=b/(n*(1+n))
A=1+b*n
C=1+2*n
V=(1+(2-b)*n)/A
q=2*n*(1+n)/A
X=V+B*q*q*M*A
Y=3*V**2+6*V*B*q*q*M*A+B**2*q**4*M*(M+1)*A**2
r=1+2*n
X2=(-b*(2-2*b)+M*B*(r-q*b)**2*A**2)/A**3
D10=(1/C-1/V)*X2/2-(Y-6*C*X+3*C*C)/(2*C**4)
v1=(2-2*b)/A**2
v2=-v1*b/A
q1=(r-q*b)/A
q2=-q1*b/A
w1=-v1/V**2
w2=-v2/V**2+v1**2/V**3
l1=q1/V+q*w1
d1=b/A**2-B*(2*q*q1/V+q*q*w1)/2
d2=-b*b/A**3-B*((q1*q1+2*q*q2)/V+2*q*q1*w1+q*q*w2)/2+C*B*l1*l1/2
h1=(1-C/V)*v1/V
h2=(1-C/V)*v2/V
log1=-M*b/A-h1/2+M*d1
log2=M*b**2/(2*A**2)-(h2-h1*h1/2)/2+M*(d2+d1*d1/2)
D01=-log2-log1*log1/2
check(-101<D10*10**11<-100 and -200<D01*10**8<-199)
for d in (D10,D01):print(d, float(d))
