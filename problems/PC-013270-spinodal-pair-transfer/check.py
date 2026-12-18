from math import exp,pi,cos,sqrt,factorial
k=3
def transfer(n):
    u=[2*pi*i/n for i in range(n)]
    return sum(exp(4*cos(x))*cos(k*x) for x in u)/sum(exp(4*cos(x)) for x in u)
a=transfer(128)
if abs(a-transfer(256))>1e-12:raise ArithmeticError
h=exp(-.2**2*k*k/2)
c=sum(exp(-3)*3**j*h**j/factorial(j) for j in range(60))
if abs(c-exp(3*(h-1)))>1e-13:raise ArithmeticError
b=.9*a*c*exp(-.015*k*k)
source=8*5*4/(80*79)*exp(-k*k*.15**2)
if not 0<b*b*source<source:raise ArithmeticError
print("source, transfer, final excess",source,b,source*b*b)
print("two ensemble null SE at M=32 and 1 million events each",2/sqrt(32*31*1e6))
