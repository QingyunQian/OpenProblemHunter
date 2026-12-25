def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
for i in range(1,81):
    t=F(i,13)
    for l in (2,6):
        if l==2:
            a,b=1+t*t,t*t+(1-t*t)**2
        else:
            a,b=(1-3*t*t)**2+9*t*t,(-3*t+6*t**3)**2+(-1+6*t*t)**2
        h=(b+(1-l*t*t)*a)/4
        check(h-(F(1,2)-l*t*t/4-l*l*t**4/16)==(0 if l==2 else -9*t**6/2))
from itertools import product
for n in (6,12,24):
    x=sum((a*a+b*b+c*c)**-2.5 for a,b,c in product(range(-n,n+1),repeat=3) if a or b or c)
    print('N',n,'sum %.7f tail <= %.7f'%(x,13/n**2))

# Check the Laurent coefficients with Gaussian integers and rational Taylor sums.
from math import factorial,cos,sin,exp,log
import cmath
def mult(a,b):
    c=[0j]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c
p=[1,3j,-3]
v=[1j,-3,-6j,6]
coef=[x+y for x,y in zip(mult(v,v),mult(mult(p,p),[1,0,-6]))]
check(coef==[0,0,0,-6j,27,36j,-18])
def imag(k):
    return sum(F(int((coef[n]*(2j)**(k+n)).imag),factorial(n+k)) for n in range(7) if n+k>=0)
check([imag(k) for k in range(-6,1)]==[0,0,0,0,0,F(-24,5),0])
for x in (F(1,2),F(3),F(4,7)):
    for L in (1,3):
        for A in (1,5):
            W=(2*A/x**3)**2*(1-F(1,6))/2
            check(-1/(4*L**3*W)==-3*x**6/(20*L**3*A**2))
# Stable small-argument form and composite Simpson quadrature of the retarded kernel.
poly=[float(imag(k)) for k in range(-1,31)]
def kernel(x):
    w=cmath.exp(2j*x)*sum(coef[i]/x**i for i in range(3,7))
    if x>1:return w
    return complex(w.real,sum(c*x**k for k,c in enumerate(poly))/x)
def phase(x):
    z=cmath.exp(1j*x)*(1+3j/x-3/x**2)
    if x<=1:z=complex(z.real,-sum((-1)**k*x**(3+2*k)/(factorial(2*k)*(2*k+1)*(2*k+3)*(2*k+5)) for k in range(13)))
    return z.conjugate()/z
def J(b,a,n):
    h=log(a/b)/n
    factor=phase(b)
    total=0.
    for k in range(n+1):
        x=b*exp(k*h)
        total-=(1 if k in [0,n] else (4 if k%2 else 2))*x*(kernel(x)*factor).imag
    return total*h/3
prev=None
for b in (1.,.1,.01,.001,.0001,.00001):
    val=J(b,5,4096)
    check(abs(val-J(b,5,2048))<2.e-7)
    check(abs(val)<15*log(1/b)+25.6)
    end=-(kernel(b)*phase(b)).imag
    check(abs(end*b-(6*b*b+36)/(b**4+3*b*b+9))<1e-10)
    print("b %.6g J %.8f J-minus-leading %.8f"%(b,val,val-4.8*log(1/b)))
    if b<=.0001:check(abs((val-prev)/log(10)-4.8)<1e-5)
    prev=val
print("rolling coefficient, Laurent cancellation and endpoint response checked")
