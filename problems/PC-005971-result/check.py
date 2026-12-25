def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import sin,pi
j=F(1,48)-F(1,768)
check(4*j>F(78,1000))
error=F(4,2000)+F(8,10000)+F(8,20000)*F(10001,10000)*F(10002,10000)
check(4*j-error>F(6,100) and error<F(1,100))
for i in range(101):
    b=F(i,100)
    for k in range(-50,51):
        c=F(k,50)
        check((1-b-b*c)**2+b*b*(1-c*c)+4*b*(1-b)==1+2*b*(1-b)*(1-c))
N=2048
x=sum(4*sin(sin(2*pi*i/N))*sin(6*pi*i/N) for i in range(N))/N
check(.078<x<.079)
print('core coefficient %.9f, error/area < 0.00321'%x)

from math import comb, factorial
def two(a,b):
    return {k:a.get(k,0)+b.get(k,0) for k in set(a)|set(b)}
def scale(c,a):
    return {k:c*v for k,v in a.items()}
def mul(a,b):
    out={}
    for k,v in a.items():
        for l,w in b.items():out[k+l]=out.get(k+l,0)+v*w
    return out
sine={2*i+1:F((-1)**i,factorial(2*i+1)) for i in range(8)}
w={2*i:F((-1)**(i+1),2*factorial(2*i)) for i in range(1,9)}
power={0:F(1)}
series={}
for k in range(1,9):
    series=two(series,scale(F((-1)**k*k,factorial(k)**2),power))
    power=mul(power,w)
moment=mul(mul(series,sine),{1:6,3:-8})
q=abs(sum(v*F(comb(k,k//2),2**k) for k,v in moment.items() if k%2==0))
tail=F(9,factorial(9)**2)*F(90,89)
margin=F(1,10**9)
check(2*(tail+F(4,factorial(17))+F(2,factorial(18)))<margin)
check(F(6046951,10**8)<q-margin and q+margin<F(6046952,10**8))
check(2*(q-margin)-error>F(79,1000)+error)
check(4*(j+F(1,32*4*5*2*4*3*2))<F(79,1000))
print("trivial unit-area core %.10f, enclosure radius 1e-9"%q)
print("photon/gap factor %.4f times M/a, leading layer bound %d/a^2"%(20000*pi,800**2*2**3))
