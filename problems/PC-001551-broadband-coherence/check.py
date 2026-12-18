from fractions import Fraction as F
from itertools import product
def check(x):
    if not x: raise ArithmeticError()
grid=[tuple(F(i,8) for i in t) for t in product(range(9),repeat=4) if sum(t)==8]
for tau in [1,2,4]:
    feasible=[z for z in grid if max(z)*tau<=1]
    for q in grid:
        bound=sum(max(F(0),x-F(1,tau)) for x in q)
        optimum=min(sum(abs(x-y) for x,y in zip(q,z))/2 for z in feasible)
        check(optimum==bound)
# Direct complex-amplitude check of complementary delays and the chord identity.
from cmath import exp,pi
for n in [2,3,4,8,17]:
    for j in range(55):
        t=j*.117
        z=[exp(1j*(t-2*pi*k/n)) for k in range(n)]
        a=[sum(w**l for l in range(n))/n for w in z]
        b=[sum(exp(1j*t*(n-1))*w**(-l) for l in range(n))/n for w in z]
        check(abs(sum(abs(x)**2 for x in a)-1)<1e-11)
        check(max(abs(y-exp(1j*t*(n-1))*x.conjugate()) for x,y in zip(a,b))<1e-11)
        check(abs(sum(abs(x*(1-w))**2 for x,w in zip(a,z))-abs(1-exp(1j*n*t))**2/n)<1e-11)
print('495 exact spectral optima and 275 floating-point Fourier networks passed')
