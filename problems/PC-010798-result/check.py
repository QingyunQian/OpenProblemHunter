def check(value):
    if not value: raise ArithmeticError("test failed")

from cmath import exp
from itertools import product
k=.95+.15j
for r in (-2,0):
    def exact(h):
        s=0j
        for a,b,c in product((-1,1),(-2,0,2),(-1,1)):
            weight=(.5 if not b else -.25)/4
            V=(a+c)**2+b*b+2*(a+c)*b*k.real
            s-=weight*((a+c)*r+b)**2*exp(-h*h*(V/2+1j*(a-c)*b*k.imag))
        check(abs(s.imag)<1e-11)
        return s.real/2
    q=3+r*r+4*r*k.real
    for h in (.02,.01,.005):
        v=exact(h)
        check(abs((1-v)/h**2-q)<.01)
        check((v>1)==(r==-2))
        print(r,h,'signal/tree %.9f'%v)
