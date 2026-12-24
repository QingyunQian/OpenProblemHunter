def check(value):
    if not value: raise ArithmeticError("test failed")

from math import factorial
from itertools import product
def mom(n):
    return 0 if n%2 else factorial(n)//(2**(n//2)*factorial(n//2))
for k in [1,3,5,7]:
    for v in [-2,1,3]:
        b,c=1,2
        for power in [1,3]:
            s=0
            for w in product(range(4),repeat=power):
                i,j,l,h=[w.count(a) for a in range(4)]
                s+=v**i*b**j*c**l*mom(j+k*power)*mom(l+power)*mom(h)
            check(s==(0 if power==1 else 18*v*b*c*mom(3*k+1)))
    print(k,18*mom(3*k+1))
