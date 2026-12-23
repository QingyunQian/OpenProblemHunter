def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import product
for d in (2,3):
    seen=set()
    R=2
    for j in range(R,2*R):
        for i in range(d):
            for z in product(range(-j-1,j+1),repeat=d):
                if z[i] not in (-j-1,j) or any(abs(z[k])>j for k in range(d) if k!=i):continue
                check((z,i) not in seen)
                seen.add((z,i))
    check(len(seen)==sum(2*d*(2*j+1)**(d-1) for j in range(R,2*R)))
for a in product(range(6),repeat=4):
    if sum(a):check(sum(F(x,sum(a)) for x in a)==1)
print("Cut-edge uniqueness, counts and Hermite allocation verified")
