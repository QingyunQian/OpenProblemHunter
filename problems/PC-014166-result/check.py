def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
from itertools import product
from math import e
for d in range(1,21):
    a=Q(1,2*(d+1))
    r=a*(1-a)**(d+1)/(1+a)**d
    check(r>1/(2*e*(d+1)))
    check(r*(1+a)**d/(1-a)**(d+1)==a)
    t=0.
    for _ in range(8):
        t=float(r)*(1+t)**d/(1-float(a))**(d+1)
        check(t<=float(a)+1e-12)
print('ratio bounds and tree recursion verified')
# Six spins in a free rectangular grid. Uniform vertex spins, with edge
# outputs corrupted by every possible edge mask. Verify the cut condition.
E=[(i,j) for i in range(6) for j in range(i+1,6) if j==i+3 or (j==i+1 and i//3==j//3)]
def cut(x):
    return sum((((x>>a)^(x>>b))&1)<<k for k,(a,b) in enumerate(E))
D={cut(x):x for x in range(32)}
check(len(D)==32)
count=0
for z in range(128):
    r=min(D,key=lambda u:(u^z).bit_count())
    for t in D:
        check((t&(r^z)).bit_count()*2<=t.bit_count())
    for x in range(64):
        check(cut(x)==cut(x^63))
    if (D[r]&1):
        count+=1
        check((r&z).bit_count()*2>=r.bit_count())
print('all 128 edge masks checked, endpoint failures',count)
# Exact conservative geometric bound at reset strength 2^-216
s=Q(4*2**15,2**27)
check(20*s/(1-s)**2<Q(1,4))
print('contour sum',20*s/(1-s)**2)
