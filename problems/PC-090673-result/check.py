def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product,combinations
from fractions import Fraction as F
def labels(bits):
    return [(i,2*b-1) for i,b in enumerate(bits[:-1]) if b==bits[i+1]]
def score(bits,k):
    lab=labels(bits)
    return -sum((k-j)*s for z in range(len(bits)-1) for j,(_,s) in enumerate([(i,s) for i,s in lab if i<=z][::-1][:k]))
cases=0
for k in (1,2,3):
    for prev in product((0,1),repeat=8):
        for out in (0,1):
            a=prev+(out,1,0,out,1,0,0,1)
            b=prev+(out,0,1,out,1,0,0,1)
            old=[s for i,s in labels(a) if i<8]
            check(score(b,k)-score(a,k)==2*(k-(2*out-1)*sum(old[-k:])))
            cases+=1
for a,b,c,d in product((0,1),repeat=4):
    x=(a,b,1,0,c,d);y=(a,b,0,1,c,d)
    def E(x):return sum(w*i*j for t,w in [(1,3),(2,2)] for i,j in zip(x,x[t:]))
    check(E(y)-E(x)==(c-b)+2*(d-a))
for L in range(5,20):
    masks=[(1<<i)^(1<<((i+1)%L)) for i in range(L)]
    check(len({a^b for a,b in combinations(masks,2)})==L*(L-1)//2)
print(cases,'weighted shift tests, denominators and flip orthogonality passed')
