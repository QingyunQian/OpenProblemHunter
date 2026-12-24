def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product,combinations
from fractions import Fraction as F
for k in [3,4,5]:
    W=list(product([0,1],repeat=k))
    P=[[w for w in W if 0<w.count(0)<k and w[i]==w.count(0)%2] for i in range(k)]
    for i,S in enumerate(P):
        check(all(sum(w)-w[i]<=k-2 for w in S))
    for size in range(k-1):
        for I in combinations(range(k),size):
            for a in product([0,1],repeat=size):
                check(len({F(sum(tuple(w[i] for i in I)==a for w in S),len(S)) for S in P})==1)
    E=F(sum(map(sum,P[0])),len(P[0]))
    check((F(19,20)*E-F(k,10000)>k-2)==(k<=4))
    print(k,len(P[0]),E)
