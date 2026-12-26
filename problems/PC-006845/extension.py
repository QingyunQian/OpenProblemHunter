"""Five-input tally using a generating subset of the tight vertices."""
import verify as v
from itertools import product
from math import prod

def localcheck(s,ls):
    eqs=[]
    nt=0
    for j,b in enumerate(v.B):
        if s[j]:continue
        choices=[[i for i,l in enumerate(g) if not l[j]] for g in ls]
        nt+=prod(map(len,choices))
        ref=[c[0] for c in choices]
        for i,c in enumerate(choices):
            for z in c if not i else c[1:]:
                u=ref.copy()
                u[i]=z
                eqs.append((1,)+b+tuple(int(x==k)*t for x in u for k in range(1,v.A) for t in (1,)+b))
    return v.rank(eqs),nt

v.M=5
v.check=localcheck
v.main()
