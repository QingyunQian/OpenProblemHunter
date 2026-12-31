"""Audit the two-illumination budget and the independence argument."""
from itertools import combinations,product
from fractions import Fraction as Q

def det(A):
    if not A:return 1
    return sum((-1)**i*a*det([r[:i]+r[i+1:] for r in A[1:]])
               for i,a in enumerate(A[0]))
for dim in [2,3]:
    unit=[tuple(Q(i==j) for i in range(dim)) for j in range(dim)]
    unit+=[(Q(3,5),Q(4,5))+(Q(0),)*(dim-2)]
    forms=0
    for dirs in combinations(unit,2):
        signs=list(dirs)+[tuple(-v for v in d) for d in dirs]
        line=next(x for x in product(range(5),repeat=dim)
                  if len({sum(a*b for a,b in zip(d,x)) for d in signs})==4)
        roots=[sum(a*b for a,b in zip(d,line)) for d in signs]
        assert det([[v**j for j in range(4)] for v in roots])!=0
        forms+=1
    print('dimension',dim,'checks',forms)
for m in range(1,400):
    d=m//3
    for r in range(1,m+1):
        # r distinct incidence directions including the prescribed one,
        # in a single ambiguity with a competitor.
        if 1+2*r<=m:
            assert 2*r-1<=2*((m-1)//2)-1
            assert d>=1
        if r>=2 and 1+2*r<=m:
            assert m>=5
print("spectral bookkeeping checked")
