if not __debug__:
    raise SystemExit("Enable assertions")
from fractions import Fraction as Q
from itertools import combinations
for D in map(Q,[1,2,3]):
 for gamma in (Q(1,3),Q(2),Q(7,3)):
    for p2 in range(1,11):
        mu=2*D*p2
        cov=1/(2*gamma)-1/(2*gamma+mu)
        assert cov==mu/(2*gamma*(2*gamma+mu))>0
        lhs=8*D**2*cov/(2*(2*D**2*3)**2)
        assert lhs==cov/(D**2*9)
for N in range(2,11):
    modes=set()
    for i,j in combinations(range(N),2):
        for p in (-2,-1,1,2):
            k=[0]*N;k[i]=p;k[j]=-p
            assert sum(x*x for x in k)==2*p*p
            modes.add(tuple(k))
    assert len(modes)==2*N*(N-1)
print("90 rational mode tests, pair supports for N=2..10")
