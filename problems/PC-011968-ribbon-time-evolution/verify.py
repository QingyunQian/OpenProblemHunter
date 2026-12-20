if not __debug__:
    raise SystemExit("Enable assertions")
from fractions import Fraction as F
from math import exp
S=[[1,1,2,3,3,2,2,2],[1,1,2,-3,-3,2,2,2],[2,2,4,0,0,-2,-2,-2],
   [3,-3,0,3,-3,0,0,0],[3,-3,0,-3,3,0,0,0],
   [2,2,-2,0,0,4,-2,-2],[2,2,-2,0,0,-2,4,-2],[2,2,-2,0,0,-2,-2,4]]
R=range(8)
def cen(X):return {a for a in R if all(S[a][b]==S[0][a]*S[0][b] for b in X)}
def fusion(a,b,c):
    return sum(F(S[a][j]*S[b][j]*S[c][j],36*S[0][j])for j in R)
for a in R:
    for b in R:
        assert sum(i*j for i,j in zip(S[a],S[b]))==36*(a==b)
        f=[fusion(a,b,c)for c in R]
        assert all(x>=0 and x.denominator==1 for x in f)
        assert sum(x*d for x,d in zip(f,S[0]))==S[0][a]*S[0][b]
for D in [{0,1},{0,1,2}]:
    C=cen(D)
    assert cen(C)==D
    word=lambda a:''.join('ABCDEFGH'[i] for i in sorted(a))
    assert all(not fusion(a,b,c) for a in C for b in C for c in set(R)-C)
    print(word(D),word(C),word(D&C))
    for a in C:
        print(word([a]),'x C =',word(c for c in C if fusion(a,2,c)))
# Mixed-state toric code cut with k independent Poisson toggles.
for k in (1,3,8):
    for t in (.2,1.):
        p=(1-exp(-2*t))/2
        mean=sum((-1)**x.bit_count()*p**x.bit_count()*(1-p)**(k-x.bit_count())for x in range(2**k))
        assert abs(mean-exp(-2*t*k))<1.e-12
print('6 parity-channel tests')
