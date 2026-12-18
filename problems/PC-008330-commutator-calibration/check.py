"""Finite exact checks. Python 3.12, standard library."""
from itertools import permutations, combinations, product
from math import factorial
from fractions import Fraction as Q


def exact_cue(d,t,p):
    # Direct constant term of |Vandermonde|^2 times |trace|^(2p).
    # Absorb one Vandermonde permutation by relabelling variables.
    mom = 0
    for I in product(range(d),repeat=p):
        inc = tuple(I.count(i) for i in range(d))
        for J in product(range(d),repeat=p):
            q = [i+t*(inc[i]-J.count(i)) for i in range(d)]
            if sorted(q)==list(range(d)):
                mom += (-1)**sum(a>b for a,b in combinations(q,2))
    return mom


for d in range(2,9):
    for t in range(1,d+2):
        assert exact_cue(d,t,1)==min(d,t)
    for t in range(1,d//2+1):
        a = exact_cue(d,t,1)
        b = exact_cue(d,t,2)
        assert b==2*t*t
        assert Q(2,d)*(Q(a,d*d)-Q(b,d**4))==Q(2*t,d**3)-Q(4*t*t,d**5)
    print("CUE moments",d)

# Direct real rank-one commutator matrices and local three-cell recovery.
cases = 0
for x in product(range(1,5),repeat=4):
    norm = sum(t*t for t in x)
    P = [[Q(a*b,norm) for b in x] for a in x]
    v = []
    for J in ({0},{1},{2,3}):
        sq = sum((P[i][j]*(int(j in J)-int(i in J)))**2
                 for i in range(4) for j in range(4))
        v.append(sq/2)
    a,b,c = v
    obs = (a+b-c)*(a+c-b)/(2*(b+c-a))
    assert obs == Q(x[0]**2,norm)**2
    cases += 1
print("branch inversions",cases)

# One flat-row realization on 4 levels with eigenphases 1,1,1,-1.
# Hadamard conjugation gives a real orthogonal reflection U.
U = [[Q(int(i==j))-Q(1,2) for j in range(4)] for i in range(4)]
for r in (1,2,3):
    P = [[sum(U[t][i]*U[t][j] for t in range(r))
          for j in range(4)] for i in range(4)]
    C = sum((P[i][j]*(int(j<r)-int(i<r)))**2
            for i in range(4) for j in range(4))/4
    q = sum(P[i][i] for i in range(r))/r
    h = sum(P[i][j]**2 for i in range(r) for j in range(r))/r
    assert C*4/(2*r)==q-h
print("compressed return checks 3")
