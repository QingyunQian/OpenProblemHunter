def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
from itertools import permutations
def score(a,b):
    e=len(a)
    # Independent check by pinching the two swapped pairs of energy indices
    keep=0
    for s in range(2):
        for t in range(2):
            for i in range(e):
                for j in range(e):
                    table=[a,b]
                    if table[s][i]+table[t][j]==table[t][i]+table[s][j]:
                        keep+=(1+int(s==t))*(1+int(i==j))
    return Q(keep,6*e*(e+1))
a,b,c=(0,1,2),(3,4,7),(4,7,3)
check(score(a,b)==Q(8,9) and score(a,c)==Q(5,6))
for p in permutations(a+b):
    gaps=[x-y for x,y in zip(p[:3],p[3:])]
    K=Q(3+sum(gaps.count(x) for x in gaps),12)
    check(score(p[:3],p[3:])==1-(1-K)/3)
print("720 tables checked, ratio",score(a,b)/score(a,c))
