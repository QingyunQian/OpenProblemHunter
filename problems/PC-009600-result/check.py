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

from fractions import Fraction as Q
from itertools import permutations,product
def score(energies,d,e):
    rect=total=0
    for i,k,j,l in product(range(d),range(d),range(e),range(e)):
        if energies[i*e+j]-energies[k*e+j]!=energies[i*e+l]-energies[k*e+l]:continue
        total+=(1+(i==k))*(1+(j==l))
        rect+=int(i!=k and j!=l)
    den=d*(d+1)*e*(e+1)
    check(Q(total,den)==Q(2*(d+e),(d+1)*(e+1))+Q(rect,den))
    return Q(total,den)
for table in permutations((1,2,4,8,16,32)):check(score(table,2,3)==Q(5,6))
check(score((0,1,2,3,4,7),2,3)==Q(8,9))
check(score((0,1,2,4,7,3),2,3)==Q(5,6))
print('720 nonresonant pointer tables and two resonant-spectrum assignments checked')
