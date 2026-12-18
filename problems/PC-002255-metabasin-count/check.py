from fractions import Fraction as F
from itertools import combinations
P=[[F(999 if i//2==j//2 else 1,2000) for j in range(4)] for i in range(4)]
def test(G):
    rows=[]
    for i in G:
        a=[P[i][j] for j in G]
        rows.append([x/sum(a) for x in a])
        for _ in range(19):
            a=[sum(x*P[l][j] for x,l in zip(a,G)) for j in G]
        if sum(a)<F(95,100):return False
    return max(sum(abs(x-y) for x,y in zip(a,b))/2 for a in rows for b in rows)<=F(1,10)
passed=[G for k in range(1,5) for G in combinations(range(4),k) if test(G)]
if passed!=[(0,1),(2,3)]:raise ArithmeticError
C=F(6,10)**2+F(3,10)**2
u=F(1,10)
truth=1/(C+2*(u/2)**2)
if not 1/(C+u*u)<truth<1/C:raise ArithmeticError
print(passed,1/(C+u*u),truth,1/C)
