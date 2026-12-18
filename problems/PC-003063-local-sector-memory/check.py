"""Independent finite-chain test by commutator projection over the rationals."""
from fractions import Fraction as F
from itertools import combinations
def require(x):
    if not x: raise ArithmeticError()
def mul(a,b):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*b)] for r in a]
for L in range(4,13):
    h=[[int(abs(i-j)==1) for i in range(L)] for j in range(L)]
    # The diagonal projection of an initially localized one-body density
    # onto the commutant is a polynomial in h. Use trace moments.
    p=[[[int(i==j) for i in range(L)] for j in range(L)]]
    for k in range(2*L-2): p.append(mul(p[-1],h))
    tr=[sum(m[i][i] for i in range(L)) for m in p]
    a=[list(map(F,tr[i:i+L]+[p[i][j][j] for j in range(L)])) for i in range(L)]
    for i in range(L):
        b=a[i][i]
        require(b)
        a[i]=[x/b for x in a[i]]
        for j in range(L):
            if i!=j: a[j]=[x-a[j][i]*y for x,y in zip(a[j],a[i])]
    for i in range(L):
        row=[sum(p[k][i][i]*a[k][L+j] for k in range(L)) for j in range(L)]
        require(sum(row)==1 and min(row)>=0 and max(row)<=F(2,L+1))
    for N in range(2,L+1,2):
        configs=set(combinations(range(L),N))
        reached={tuple(range(N))}
        todo=list(reached)
        while todo:
            x=todo.pop()
            for j in range(N):
                for s in (-1,1):
                    y=x[:j]+(x[j]+s,)+x[j+1:]
                    if y in configs and y not in reached:
                        reached.add(y)
                        todo.append(y)
        require(reached==configs)
print('L=4..12: all even filling graphs connected, all one-body averages obey bound')
