"""Exhaust the two rational duals and a primal equality example. Python 3."""
from fractions import Fraction as Q
from itertools import product, permutations, combinations

I = range(3)
cube = tuple(product((1, -1), repeat=3))
parity = lambda x: x[0]*x[1]*x[2]
tet = tuple(x for x in cube if parity(x) == 1)
neg = lambda a: tuple(-i for i in a)

def score(a,b,c):
    return (sum(b[i]*(c[i]-a[i]) for i in I)
            - 3*sum(a[i]*b[j]*c[k] for i,j,k in permutations(I)))

def penalty(a,b,c,case):
    if case == 0:
        return Q(2,9)*sum(b[i]*(-a[i]*c[i] +
                     sum(a[i]*c[j]-2*a[j]*c[i] for j in I if j!=i)) for i in I)
    x,y,z = a
    u,v,w = c
    return (b[0]*(-1+x*(v+w)+(y+z)*u)
            + b[1]*(2-x*v+y*w+z*v)
            + b[2]*(2-x*w+y*w+z*v))

def supports(index, largest):
    yield tet
    yield tuple(map(neg,tet))
    for k in range(1,5):
        for J in combinations(range(4),k):
            if k == 4 or ((index in J) == largest):
                yield tuple(v for j in J for v in (tet[j],neg(tet[j])))

def check(test):
    if not test:
        raise ArithmeticError("certificate failed")

check(tet[0]==(1,1,1) and tet[1]==(1,-1,-1))
for case in (0,1):
    upper = {(a,c):max(score(a,b,c)+penalty(a,b,c,case) for b in tet)
             for a in cube for c in cube}
    A = list(supports(0,True))
    C = list(supports(case,False))
    check(len(A)==len(C)==10)
    print("case",case,"   tripled score upper bounds")
    for X in A:
        row = [Q(sum(upper[a,c] for a in X for c in Y),len(X)*len(Y)) for Y in C]
        check(max(row)<=9)
        print(" ".join(map(str,row)))

# Independently evaluate every auxiliary correlator of the saturating model.
weights = {}
for a in tet:
    for c in tet:
        m = max(score(a,b,c) for b in tet)
        winners = [b for b in tet if score(a,b,c)==m]
        for b in winners:
            weights[a,b,c]=Q(1,16*len(winners))
check(sum(weights.values())==1)
check(sum(p*score(a,b,c) for (a,b,c),p in weights.items())==9)
def value(s,i):
    return s[i] if i>=0 else 1
count = 0
for i,j,k in product(range(-1,3),repeat=3):
    if i==j==k==-1: continue
    if (i==j>=0 and k==-1) or (j==k>=0 and i==-1): continue
    if min(i,j,k)>=0 and len({i,j,k})==3: continue
    check(sum(p*value(a,i)*value(b,j)*value(c,k) for (a,b,c),p in weights.items())==0)
    count += 1
check(count==51)
print("all",count,"auxiliary moments vanish, TGB = 3")
