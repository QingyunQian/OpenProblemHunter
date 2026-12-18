"""Check exact word ranks independently from the return-set theorem."""
from fractions import Fraction as Q
from itertools import product,permutations
from math import gcd,prod


def basis(rows):
    piv = {}
    for x in rows:
        x = list(map(Q,x))
        for i in range(len(x)):
            c = x[i]
            if not c:
                continue
            if i not in piv:
                piv[i] = [z/c for z in x]
                break
            x = [a-c*b for a,b in zip(x,piv[i])]
    return list(piv.values())


def first(d,T):
    # Matrix word spans by right multiplication and rational reduction.
    a = [int(i==j+1) for i,j in product(range(d),repeat=2)]
    b = [int(i==0 and j+1 in T) for i,j in product(range(d),repeat=2)]
    rows = [a,b]
    for ell in range(1,d*d-d+2):
        rows = basis(rows)
        if len(rows)==d*d:
            return ell
        nxt = []
        for x in rows:
            nxt.append([x[i*d+j+1] if j+1<d else 0
                        for i,j in product(range(d),repeat=2)])
            nxt.append([x[i*d]*int(j+1 in T)
                        for i,j in product(range(d),repeat=2)])
        rows = nxt
    return None


for d in range(2,7):
    high = []
    for mask in range(1<<(d-1)):
        T = [i+1 for i in range(d-1) if mask>>i&1]+[d]
        obs = first(d,T)
        if gcd(*T)>1:
            assert obs is None
            continue
        reach = {0}
        for u in range(1,d*d+1):
            if any(u-j in reach for j in T):
                reach.add(u)
        c = max(set(range(-1,d*d+1))-reach)+1
        assert obs==2*d-1+c
        if obs==d*d-d+1:
            high.append(T)
    assert high==[[d-1,d]]
    print("dimension",d,"return sets",1<<(d-1),"maximizers",high)

# Verify determinant realignment with independent 2x2 tuples.
def det(A):
    return sum((-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
               *prod(A[i][p[i]] for i in range(4)) for p in permutations(range(4)))


def mul(a,b,n):
    return [sum(a[i*n+k]*b[k*n+j] for k in range(n))
            for i,j in product(range(n),repeat=2)]


X = [[1,0,2,3],[2,-1,0,1]]
Y = [[2,1,0,3],[0,2,1,-2]]
M = [sum(x[2*a+b]*y[2*c+d] for x,y in zip(X,Y))
     for a,c,b,d in product(range(2),repeat=4)]
P = M
words = list(zip(X,Y))
for j in range(1,5):
    A = [[P[4*(2*a+c)+2*b+d] for c,d in product(range(2),repeat=2)]
         for a,b in product(range(2),repeat=2)]
    B = [[sum(x[i]*y[k] for x,y in words) for k in range(4)] for i in range(4)]
    assert A==B
    print("length",j,"mixed determinant",det(A))
    words = [(mul(x,u,2),mul(y,v,2)) for x,y in words for u,v in zip(X,Y)]
    P = mul(P,M,4)

# Independent modular column rank by full word enumeration for D=2,3.
for d in (2,3):
    pair = [[int(i==j+1) for i,j in product(range(d),repeat=2)],
            [int(i==0 and j>=d-2) for i,j in product(range(d),repeat=2)]]
    words = pair
    for ell in range(1,d*d-d+2):
        rows = [list(row) for row in zip(*words)]
        r = 0
        for k in range(len(words)):
            j = next((z for z in range(r,d*d) if rows[z][k]%101),None)
            if j is None:
                continue
            rows[r],rows[j] = rows[j],rows[r]
            for l in range(r+1,d*d):
                c = rows[l][k]*pow(rows[r][k],-1,101)%101
                rows[l] = [(a-c*b)%101 for a,b in zip(rows[l],rows[r])]
            r += 1
        assert (r==d*d)==(ell==d*d-d+1)
        words = [mul(x,y,d) for x in words for y in pair]
    print("full words mod 101, first length",d,ell)
