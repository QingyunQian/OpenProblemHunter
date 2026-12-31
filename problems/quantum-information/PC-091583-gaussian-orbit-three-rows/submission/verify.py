"""Independent checks of phase ordering and the antilinear cyclic span."""
from itertools import combinations_with_replacement
from math import isqrt


def prime(n):
    return n >= 2 and all(n % r for r in range(2,isqrt(n)+1))


def field(J):
    # Evaluate a primitive (8J)-th root as g. Sqrt(2) is g^J + g^(-J).
    n = 8*J
    p = n+1
    while not prime(p):
        p += n
    div = [d for d in range(2,n+1) if n % d == 0 and prime(d)]
    for a in range(2,p):
        g = pow(a,(p-1)//n,p)
        if all(pow(g,n//d,p)!=1 for d in div):
            assert pow(g,n,p) == 1
            s = (pow(g,J,p)+pow(g,7*J,p))%p
            assert s*s % p == 2
            return p,pow(g,8,p),s
    raise AssertionError


def rank(rows,p):
    m = len(rows[0])
    r = 0
    for j in range(m):
        k = next((i for i in range(r,len(rows)) if rows[i][j]%p),None)
        if k is None:
            continue
        rows[k],rows[r] = rows[r],rows[k]
        a = pow(rows[r][j],p-2,p)
        for i in range(r+1,len(rows)):
            z = rows[i][j]*a % p
            rows[i] = [(x-z*y)%p for x,y in zip(rows[i],rows[r])]
        r += 1
    return r


def check(m):
    labels = []
    for k in range(3):
        for w in combinations_with_replacement(range(m),k):
            labels.append(tuple(w.count(i) for i in range(m)))
    index = {w:j for j,w in enumerate(sorted(labels))}
    J = len(labels)
    p,z,s = field(J)
    E = [[int(k==m-i-1) for k in range(m)] for i in range(m)]
    linear = [index[tuple(e)] for e in E]
    deg = []
    for i,e in enumerate(E):
        row = []
        for j,f in enumerate(E):
            a = index[tuple(x+y for x,y in zip(e,f))]-linear[i]-linear[j]
            k = min(i,j)
            assert a == -k*(k+1)//2
            row.append(a)
        deg.append(row)
    mats = [[[pow(z,(sgn*deg[i][j])%J,p)*(s if i==j else 1)%p
              for j in range(m)] for i in range(m)] for sgn in (1,-1)]
    # Keep evaluations at zeta and its conjugate in separate slots.
    pair = [[1]*m,[1]*m]
    rows = []
    for _ in range(m):
        rows.append(pair[0])
        pair = [[sum(a*b for a,b in zip(row,pair[1-i]))%p
                 for row in mat] for i,mat in enumerate(mats)]
    assert rank(rows,p) == m, m
    print("m",m,"J",J,"field characteristic",p,"rank",m)


if __name__ == "__main__":
    for m in range(1,33):
        check(m)
    print("PASS")
