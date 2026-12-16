"""Exact identities for the three sign-pair families, with Laurent polynomials over Z."""
from collections import Counter
from itertools import combinations, permutations

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

N = range(8)
zero = (0, 0, 0, 0, 0)
x, y, a, b, c = (tuple(int(i == j) for j in range(5)) for i in range(5))


def add(u, v):
    return tuple(i+j for i, j in zip(u, v))


def sub(u, v):
    return tuple(i-j for i, j in zip(u, v))


def clean(p):
    return {key: value for key, value in p.items() if value}


def minor(V, triple):
    p = Counter()
    for seq in permutations(triple):
        parity = sum(i > j for i, j in combinations(seq, 2)) % 2
        sign, exp = (-1)**parity, zero
        for i, j in zip(triple, seq):
            s, e = V[i][j]
            sign *= s
            exp = add(exp, e)
        p[exp] += sign
    return clean(p)


def square_diff(p, q):
    diff = Counter(p)
    diff.subtract(q)
    res = Counter()
    for u, m in diff.items():
        for v, n in diff.items():
            res[sub(u, v)] += m*n
    return clean(res)


def stats(triples, Q):
    r = {i: triples[tuple(j for j in Q if i != j)] for i in Q}
    d = {pair: square_diff(r[pair[0]], r[pair[1]]) for pair in combinations(Q, 2)}
    energy = Counter()
    for h in d.values():
        energy.update(h)
    match = []
    for j in Q[1:]:
        p = (Q[0], j)
        q = tuple(i for i in Q if i not in p)
        if d[p] == d[q]:
            match.append((p, q))
    return match, clean(energy)


def code(pair):
    return "".join(map(str, pair))



def family(mode):
    char = [[1,1,-1,-1], [1,-1,1,-1], [1,-1,-1,1]]
    V = [[(1, zero)]*8, [(1, zero)]*4+[(-1, zero)]*4]
    for i in range(3 if mode<2 else 0):
        for e in (1, -1):
            row = []
            for j in range(8):
                p, q = char[i][j%4], char[(i+1)%3][j%4]
                v = [0]*5
                v[3] = int(j >= 4)
                if mode == 0:
                    sign = p if e == 1 else q
                    if j >= 4:
                        sign *= e
                    v[i] = p*q*(1 if j < 4 else -1)
                else:
                    sign = p if j < 4 else e*q
                    v[0] = e*p*q
                row.append((sign,tuple(v)))
            V.append(row)
    if mode == 2:
        for i in (0,1):
            for k in range(3):
                row=[]
                for j in range(8):
                    p,q,r=(char[(i+l)%3][j%4] for l in range(3))
                    v=[0]*5
                    v[3]=int(j>=4)
                    if k<2:
                        v[i]=p*q
                    sign=(p,q,r)[k]*((-1)**i if j>=4 else 1)
                    row.append((sign,tuple(v)))
                V.append(row)
    order = [(0,2,4,3,6,1,5,7), (0,2,3,4,1,7,5,6), (0,1,2,5,3,7,4,6)][mode]
    out = []
    for i,k in enumerate(order):
        s,v=V[k][i]
        out.append([(s*t,sub(w,v)) for t,w in V[k]])
    return out

for mode in (0,1,2):
    V = family(mode)
    coeff = {T:minor(V,T) for T in combinations(N,3)}
    covered=set()
    for T in combinations(N,4):
        if 0 not in T:continue
        R=tuple(i for i in N if i not in T)
        u,e=stats(coeff,T)
        v,f=stats(coeff,R)
        if u and v or e==f:
            print(mode,code(T),code(R), 'two zeros' if u and v else 'equal energy')
            covered.update(combinations(T,3))
            covered.update(combinations(R,3))
    print('Triples covered',len(covered))
    assert len(covered)==56
