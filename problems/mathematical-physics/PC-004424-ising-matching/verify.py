"""Exact Pauli arithmetic on a periodic honeycomb. Standard library only."""
from collections import defaultdict
from itertools import combinations

def add(*terms):
    out = defaultdict(int)
    for a, u in terms:
        for k,c in u.items():
            out[k] += a*c
    return {k:c for k,c in out.items() if c}

def mul(u,v):
    out = defaultdict(int)
    for (x,z), c in u.items():
        for (y,w), d in v.items():
            out[x^y,z^w] += (-1)**((z&y).bit_count() % 2)*c*d
    return {k:c for k,c in out.items() if c}

# All coefficients below are integers. Each bond is represented in X^x Z^z order.
def product(*seq):
    acc = {(0,0):1}
    for q in seq:
        acc = mul(acc,q)
    return acc

def trial(W,H):
    V = 2*W*H
    edges, ops = [], []
    def site(i,j):
        return 2*((i%W)*H+(j%H))
    for i in range(W):
        for j in range(H):
            for t,b in enumerate((site(i-1,j),site(i,j-1),site(i,j))):
                p = (1<<site(i,j)) | (1<<(b+1))
                edges.append(p)
                ops.append({((t!=2)*p,(t!=0)*p):[1,-2,3][t]})
    Q = [defaultdict(int) for _ in range(1+V//2)]
    def visit(begin,used,key,c,degree):
        Q[degree][key] += c
        x,z = key
        for k in range(begin,len(edges)):
            if not edges[k]&used:
                (y,w),d = next(iter(ops[k].items()))
                visit(k+1,used|edges[k],(x^y,z^w),c*d*(-1)**((z&y).bit_count()%2),degree+1)
    visit(0,0,(0,0),1,0)
    for A,B in combinations(Q,2):
        assert mul(A,B)==mul(B,A)
    H1 = Q[1]
    third = add((6,Q[3]),(-6,mul(Q[1],Q[2])),(2,product(H1,H1,H1)))
    ref = {}
    for i,A in enumerate(ops):
        adj = [j for j,b in enumerate(edges) if edges[i]&b]
        for j in adj:
            ref = add((1,ref),(2,product(ops[j],ops[j],A)))
        for j,k in combinations(adj,2):
            if not edges[j]&edges[k]:
                ref = add((1,ref),(2,product(ops[j],A,ops[k])))
    assert ref==third
    witness = add((1,mul(third,ops[0])),(-1,mul(ops[0],third)))
    assert max((x|z).bit_count() for x,z in witness)==5
    print("cells",W,H,"coefficient supports",list(map(len,Q)))
    print("third derivative support",len(third),"weight-5 commutator strings",
          sum((x|z).bit_count()==5 for x,z in witness))

trial(2,3)
