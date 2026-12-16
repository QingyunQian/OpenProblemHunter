# SPDX-License-Identifier: Apache-2.0
"""PC-1400 | Exact obstruction tests for planar commuting CSS projectors.

Use python3 -I verify.py --self-test, --example, or certificate.json.
UTF-8 JSON <= 1 MB. width x height rectangular open array, one spin per
site x+width*y. Each X or Z list contains distinct checks as sorted lists
of site indices, all positive-sign Pauli strings with unit energy for a
violation. Coordinates are zero based. range bounds the maximum pairwise
Chebyshev separation in each check. patch = [xmin,ymin,xmax,ymax], inclusive.
gap_bits is the LOG2 RATIO of reduced projector support dimensions,
local over global, and must be positive. distance and barrier are ordered
pairs [pure X,pure Z] of exact minima. No additional keys. Limits: side at
most 64, 4..256 sites, range 1..12, 1..256 checks of each type, weight
<=32, 100000 reached states per search. An exhausted limit is inconclusive.

This tests the local matching-support obstruction of Definition 1 of
Landon-Cardinal and Poulin, https://arxiv.org/pdf/1209.5750, for a
specified contractible patch A. The local generators are exactly the
terms touching A. Both groups are consistent since the positive X and Z
generators commute and every product can be ordered X then Z. Tracing
the equal-weight stabilizer sum over the exterior retains exactly the
subgroup supported in A. For each type its dimension is full rank minus
rank after deleting A. The local subgroup is nested in the global one.
The normalized reductions are flat on spaces of dimensions 2^(|A|-rank).
A strict rank loss is equivalent to unequal kernels on this patch.

For pure X errors e use the binary Z syndrome graph with an edge per
single-site flip (reverse the roles for Z). The vertex potential is the
number of violated projectors, including dependent checks. Lift one path
to each reached vertex to a physical error mask. Any other edge gives
a closed walk via its two endpoint paths, with total mask their XOR with
the edge. Every closed walk is the sum of these fundamental walks modulo
two, since endpoint paths cancel. Hence a logical walk forces a logical
fundamental walk. For length, BFS paths are shortest. For a length-L
walk its edge in position i has endpoint distances at most i-1 and L-i,
so each associated fundamental walk costs at most L. For peak potential,
flood vertices in increasing minimax cost, relaxing via max(cost,energy).
Both path bounds for an edge on a peak-B walk are then <=B. Testing
self-loops and parallel edges matters. The first logical collision is
decisive for the barrier. For length process all endpoints of radius
floor(L/2) or smaller after finding a length-L candidate, since shorter
walks cannot reach farther. The full logical word weight minimum equals
the minimum walk length by deleting repeated flips modulo two.

A mixed single-site Pauli walk ending in a nontrivial logical projects to
at least one nontrivial pure sector without increasing peak or length.
Minima over the two sectors thus give exact single-site Pauli barriers
and distances. The barrier only gives an upper bound for a broader error
model. No stability against arbitrary perturbations or size scaling follows.
"""
import sys, json
from copy import deepcopy

def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def integer(a, low, high):
    need(type(a) is int and low <= a <= high, "integer out of range")
    return a


def items(a, low, high):
    need(type(a) is list and low <= len(a) <= high, "list length")
    return a


def fields(d, keys):
    need(type(d) is dict and set(d) == set(keys.split()), "fields")


def rejects(examples):
    for i, d in enumerate(examples):
        try:
            verify(d)
        except ValueError as exc:
            print("reject", i+1, str(exc))
        else:
            raise RuntimeError("false acceptance " + str(i+1))
    print("rejections", len(examples))

from heapq import heappop, heappush


def basis(rows):
    b = {}
    for x in rows:
        r = reduce(x, b)
        if r:
            b[r.bit_length()-1] = r
    return b


def reduce(x, b):
    while x:
        j = x.bit_length() - 1
        if j not in b:
            break
        x ^= b[j]
    return x


def supported(rows, area):
    return len(basis(rows)) - len(basis(r & ~area for r in rows))


def optimum(stab, opp, n, peak):
    b = basis(stab)
    edges = [(sum(((r >> i) & 1) << j for j,r in enumerate(opp)), 1<<i)
             for i in range(n)]
    queue, seen, done = [(0,0)], {0:(0,0)}, set()
    best = None
    while queue:
        d, s = heappop(queue)
        if s in done:
            continue
        if not peak and best is not None and 2*d > best[0]:
            break
        done.add(s)
        e = seen[s][1]
        for change, p in edges:
            t = s ^ change
            if t in done:
                cost = d if peak else d + 1 + seen[t][0]
                if best is None or cost < best[0]:
                    mask = seen[t][1] ^ e ^ p
                    if reduce(mask,b):
                        witness = [i for i in range(n) if (mask >> i)&1]
                        best = cost, witness, len(done)
                        if peak:
                            return best
            else:
                c = max(d, t.bit_count()) if peak else d+1
                if t not in seen or c < seen[t][0]:
                    seen[t] = c, p ^ e
                    need(len(seen) <= 100000, "state limit")
                    heappush(queue, (c,t))
    need(best and len(best[1]) == best[0], "distance search")
    return best


def verify(a):
    fields(a, "width height range X Z patch gap_bits distance barrier")
    w,h = [integer(a[k],2,64) for k in ("width","height")]
    n = integer(w*h,4,256)
    r = integer(a["range"],1,12)
    rows = []
    for side in ("X","Z"):
        b = []
        for support in items(a[side],1,256):
            q = [integer(i,0,n-1) for i in items(support,1,32)]
            need(sorted(set(q)) == q, "support")
            for z in ([i%w for i in q], [i//w for i in q]):
                need(max(z)-min(z) <= r, "interaction range")
            b.append(sum(1<<i for i in q))
        need(len(set(b))==len(b),"duplicate check")
        rows.append(b)
    X,Z = rows
    need(all((x&z).bit_count()%2==0 for x in X for z in Z), "anticommuting checks")
    k = n - len(basis(X)) - len(basis(Z))
    need(k>0, "empty logical register")
    l,t,u,v = [integer(q,0,63) for q in items(a["patch"],4,4)]
    need(l<=u<w and t<=v<h, "patch")
    A = sum(1<<(x+y*w) for x in range(l,u+1) for y in range(t,v+1))
    g = sum(supported(b,A) for b in rows)
    h0 = sum(supported([x for x in b if x&A],A) for b in rows)
    need(g - h0 == integer(a["gap_bits"],1,n), "local kernel witness")
    result = dict(valid=True, k=k, patch_ranks=[g,h0], gap_bits=g-h0)
    for key, peak in [("distance",False),("barrier",True)]:
        desired = [integer(j,0,256) for j in items(a[key],2,2)]
        rec = [optimum(a,b,n,peak) for a,b in ((X,Z),(Z,X))]
        need(desired==[x[0] for x in rec],key)
        result[key] = desired
        result[key+"_logical_supports"] = [x[1] for x in rec]
    return result


def shor(L):
    x = [[(y*L+i)%(L*L) for i in range(2*L)] for y in range(L)]
    z = [[y*L+i, y*L+(i+1)%L] for y in range(L) for i in range(L)]
    for i in range(L):
        z[i] += z[i+L]
    return dict(width=L,height=L,X=list(map(sorted,x)),Z=list(map(sorted,z)),
                range=L-1,patch=[0,0,L-1,0],gap_bits=L-1,distance=[L,L],barrier=[2,2])


def example():
    # Rotated planar 25-site patch. Replace a check by its product with
    # the disjoint check two positions to its right. The group is unchanged.
    rows = [[], []]
    for y in range(-1,5):
        for x in range(-1,5):
            side = (x+y)%2
            if x in (-1,4) and side != 1:
                continue
            if y in (-1,4) and side != 0:
                continue
            support = [5*j+i for j in [y,y+1] for i in [x,x+1] if 0<=i<5 and 0<=j<5]
            rows[side].append(support)
    z = rows[1]
    i = z.index([11,12,16,17])
    z[i] = sorted(z[i] + z[z.index([13,14,18,19])])
    return dict(width=5,height=5,X=rows[0],Z=z,range=3,patch=[1,2,2,3],
                gap_bits=1,distance=[5,5],barrier=[1,1])


def test():
    print("rotated", verify(example()))
    for L in (3,4,5,6):
        d = shor(L)
        print(L, verify(d))
    a = shor(4)
    q = deepcopy(a)
    q["Z"][:4] = [x[:2] for x in q["Z"][:4]]
    forbidden = deepcopy(a)
    forbidden["X"][0].pop()
    rejects([q, forbidden, dict(a,patch=[0,1,3,1]), dict(a,gap_bits=2),
             dict(a,distance=[4,5]),dict(a,distance=[3,4]),dict(a,barrier=[1,2]),
             dict(a,barrier=[2,3]),dict(a,range=2),dict(a,gap_bits=True),
             dict(a,X=a["X"]*2),dict(a,Z=[[0,0]]),dict(a,Z=[[16]]),{}])

def unique(pairs):
    d = dict(pairs)
    need(len(d) == len(pairs), "repeated key")
    return d


def read(path):
    with open(path, "rb") as f:
        raw = f.read(1000001)
    need(len(raw) <= 1000000, "input exceeds one megabyte")
    return json.loads(raw.decode("utf8"), object_pairs_hook=unique)


if __name__ == "__main__":
    try:
        need(len(sys.argv) == 2, "pass --self-test, --example or JSON file")
        path = sys.argv[1]
        if path == "--self-test":
            test()
        elif path == "--example":
            print(json.dumps(example()))
        else:
            print(json.dumps(verify(read(path))))
    except (ValueError, OSError, TypeError, KeyError, RecursionError, OverflowError) as e:
        print(json.dumps(dict(valid=False, reason=str(e)[:120])))
        sys.exit(1)
