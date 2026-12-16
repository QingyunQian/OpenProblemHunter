# SPDX-License-Identifier: Apache-2.0
"""PC-1734 | Single-round CSS syndrome extraction on a grid.

This standalone verifier checks single-round converse certificates for
trace-preserving implementations, with no conditioning on success.
It does not verify a fault-tolerant layout, decoder, repeated-round
behavior, noise threshold or placement-independent family bound.

Prior results. Chia-Tung Chu, The Intrinsic Cost of Quantum Syndrome
Extraction (arXiv:2609.39705v2, 5 October 2026),
https://arxiv.org/abs/2609.39705v2, gives the intrinsic cut cost and
F_2 rank formula (Section 3.1, Lemma 3.2), the flat Bell-probe projector
spectrum (Lemma 3.4), gate and shared Bell-pair accounting (Remark 3.6,
Theorem 3.8), and the approximate single-cut bound (Corollary 3.9).
Chu also gives the common syndrome-conditioned projector test E for
half-diamond distance (Appendix A.4, Eqs. (A.30), (A.33)-(A.35)) and
exact weighted-cut dual vertex-pricing certificates with exact arithmetic
and F_2 elimination (Appendix F.1, Proposition F.1).

Without prepaid Bell pairs, exact_depth_lower specializes Chu's
Proposition F.1 to positive CSS checks and a 2D grid with optional
fixed links, with capacity absorbed into vertex prices. The contribution
here combines Chu's weighted pricing and cut-independent E with prepaid
Bell pairs via a branch-dependent deficit to verify an approximate
multi-cut half-diamond lower bound.

Use python3 -I verify.py --self-test, --example, or certificate.json.
UTF-8 JSON <= 1 MB, exactly these fields.
width, height: full rectangular nearest-neighbor chip with side lengths
2..128 and N<=4096. Site index x+width*y. data: sorted subset of sites.
X, Z: lists of positive CSS checks as sorted nonempty lists of data sites.
The check supports, not their ranks, are given. Independent and redundant
generators are both allowed. Each type has <=1024 checks. The code must
encode at least one qubit. Measurements must be nondestructive on arbitrary
inputs and output the complete labelled syndrome with data at its original
sites. k, weight and degree are computed rather than assumed.
links: <=64 extra fixed pairs [i,j] (i<j). capacity: 2 for general two-qubit
gates, or 1 for gates with a Kraus expansion of operator Schmidt
rank at most two PER KRAUS OPERATOR (including CNOT and CZ). More precisely,
at capacity 1 each gate has a Kraus representation in which every Kraus
operator is a sum of at most two products. At capacity 2 four products are
allowed. Each of the depth many layers is a matching of the allowed links.
Free operations within a site and global classical communication are allowed,
including adaptive scheduling. No extra entanglement or cross-site quantum
communication except prepaid Bell pairs given as [i,j] (i<j) in pairs.
There may be up to 4096 pairs, including duplicates. Additional local
workspace is free. The model includes arbitrary idle single-site noise.
cuts: list of 1..256 [positive integer weight, sorted nonempty proper
subset of chip sites]. dual: N nonnegative integer endpoint prices.
depth: tested layer budget in 0..10^6. gap: claimed strictly positive
integer log2 overlap deficit. failure is the numerator of the claimed
half-diamond error lower bound over 2^gap, restricted to
exactly 2^gap-1. All weights <=10^6, prices <=10^12, gap<=1024.
No extrapolation to a threshold or to a complete memory construction.

Proof. Feed the channel a Bell pair at each data site with an inert
reference at the same site. For each feasible syndrome the ideal branch
is the normalized vectorization of its projector. Expand the projector
over the stabilizer S with its syndrome signs. For cut A, let a,b be
the dimensions of subgroups supported on either side. Group the sum
by cosets of their direct product. Each coset gives a product vector:
multiply a representative on each side by the two signed local subgroup
sums. Different cosets have disjoint Pauli supports on BOTH sides, as
a common restriction modulo the local subgroup would identify the
cosets. All vectors have equal norm. The normalized ideal branch thus
has uniform Schmidt coefficients of rank 2^chi, chi=dim(S)-a-b.
Equivalently chi=rank(S restricted to A)+rank(S restricted to B)-dim(S).
This is Chu's rank formula, Lemma 3.2.

A branch starts with Schmidt rank 2^e across a cut with e prepaid pairs.
It grows by at most 2^capacity per crossing, by distributing the product
expansion over a Schmidt decomposition. Refine all local randomness,
discarded environments and final local junk into pure branches by local
Kraus indices and product-basis measurements. On any branch, the weighted
crossing cost summed over cuts in one layer is at most sum(dual), since
the two endpoint prices cover the weighted cost of every edge and edges
in one layer are disjoint. For each branch the weighted sum of deficits
chi-e-capacity*crossings is at least net_demand-depth*layer_budget.
Some cut has deficit at least the ceiling of this lower bound divided
by the sum of cut weights, because deficits are integers. If this
is >=gap, that branch has squared overlap <=2^(-gap) with its ideal
syndrome target, by projecting onto its local Schmidt support. Impossible
labels have overlap zero. Even if the deficient cut depends on the branch,
the same projector E from Chu tests the label and its prescribed target vector
on each branch. The ideal probability is one, the actual probability
<=2^(-gap). This lower-bounds half the diamond norm error by 1-2^(-gap).

Control family. On a 2m by 2m chip take one [[4,2,2]] block at each
quadrant-relative position. Each axial cut j splits m min(j,2m-j)
blocks with chi=2 per split. Giving all 4m-2 cuts unit weight gives
total demand 4m^3. No pairs are prepaid. Each site has price one.
For b fixed long links, add 8m per link at one endpoint to cover all
such crossings even with capacity two. Thus exact depth is at least
ceil(4m^3 / (4m^2 + 8bm)). Without extra links, depth m-1 incurs error
at least 1-2^(-(m+1)) for m>=2. This example has constant distance.
It illustrates the converse for a deliberately dispersed layout.

Problem context: https://arxiv.org/abs/2210.15844
https://arxiv.org/abs/2404.17676
https://github.com/OpenRSI-Foundation/physics-commons/issues/372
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


def rank(rows):
    b = {}
    for r in rows:
        while r:
            j = r.bit_length()
            if j not in b:
                b[j] = r
                break
            r ^= b[j]
    return len(b)


def verify(d):
    fields(d,"width height data X Z links pairs capacity cuts dual depth gap failure")
    w,h = (integer(d[k],2,128) for k in ("width","height"))
    n = integer(w*h,4,4096)
    def mask(a, high=n):
        sites = [integer(i,0,n-1) for i in items(a,1,high)]
        need(sites == sorted(set(sites)), "unsorted or repeated sites")
        return sum(1<<i for i in sites)
    def pair(p):
        i,j = [integer(x,0,n-1) for x in items(p,2,2)]
        need(i<j, "pair order")
        return i,j
    data = mask(d["data"])
    X,Z = ([mask(s) for s in items(d[k],0,1024)] for k in ("X","Z"))
    need(all(q&~data==0 for q in X+Z), "check outside data")
    need(all((x&z).bit_count()%2==0 for x in X for z in Z), "anticommuting")
    total = rank(X) + rank(Z)
    k = data.bit_count()-total
    need(k>0 and total>0,"logical size")
    weight = max(v.bit_count() for v in X+Z)
    degree = max(sum((v>>i)&1 for v in X+Z) for i in range(n))
    C = [(integer(a[0],1,10**6),mask(a[1],n-1))
         for a in items(d["cuts"],1,256) if items(a,2,2)]
    pairs = [pair(p) for p in items(d["pairs"],0,4096)]
    def crosses(ij,m):
        i,j = ij
        return ((m>>i)^(m>>j))&1
    links = [pair(x) for x in items(d["links"],0,64)]
    edges = {(i,i+1) for i in range(n) if i%w<w-1}
    edges.update((i,i+w) for i in range(n-w))
    need(len(set(links)-edges)==len(links), "repeated link")
    edges.update(links)
    c = integer(d["capacity"],1,2)
    y = [integer(x,0,10**12) for x in items(d["dual"],n,n)]
    for i,j in edges:
        need(y[i]+y[j] >= c*sum(u for u,m in C if crosses((i,j),m)),
             "underpriced link")
    chi = []
    bell = []
    for _,m in C:
        chi.append(sum(rank(q&s for q in rows) for s in (m,~m)
                       for rows in (X,Z))-total)
        bell.append(sum(crosses(e,m) for e in pairs))
    load = sum(u*(x-e) for (u,_),x,e in zip(C,chi,bell))
    budget = sum(y)
    price = sum(u for u,_ in C)
    depth = integer(d["depth"],0,10**6)
    gap = integer(d["gap"],1,1024)
    need(budget>0 and (load-depth*budget+price-1)//price >= gap,
         "insufficient deficit")
    denominator = 1<<gap
    need(integer(d["failure"],1,denominator-1)==denominator-1, "failure numerator")
    return dict(valid=True,k=k,max_weight=weight,max_degree=degree,
                chi=chi,prepaid=bell,net_demand=load,layer_budget=budget,
                exact_depth_lower=(load+budget-1)//budget,depth=depth,
                half_diamond_lower=[denominator-1,denominator])


def example(m=6):
    # Default: 36 blocks of [[4,2,2]], each spread across four quadrants.
    w = 2*m
    checks = [[i,i+m,i+m*w,i+m*w+m] for i in range(m*w) if i%w<m]
    cuts = [[1,[j for j in range(w*w) if (j%w if axis else j//w)<r]]
            for axis in range(2) for r in range(1,w)]
    return dict(width=w,height=w,data=list(range(w*w)),X=checks,Z=checks,
                cuts=cuts,capacity=2,dual=[1]*(w*w),links=[],pairs=[],
                depth=m-1,gap=m+1,failure=(1<<(m+1))-1)


def test():
    for m in (2,3,4,5,7,10,16):
        r = verify(example(m))
        need(r['net_demand']==4*m**3 and r['exact_depth_lower']==m, "grid family")
    print("7 more grid sizes passed")
    a = example()
    b = dict(a,links=[[0,143]],dual=[43]+[1]*143,depth=4,gap=6,failure=63)
    c = dict(a,pairs=[[0,143]],gap=6,failure=63)
    t = dict(a,capacity=1,depth=11,dual=[i%12%2 ^ (i//12%2) for i in range(144)],
             gap=4,failure=15)
    r = dict(a,X=a["X"]*2,Z=a["Z"]*2)
    for item,limit in [(a,6),(b,5),(c,6),(t,12),(r,6)]:
        v = verify(item)
        print(v)
        need(v["exact_depth_lower"]==limit and v["k"]==72,"fixture")
    need(verify(a)["chi"] == [12*min(j,12-j) for j in range(1,12)]*2,"cut ranks")
    rejects([dict(a,depth=6),dict(a,gap=8,failure=255),dict(a,pairs=[[0,143]]),
             dict(a,dual=[0]+[1]*143),dict(a,links=[[0,143]]),
             dict(a,links=[[0,1]]),dict(a,capacity=True),
             dict(a,cuts=[[2,[2,2]]]),dict(a,data=list(range(143))),
             dict(a,failure=126),dict(a,X=[[0]]),dict(a,pairs=[[0,144]]),{}])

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
