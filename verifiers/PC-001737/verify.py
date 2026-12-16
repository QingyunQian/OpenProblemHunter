# SPDX-License-Identifier: Apache-2.0
"""PC-1737 | Exact finite spacetime distance with repeated noisy CSS readout.

Use python3 -I verify.py --self-test, --example or certificate.json.
UTF-8 JSON <=1MB with exactly these keys. data is the data qubit count
n in 2..20. X,Z are each 1..9 CSS generator supports (sorted nonempty
lists in 0..n-1). All signs are positive. The data encode k>0 qubits.
Ancillas are numbered consecutively after data, first the X list in
order, then Z. layers consists of 1..80 CNOT matchings as lists of
[control,target] pairs. Rounds (key rounds) in 1..10^9 are identical.
Each round has one additional simultaneous layer of ancilla preparation
(X checks +, Z checks 0) and one of their measurement in those bases,
including data idles. All-to-all connectivity, no free routing inside
layers, no feedback. Distance (key distance) and multiplicity are exact
ordered pairs, first pure X then pure Z. Each count <=2^2048. The state
dimension cap is n-rank(same type generators)<=7. A one-round table
work limit is 12 million state-option pairs per sector.

Boundary convention: encoded input without error, full time history
of check outcomes, then an IDEAL noiseless terminal syndrome (a boundary
condition outside the resource count). This is a memory identity gadget.
Every location may suffer a post-location Pauli. A two-qubit CNOT fault
costs one even if it affects both outputs. Idles count, prep and readout
have a single possible flip each. In a pure sector, each CNOT has three
alternatives, each idle one, and a preparation or readout flip exists
only in the basis sensitive to the sector. Counts distinguish physical
locations AND alternatives, and count pure sectors only.

Distance means minimum number of faulty locations with every detector
zero and a nontrivial final logical. A mixed Pauli pattern separates
under CSS propagation, so the full distance is the smaller pure distance.
All combinations of at most t faults are distinguishable up to logical
equivalence exactly when 2t < distance. Indeed equal reports and terminal
syndrome with differing logical actions give a nontrivial silent product.
Conversely split such a product between two histories. Pauli-frame
recovery can use exhaustive lookup in this criterion. No efficient
decoder, universal gate gadget or asymptotic threshold is claimed.

Validation. Binary propagation on every reachable ideal input (data x,
X ancillas u, Z ancillas zero) must produce (x + A u, u, B x), where
columns of A are X checks and rows of B are Z checks. CNOTs have no
basis phases. With BA=0 this measures the indicated commuting checks:
the Z register records the Z syndrome and measuring the plus controls
in X projects onto the X eigenspaces by Fourier summation. On the code
with a definite Pauli error the outcomes are deterministic. The data
are unchanged by this ideal extraction, so the binary initial error
contributes unchanged at output together with its ordinary syndrome.

For one pure type, quotient data errors by its stabilizers. Starting
from the data coset columns and the sensitive measurement flags, pull
the columns back through the CNOTs. X on a control propagates to the
target and Z on a target to the control. This tabulates each possible
fault contribution as (output coset increment, raw report flip).
At each location keep the best cost and number attaining it for every
XOR sum, using the previous table for all alternatives. A zero column
cannot occur in a cheapest fault set. Every sum is reachable via the
last data idles and readout flips. From state i to j a silent round
requires (i xor j, syndrome(i)). Multiply these transition tables by
adding costs and multiplying counts along paths, minimizing and adding
tied counts across disjoint intermediate states. Binary powering counts
all histories exactly because each pattern has a unique boundary state
at each round. Any transition over a positive number of rounds costs
at most n+9 by correcting during the first round and using a final
data error, using the combined delta if there is just one round.
Thus the unreachable sentinel 999 is safe. Finish on a nonzero coset
of zero syndrome. Redundant checks remain distinct measurements.

Context: https://arxiv.org/abs/2210.15844 and https://arxiv.org/abs/2609.39758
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


def validate(d):
    fields(d,"data X Z layers rounds distance multiplicity")
    n = integer(d['data'],2,20)
    X,Z = (items(d[key],1,9) for key in ("X","Z"))
    N = n+len(X)+len(Z)
    sets = []
    q = [1<<i for i in range(n+len(X))] + [0]*len(Z)
    expected = q.copy()
    for typ, rows in enumerate((X,Z)):
        block = []
        a = n+(len(X) if typ else 0)
        for j,row in enumerate(rows):
            indices = [integer(i,0,n-1) for i in items(row,1,n)]
            need(indices == sorted(set(indices)), "support")
            mask = sum(1<<i for i in indices)
            block.append(mask)
            if typ:
                expected[a+j] = mask
            else:
                for i in indices:
                    expected[i] ^= 1<<(n+j)
        sets.append(block)
    need(all((x&z).bit_count()%2==0 for x in sets[0] for z in sets[1]),"noncommutation")
    layers = items(d['layers'],1,80)
    for layer in layers:
        used = set()
        for pair in items(layer,0,N//2):
            i,j = [integer(i,0,N-1) for i in items(pair,2,2)]
            need(i!=j and not used.intersection((i,j)), "not a matching")
            used.update([i,j])
            q[j] ^= q[i]
    need(q==expected, "ideal extraction mismatch")
    rounds = integer(d['rounds'],1,10**9)
    return n,N,sets,layers,rounds


def echelon(G):
    b = {}
    for r in G:
        for j in sorted(b,reverse=True):
            if r>>j&1:
                r ^= b[j]
        if r:
            b[r.bit_length()-1] = r
    return b


def product(A,B):
    n = len(B)
    ans = [[(999,0)]*n for _ in A]
    for i,row in enumerate(A):
        dst = ans[i]
        for k,(x,y) in enumerate(row):
            for j,(v,w) in enumerate(B[k]):
                cur,num = dst[j]
                if x+v < cur:
                    dst[j] = (x+v, y*w)
                elif x+v == cur:
                    dst[j] = (cur,num + y*w)
    return ans


def solve(n,N,G,layers,rounds,typ):
    # Canonical representatives for errors modulo same-type stabilizers
    b = echelon(G[typ])
    free = [i for i in range(n) if i not in b]
    need(len(free)<=7,"quotient dimension cap")
    def project(r):
        for j in sorted(b,reverse=True):
            if r>>j&1:
                r ^= b[j]
        return sum(((r>>j)&1)<<i for i,j in enumerate(free))
    H = G[1-typ]
    R = 1<<len(free)
    m = len(H)
    start = n+(len(G[0]) if typ==0 else 0)
    def report(u):
        raw = sum(((u>>j)&1)<<r for j,r in enumerate(free))
        return sum(((raw&z).bit_count()%2)<<j for j,z in enumerate(H))
    # Column j maps an error at physical wire j to the data and report mask.
    r = [project(1<<i) for i in range(n)] + [0]*(N-n)
    r[start:start+m] = [R<<j for j in range(m)]
    sites = [[r[i]] for i in range(N) if r[i]]
    for layer in reversed(layers):
        used = set()
        for i,j in layer:
            used.update([i,j])
            sites.append([r[i],r[j],r[i]^r[j]])
            if typ:
                r[j] ^= r[i]
            else:
                r[i] ^= r[j]
        sites.extend([r[i]] for i in range(N) if i not in used)
    sites.extend([r[i]] for i in range(N) if i<n or start<=i<start+m)
    for i in range(n):
        z = project(1<<i)
        need(r[i]==z^(R*report(z)), "propagation")
    W = R<<m
    need(W*sum(map(len,sites))<=12000000,"work cap")
    costs = {0:(0,1)}
    for s in sites:
        work = costs.copy()
        for v in s:
            if not v:
                continue
            for u,(p,count) in costs.items():
                a = v^u
                best,ties = work.get(a,(999,0))
                if p+1<best:
                    work[a] = p+1,count
                elif p+1==best:
                    work[a] = best,ties+count
        costs = work
    M = [[costs[(i^j)^(R*report(i))] for j in range(R)] for i in range(R)]
    v = [[(0,1)]+[(999,0)]*(R-1)]
    t = rounds
    while t>0:
        if t&1: v = product(v,M)
        t >>= 1
        if t: M = product(M,M)
    values = [p for i,p in enumerate(v[0]) if i and report(i)==0]
    need(bool(values),"no logical")
    dist = min(a for a,b in values)
    return dist,sum(b for a,b in values if a==dist)


def evaluate(d):
    n,N,G,layers,t = validate(d)
    k = n-sum(len(echelon(g)) for g in G)
    need(k>0,"no logical register")
    ans = [solve(n,N,G,layers,t,a) for a in (0,1)]
    return dict(valid=True,logical_width=k,physical_width=N,measured_depth=t*(2+len(layers)),distance=[x[0] for x in ans],multiplicity=[x[1] for x in ans])


def verify(d):
    out = evaluate(d)
    for key in ('distance','multiplicity'):
        values = [integer(i,1,1<<2048) for i in items(d[key],2,2)]
        need(values==out[key],key)
    return out


def rotated():
    return dict(data=9,X=[[0,1,3,4],[4,5,7,8],[1,2],[6,7]],Z=[[0,3],[1,2,4,5],[3,4,6,7],[5,8]],layers=[],rounds=1,distance=[],multiplicity=[])



def example():
    d = rotated()
    d["layers"] = [
      [[9,0],[10,4],[12,6],[1,14],[3,15],[5,16]],
      [[9,1],[10,5],[12,7],[4,14],[6,15],[8,16]],
      [[9,3],[10,7],[11,1],[0,13],[2,14],[4,15]],
      [[9,4],[10,8],[11,2],[3,13],[5,14],[7,15]]]
    return dict(d,rounds=10**9,distance=[3,3],
                multiplicity=[5375999995712,5111999995720])


def direct_pairs(d,typ):
    # Independent check at one round. Raw data, forward single-fault
    # responses and direct all-pairs comparison against the stabilizer span.
    n,N,G,layers,t = validate(d)
    need(t==1,"boundary")
    start = n + (0 if typ else len(G[0]))
    sensitive = list(range(start,start+len(G[1-typ])))
    live = list(range(n)) + sensitive
    locs = [(-1,[1<<q]) for q in live]
    for step,layer in enumerate(layers):
        idle = set(range(N))
        for i,j in layer:
            idle.difference_update([i,j])
            locs.append((step,[1<<i,1<<j,(1<<i)^(1<<j)]))
        locs.extend((step,[1<<i]) for i in idle)
    locs.extend((len(layers),[1<<q]) for q in live)
    resp = []
    for index,(step,choices) in enumerate(locs):
        for m in choices:
            for layer in layers[step+1:]:
                for i,j in layer:
                    if typ:
                        i,j = j,i
                    m ^= ((m>>i)&1)<<j
            resp.append((index,m & sum(1<<i for i in live)))
    span = {0}
    for g in G[typ]:
        span |= {x^g for x in span}
    def silent(v):
        return v < 1<<n and v not in span and all((v&g).bit_count()%2==0 for g in G[1-typ])
    need(not any(silent(v) for i,v in resp),"single fault")
    return sum(silent(v^u) for k,(i,v) in enumerate(resp)
               for j,u in resp[:k] if j!=i)


def test():
    ex = example()
    print(verify(ex))
    a = dict(ex,rounds=1,multiplicity=[1400,1296])
    print(verify(a))
    b = deepcopy(a)
    p,q = b["layers"][1:3]
    b["layers"][1:3] = [q,p]
    b.update(distance=[2,2],multiplicity=[20,28])
    print(verify(b))
    for d,exact in [(a,[0,0]),(b,[20,28])]:
        need([direct_pairs(d,u) for u in range(2)]==exact, "forward count")
    print("forward one- and two-fault check passed")
    for t,count in [(2,[6464,5944]),(3,[11840,11056]),(10,[49472,46840])]:
        print(verify(dict(a,rounds=t,multiplicity=count)))
    invalid = deepcopy(a)
    invalid["layers"][0].pop()
    overlap = deepcopy(a)
    overlap["layers"][0].append([9,1])
    rejects([invalid, overlap, dict(a,rounds=0),dict(a,rounds=True),
             dict(b,distance=[3,3]),dict(a,distance=[2,3]),
             dict(a,multiplicity=[1401,1296]),dict(b,multiplicity=[28,20]),
             dict(a,X=[[0]]),dict(a,Z=[[0,0]]),dict(ex,rounds=10**9-1),
             dict(a,layers=[[[0,19]]]),dict(a,data=10),{}])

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
