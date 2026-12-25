# PC-4804 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T06:06:10.149545+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Eliminating adaptivity from perfectly complete quantum PCPs",
  "number": 4804,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-4804",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T06:06:10.149836+00:00 · Literature search and source review

```text
{
  "query": "Quantum PCP adaptivity with exact completeness and nonadaptive simulation by teleportation",
  "opened": [
    "https://arxiv.org/pdf/2403.04841",
    "https://hexagonmath.org/pdf/2612.05989v1"
  ],
  "finding": "The affirmative answer is prior work by Tanaka. That compiler uses dummy paths, reversible sampling and Jordan reflections with query count growing for target soundness. The new target is a same-query exact effect simulation and its optimal uniform rejection retention."
}
```

### 2026-12-25T06:06:10.149894+00:00 · Research note

Use a dummy Bell half for each fresh adaptive query except the last one. After the classical query tuple is fixed, link each dummy by the Bell projection on its partner and the real input. Mismatches accept. Only the first q-1 wires require links. The identity is linear and holds on entangled inputs.

### 2026-12-25T06:06:10.149931+00:00 · Research note

A pointer address shows no same-query kernel-preserving simulation can retain more than 2^(1-q) uniformly. To match this factor asymptotically, sample the tuple up to selection of the last query, bound its branch effect by the prefix trace and scale the replay probability to the first maximum of an odd Grover polynomial.

### 2026-12-25T06:06:41.957909+00:00 · Write exploratory program

```text
def check(x):
    if not x:raise ArithmeticError
from itertools import product,combinations
from fractions import Fraction as F
# Bell contraction for a possible branch with a complex amplitude
for i,j in product(range(2),repeat=2):
    M=[[2+1j,3-4j],[1j,2-2j]]
    raw=sum(M[h][k]*(k==j)*(h==i) for h,k in product(range(2),repeat=2))/2
    check(raw==M[i][j]/2)
for q in range(1,5):
    m=q-1
    d=2**m
    # one-hot data flag under address x. Count query sets distinguishing all zero-rejection strings
    for x in range(d):
        good=[]
        for indices in combinations(range(m+d),q):
            if m+x not in indices: continue
            if any(y!=x and all(i>=m or ((x^y)>>i)&1==0 for i in indices) for y in range(d)): continue
            good.append(indices)
        check(good==[tuple(range(m))+(m+x,)])
    print('pointer q',q,'retention',F(1,d))
def ratio(m,z):
    # (sin(m theta)/sin(theta))^2 for z = sin^2 theta
    p,q=1,3-4*z
    for _ in range(3,m,2):
        p,q=q,(2-4*z)*q-p
    return q*q
for m,p in [(3,F(1,4)),(5,F(95,1000)),(7,F(49,1000)),(11,F(20,1000))]:
    grid=[p*i/512 for i in range(513)]
    rr=[ratio(m,x) for x in grid]
    check(all(a>=b for a,b in zip(rr,rr[1:])))
    check(F(999,1000)<rr[-1]*p<=1)
    print('odd degree',m,'samples',len(grid))
```

### 2026-12-25T06:06:42.159629+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "pointer q 1 retention 1\npointer q 2 retention 1/2\npointer q 3 retention 1/4\npointer q 4 retention 1/8\nodd degree 3 samples 513\nodd degree 5 samples 513\nodd degree 7 samples 513\nodd degree 11 samples 513\n",
  "stderr": ""
}
```

### 2026-12-25T06:07:56.217958+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T06:07:56.353431+00:00 · python3 -IB check.py

```text
pointer q 1 retention 1
pointer q 2 retention 1/2
pointer q 3 retention 1/4
pointer q 4 retention 1/8
odd degree 3 samples 513
odd degree 5 samples 513
odd degree 7 samples 513
odd degree 11 samples 513

```

### 2026-12-25T06:07:56.629729+00:00 · python3 -IOB check.py

```text
pointer q 1 retention 1
pointer q 2 retention 1/2
pointer q 3 retention 1/4
pointer q 4 retention 1/8
odd degree 3 samples 513
odd degree 5 samples 513
odd degree 7 samples 513
odd degree 11 samples 513

```
