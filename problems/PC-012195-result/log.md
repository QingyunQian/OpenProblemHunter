# PC-12195 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T05:24:51.288146+00:00 · Read problem and check all-state title matches

```text
{
  "title": "Near-linear quantum query lower bound for real-matrix rank testing",
  "number": 12195,
  "search": {
    "issueCount": 1,
    "nodes": [
      {
        "number": 562,
        "title": "[Challenge] PC-6818: First observation of non-contact Casimir friction (arXiv 2403.06051) is missing; venue of arXiv 2112.12195 is wrong",
        "state": "CLOSED"
      }
    ]
  },
  "exact": [],
  "status": "open"
}
```

### 2026-12-25T05:24:51.288499+00:00 · Literature search and source review

```text
{
  "query": "quantum real matrix rank testing query lower bound phase random matrices rank 2026 quantum query phase near linear logarithmic",
  "opened": [
    "https://arxiv.org/abs/2609.09035",
    "https://arxiv.org/abs/2609.05679"
  ],
  "finding": "Low Fourier rank of acceptance probabilities is known. Need a witness for rank n versus at most n/2."
}
```

### 2026-12-25T05:24:51.288573+00:00 · Research note

Use paired independent Gaussian outer products. Their Fourier transform at rank t is reciprocal to a degree-t polynomial at each scale. Test a signed interpolation identity on subsets by factoring a Vandermonde. Separated geometric scales would cost exponential conditioning. Test two Chebyshev clusters, one in reciprocal coordinates, to limit cancellation under exchanges.

### 2026-12-25T05:24:51.288613+00:00 · Write exploratory program

```text
from math import prod
from fractions import Fraction as F
from itertools import combinations
for m in range(3,10):
 r=m//2
 x=[F(1,16**j) for j in range(m)]
 def p(a):return prod(1+a*j for j in range(1,r+1))
 total=0; mass=0
 for S in combinations(range(m),r):
    w=prod(x[i]/(x[i]-x[j]) for i in S for j in range(m) if j not in S)
    total+=w*prod(p(x[j]) for j in range(m) if j not in S)
    mass+=abs(w)
 print(m,total,float(mass))
```

### 2026-12-25T05:24:51.389941+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "3 1 1.1422222222222222\n4 1 1.1517430651652873\n5 1 1.1523407431528896\n6 1 1.152940930353794\n7 1 1.1529784524308473\n8 1 1.1530159843196826\n9 1 1.1530183301032997\n",
  "stderr": ""
}
```

### 2026-12-25T05:25:26.254667+00:00 · Literature search and source review

```text
{
  "query": "rank testing Fourier rank Gaussian products real quantum phase queries",
  "opened": [
    "https://arxiv.org/abs/2102.11349"
  ],
  "finding": "The problem card asks for near-linear, linear and polynomially conditioned versions of the half-rank promise."
}
```

### 2026-12-25T05:25:26.254961+00:00 · Research note

Replace geometric scales by i squared above the gap and delta divided by j squared below it. The Lagrange factors at zero of the square nodes are at most two. Ratios of complementary Vandermonde minors cancel the two within-exchange determinants. Check the resulting bound separately for every exchange.

### 2026-12-25T05:25:26.255012+00:00 · Write exploratory program

```text
from math import prod
from itertools import combinations
from fractions import Fraction as F
for m in range(3,12):
 r=m//2;b=m-r;d=F(1,4096)
 A={F(i*i)for i in range(1,r+1)}
 B={d/j**2 for j in range(1,b+1)}
 def w(S):return prod(i/(i-j) for i in S for j in (A|B)-S)
 mass=0
 for S in combinations(A|B,r):
    S=set(S);I=A-S;J=B&S;l=len(J)
    bound=prod(2/i for i in I)*prod(2*j*d**(l-1) for j in J)
    if abs(w(S))>bound*w(A):raise ArithmeticError()
    mass+=abs(w(S))
 print(m,float(mass))
```

### 2026-12-25T05:25:26.654087+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "3 1.0006512006512007\n4 1.0008716725056594\n5 1.0009901623156836\n6 1.0011262644743981\n7 1.0012144127166147\n8 1.0013102526903523\n9 1.0013788433833954\n10 1.0014514932853698\n11 1.0015068306871593\n",
  "stderr": ""
}
```

### 2026-12-25T05:28:38.116433+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T05:28:38.622971+00:00 · python3 -IB check.py

```text
6 1 mass 1.00065120 interpolation OK
7 1 mass 1.00065120 interpolation OK
8 2 mass 1.00087167 interpolation OK
9 1 mass 1.00073803 interpolation OK
10 2 mass 1.00099016 interpolation OK
11 2 mass 1.00099016 interpolation OK
12 3 mass 1.00112626 interpolation OK
13 2 mass 1.00106670 interpolation OK
14 3 mass 1.00121441 interpolation OK
15 3 mass 1.00121441 interpolation OK
16 4 mass 1.00131025 interpolation OK
17 3 mass 1.00127742 interpolation OK
18 4 mass 1.00137884 interpolation OK
19 4 mass 1.00137884 interpolation OK
20 5 mass 1.00145149 interpolation OK
21 4 mass 1.00143105 interpolation OK
22 5 mass 1.00150683 interpolation OK

```

### 2026-12-25T05:28:39.337170+00:00 · python3 -IOB check.py

```text
6 1 mass 1.00065120 interpolation OK
7 1 mass 1.00065120 interpolation OK
8 2 mass 1.00087167 interpolation OK
9 1 mass 1.00073803 interpolation OK
10 2 mass 1.00099016 interpolation OK
11 2 mass 1.00099016 interpolation OK
12 3 mass 1.00112626 interpolation OK
13 2 mass 1.00106670 interpolation OK
14 3 mass 1.00121441 interpolation OK
15 3 mass 1.00121441 interpolation OK
16 4 mass 1.00131025 interpolation OK
17 3 mass 1.00127742 interpolation OK
18 4 mass 1.00137884 interpolation OK
19 4 mass 1.00137884 interpolation OK
20 5 mass 1.00145149 interpolation OK
21 4 mass 1.00143105 interpolation OK
22 5 mass 1.00150683 interpolation OK

```
