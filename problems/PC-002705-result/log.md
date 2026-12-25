# PC-2705 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T08:53:46.021103+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Closure of recursive broken-Lie-algebra perturbations to an exact representation in scarred spin chains",
  "number": 2705,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-2705",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T08:53:46.021401+00:00 · Research note

An ideal in the bipartite cycle poset records the sites flipped from Neel. A uniform random linear extension supplies a normalized flow between the layers. Use the geometric mean of forward and backward transitions times the spin matrix element to obtain Hermitian weights. Factor the normalized extension counts over runs. The run volumes are Euler zigzag numbers divided by factorials. Their consecutive asymptotics give locality, but the two endpoints of the full cycle need a separate periodic argument.

### 2026-12-25T08:54:46.976272+00:00 · Literature search and source review

```text
{
  "query": "Exact Hermitian quasilocal PXP revivals, broken Lie algebra, forward scattering and alternating permutations",
  "opened": [
    "https://arxiv.org/abs/2001.08232",
    "https://arxiv.org/pdf/2611.36263",
    "https://arxiv.org/pdf/2206.11528"
  ],
  "finding": "The FSA paper counts legal forward flips by alternating permutations and gives odd run volumes in (S1). That ladder is anharmonic. We use both remaining and completed runs to change the actual Hamiltonian. The review discusses a distinct non-Hermitian construction."
}
```

### 2026-12-25T08:54:46.976596+00:00 · Research note

The square of each raising weight on a proper alternating run is p_(2r-1) p_(2s-1) / p_(2r+2s-1), with r and s the first missing same-parity excitations on either side. The full cycle instead has weight squared 2 by symmetry. Normalize physical flips by sqrt(2). The odd volume formula makes the limit exponentially local.

### 2026-12-25T08:55:52.772291+00:00 · Research note

Independently count ideal chains on every small ring. Compare each squared matrix element to the alternating-run formula, including half-circumference ties at a single missing excitation. Check both weighted row sums.

### 2026-12-25T08:55:52.782024+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from fractions import Fraction as F
from math import comb,factorial
# Euler zigzag numbers by the position of the largest entry
E=[1,1]
for n in range(2,41):
    E.append(sum(comb(n-1,i)*E[i]*E[n-1-i] for i in range(1,n,2)))
p=[F(z,factorial(n)) for n,z in enumerate(E)]
for N in range(4,21,2):
    mask=(1<<N)-1
    A=sum(1<<i for i in range(0,N,2))
    def rot(x):return ((x<<1)&mask)|(x>>(N-1))
    levels=[[] for j in range(N+1)]
    for x in range(1<<N):
        if not x&rot(x):
            y=x^A
            levels[y.bit_count()].append(y)
    f={0:1}
    for k in range(1,N+1):
        for y in levels[k]:
            f[y]=sum(f.get(y^(1<<i),0) for i in range(N) if y>>i&1)
    rem=lambda y:f[rot(mask^y)]
    check(F(f[mask],factorial(N))==p[N-1]/2)
    count=0
    for k,S in enumerate(levels):
        check(sum(f[y]*rem(y) for y in S)==f[mask])
        for y in S:
            up=down=F(0)
            for i in range(N):
                t=y^(1<<i)
                if t not in f:continue
                if y>>i&1:
                    down+=F(k*f[t],f[y])
                    continue
                up+=F((N-k)*rem(t),rem(y))
                w=F((N-k)*(k+1)*rem(t)*f[y],rem(y)*f[t])
                x=(y^A)|(1<<i)
                def gap(sign):
                    return next((j for j in range(1,N//2) if not x>>((i+2*sign*j)%N)&1),None)
                r,s=gap(1),gap(-1)
                h=2 if r is None else p[2*r-1]*p[2*s-1]/p[2*r+2*s-1]
                check(w==h and 2<=w<=3)
                count+=1
            check(up==N-k and down==k)
    print(N,len(f),count,'edges and both flows exact')
```

### 2026-12-25T08:55:59.718744+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "4 7 8 edges and both flows exact\n6 18 30 edges and both flows exact\n8 47 104 edges and both flows exact\n10 123 340 edges and both flows exact\n12 322 1068 edges and both flows exact\n14 843 3262 edges and both flows exact\n16 2207 9760 edges and both flows exact\n18 5778 28746 edges and both flows exact\n20 15127 83620 edges and both flows exact\n",
  "stderr": ""
}
```

### 2026-12-25T08:56:49.272120+00:00 · Research note

One can generate the occupied-string decorations by resolved local root commutators. Start with [[F_(i+1),F_(i+1)^*],F_i], which conditions F_i on P_(i+2). At j=i+2 combine P_i F_j with a decorated F_j^* to form a diagonal Z_j P_i P_(j+1) times the farther run. Commute with F_i and retain n_j via a same-site bracket. This gives a recursive basis and a choice of coefficients, without assuming convergence of a greedy minimizer.

### 2026-12-25T08:58:18.918817+00:00 · Import redacted Codex command export for this research task

```text
[
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-2705\nnote(2705,\\\"Independently count ideal chains on every small ring. Compare each squared matrix element to the alternating-run formula, including half-circumference ties at a single missing excitation. Check both weighted row sums.\\\")\ntest(2705,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom fractions import Fraction as F\\\\nfrom math import comb,factorial\\\\n# Euler zigzag numbers by the position of the largest entry\\\\nE=[1,1]\\\\nfor n in range(2,41):\\\\n    E.append(sum(comb(n-1,i)*E[i]*E[n-1-i] for i in range(1,n,2)))\\\\np=[F(z,factorial(n)) for n,z in enumerate(E)]\\\\nfor N in range(4,21,2):\\\\n    mask=(1<<N)-1\\\\n    A=sum(1<<i for i in range(0,N,2))\\\\n    def rot(x):return ((x<<1)&mask)|(x>>(N-1))\\\\n    levels=[[] for j in range(N+1)]\\\\n    for x in range(1<<N):\\\\n        if not x&rot(x):\\\\n            y=x\"'^A'\"\\\\n            levels[y.bit_count()].append(y)\\\\n    f={0:1}\\\\n    for k in range(1,N+1):\\\\n        for y in levels[k]:\\\\n            f[y]=sum(f.get(y\"'^(1<<i),0) for i in range(N) if y>>i&1)'\"\\\\n    rem=lambda y:f[rot(mask\"'^y)]'\"\\\\n    check(F(f[mask],factorial(N))==p[N-1]/2)\\\\n    count=0\\\\n    for k,S in enumerate(levels):\\\\n        check(sum(f[y]*rem(y) for y in S)==f[mask])\\\\n        for y in S:\\\\n            up=down=F(0)\\\\n            for i in range(N):\\\\n                t=y\"'^(1<<i)'\"\\\\n                if t not in f:continue\\\\n                if y>>i&1:\\\\n                    down+=F(k*f[t],f[y])\\\\n                    continue\\\\n                up+=F((N-k)*rem(t),rem(y))\\\\n                w=F((N-k)*(k+1)*rem(t)*f[y],rem(y)*f[t])\\\\n                x=(y\"'^A)|(1<<i)'\"\\\\n                def gap(sign):\\\\n                    return next((j for j in range(1,N//2) if not x>>((i+2*sign*j)%N)&1),None)\\\\n                r,s=gap(1),gap(-1)\\\\n                h=2 if r is None else p[2*r-1]*p[2*s-1]/p[2*r+2*s-1]\\\\n                check(w==h and 2<=w<=3)\\\\n                count+=1\\\\n            check(up==N-k and down==k)\\\\n    print(N,len(f),count,'edges and both flows exact')\\\")\nPY",
    "exitCode": 0,
    "durationMs": 8134,
    "output": {
      "text": "2705 4 7 8 edges and both flows exact\n6 18 30 edges and both flows exact\n8 47 104 edges and both flows exact\n10 123 340 edges and both flows exact\n12 322 1068 edges and both flows exact\n14 843 3262 edges and both flows exact\n16 2207 9760 edges and both flows exact\n18 5778 28746 edges and both flows exact\n20 15127 83620 edges and both flows exact\n \n",
      "truncated": false
    }
  }
]
```

### 2026-12-25T08:58:18.919058+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T08:58:30.850381+00:00 · python3 -IB check.py

```text
4 7 8 edges and both flows exact
6 18 30 edges and both flows exact
8 47 104 edges and both flows exact
10 123 340 edges and both flows exact
12 322 1068 edges and both flows exact
14 843 3262 edges and both flows exact
16 2207 9760 edges and both flows exact
18 5778 28746 edges and both flows exact
20 15127 83620 edges and both flows exact

```

### 2026-12-25T08:58:37.085062+00:00 · python3 -IOB check.py

```text
4 7 8 edges and both flows exact
6 18 30 edges and both flows exact
8 47 104 edges and both flows exact
10 123 340 edges and both flows exact
12 322 1068 edges and both flows exact
14 843 3262 edges and both flows exact
16 2207 9760 edges and both flows exact
18 5778 28746 edges and both flows exact
20 15127 83620 edges and both flows exact

```
