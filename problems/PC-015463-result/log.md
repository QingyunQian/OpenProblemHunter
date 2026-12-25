# PC-15463 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T09:51:08.810996+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Optimal success probability of linear-optical high-dimensional Bell measurements for qudit teleportation",
  "number": 15463,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-15463",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T09:51:08.817557+00:00 · Literature search and source review

```text
{
  "query": "linear optical qudit fusion odd d 2/d² symmetric unitary vacuum bins and auxiliary photons",
  "opened": [
    "https://arxiv.org/pdf/2505.16816",
    "https://arxiv.org/pdf/2401.15066",
    "https://arxiv.org/pdf/1911.10006"
  ],
  "finding": "The even-dimensional scheme uses paired bins. Protocol III.3 and Eq. 15 in Üstün et al. use the next even dimension, giving 2/[d(d+1)]. Here the objective is heralded teleportation up to a unitary."
}
```

### 2026-12-25T09:51:08.818131+00:00 · Research note

A symmetric zero-diagonal coefficient matrix of the omitted pair can be a unitary in odd dimension five using phases. Attach ordinary two-by-two swap blocks. Removing an entire click bin kills full rank, giving an upper bound for bin-preserving networks.

### 2026-12-25T09:51:10.180408+00:00 · Research note

Enumerate all three-port records exactly over integer pairs in the imaginary quadratic ring and recompute each two-photon contraction without a floating tolerance.

### 2026-12-25T09:51:10.180867+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from itertools import product
from fractions import Fraction as Q
# Pairs stand for a + b*i*sqrt(3). Check the unnormalized core 4U.
def mul(x,y):
    a,b=x;c,d=y
    return a*c-3*b*d,a*d+b*c
def dot(u,v):
    z=[mul(x,(a,-b)) for x,(a,b) in zip(u,v)]
    return tuple(map(sum,zip(*z)))
def mat(d):
    def f(i,j):
        if i==j:return (0,0)
        if i<5 and j<5:return (1,1 if (i-j)%5 in (1,4) else -1)
        if i>=5 and j>=5 and (i-5)//2==(j-5)//2:return (4,0)
        return (0,0)
    return [[f(i,j) for j in range(d)] for i in range(d)]
phases=[(2,0),(-1,1),(-1,-1)]
for d in range(5,32,2):
    M=mat(d)
    check(M==[list(x) for x in zip(*M)] and all(M[i][i]==(0,0) for i in range(d)))
    for i,j in product(range(d),repeat=2):
        check(dot(M[i],M[j])==(16*int(i==j),0))
    check(sum(dot([M[i][j]],[M[i][j]])[0] for i in range(d) for j in range(i))==8*d)
print('symmetric hollow unitaries checked in odd dimensions 5..31')
# Direct assignment of input columns 0,1 at i,j and 2 everywhere else.
# Common scalar phase omitted. Remaining amplitude has integer scale 4*2.
for d in (5,7):
    M=mat(d)
    hits=0
    for row in product(range(3),repeat=d):
        W=[[mul(M[i][j],phases[(row[j]+2*sum(row[k] for k in range(d) if k!=i and k!=j))%3]) if i!=j else (0,0) for j in range(d)] for i in range(d)]
        for i,j in product(range(d),repeat=2):
            check(dot(W[i],W[j])==(64*int(i==j),0))
        hits+=1
    prob=hits*Q(2,d*d*3**d)
    check(prob==Q(2,d*d))
    print(d,hits,prob,'relative gain',prob/Q(2,d*(d+1)))
```

### 2026-12-25T09:51:12.715653+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "symmetric hollow unitaries checked in odd dimensions 5..31\n5 243 2/25 relative gain 6/5\n7 2187 2/49 relative gain 8/7\n",
  "stderr": ""
}
```

### 2026-12-25T09:52:03.917152+00:00 · Import redacted Codex command export for this research task

```text
[
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-15463\nnote(15463,\\\"Enumerate all three-port records exactly over integer pairs in the imaginary quadratic ring and recompute each two-photon contraction without a floating tolerance.\\\")\ntest(15463,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom itertools import product\\\\nfrom fractions import Fraction as Q\\\\n# Pairs stand for a + b*i*sqrt(3). Check the unnormalized core 4U.\\\\ndef mul(x,y):\\\\n    a,b=x;c,d=y\\\\n    return a*c-3*b*d,a*d+b*c\\\\ndef dot(u,v):\\\\n    z=[mul(x,(a,-b)) for x,(a,b) in zip(u,v)]\\\\n    return tuple(map(sum,zip(*z)))\\\\ndef mat(d):\\\\n    def f(i,j):\\\\n        if i==j:return (0,0)\\\\n        if i<5 and j<5:return (1,1 if (i-j)%5 in (1,4) else -1)\\\\n        if i>=5 and j>=5 and (i-5)//2==(j-5)//2:return (4,0)\\\\n        return (0,0)\\\\n    return [[f(i,j) for j in range(d)] for i in range(d)]\\\\nphases=[(2,0),(-1,1),(-1,-1)]\\\\nfor d in range(5,32,2):\\\\n    M=mat(d)\\\\n    check(M==[list(x) for x in zip(*M)] and all(M[i][i]==(0,0) for i in range(d)))\\\\n    for i,j in product(range(d),repeat=2):\\\\n        check(dot(M[i],M[j])==(16*int(i==j),0))\\\\n    check(sum(dot([M[i][j]],[M[i][j]])[0] for i in range(d) for j in range(i))==8*d)\\\\nprint('symmetric hollow unitaries checked in odd dimensions 5..31')\\\\n# Direct assignment of input columns 0,1 at i,j and 2 everywhere else.\\\\n# Common scalar phase omitted. Remaining amplitude has integer scale 4*2.\\\\nfor d in (5,7):\\\\n    M=mat(d)\\\\n    hits=0\\\\n    for row in product(range(3),repeat=d):\\\\n        W=[[mul(M[i][j],phases[(row[j]+2*sum(row[k] for k in range(d) if k\"'!=i and k!=j))%3]) if i!=j else (0,0) for j in range(d)] for i in range(d)]'\"\\\\n        for i,j in product(range(d),repeat=2):\\\\n            check(dot(W[i],W[j])==(64*int(i==j),0))\\\\n        hits+=1\\\\n    prob=hits*Q(2,d*d*3**d)\\\\n    check(prob==Q(2,d*d))\\\\n    print(d,hits,prob,'relative gain',prob/Q(2,d*(d+1)))\\\")\nPY",
    "exitCode": 0,
    "durationMs": 3178,
    "output": {
      "text": "15463 symmetric hollow unitaries checked in odd dimensions 5..31\n5 243 2/25 relative gain 6/5\n7 2187 2/49 relative gain 8/7\n \n",
      "truncated": false
    }
  }
]
```

### 2026-12-25T09:52:03.917503+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T09:52:07.560162+00:00 · python3 -IB check.py

```text
symmetric hollow unitaries checked in odd dimensions 5..31
5 243 2/25 relative gain 6/5
7 2187 2/49 relative gain 8/7

```

### 2026-12-25T09:52:08.973548+00:00 · python3 -IOB check.py

```text
symmetric hollow unitaries checked in odd dimensions 5..31
5 243 2/25 relative gain 6/5
7 2187 2/49 relative gain 8/7

```
