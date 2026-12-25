# PC-12072 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T09:23:51.337153+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Robust scar oscillations in triangular and kagome Rydberg lattices",
  "number": 12072,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-12072",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T09:23:51.337457+00:00 · Literature search and source review

```text
{
  "query": "PXP triangular kagome scar oscillations site-dependent Rabi frequencies nonbipartite general graphs",
  "opened": [
    "https://arxiv.org/pdf/2003.02825",
    "https://arxiv.org/pdf/2504.12383",
    "https://arxiv.org/pdf/2605.05297"
  ],
  "finding": "These works motivate the nonbipartite question. The sufficient graph conditions discussed in the last paper did not identify triangular or kagome examples. The route here uses nonuniform drives and a local stroboscopic bound."
}
```

### 2026-12-25T09:23:51.337556+00:00 · Research note

A slow flip changes the set of available fast oscillators. Arrange that every nonempty local subset sum with signs is nonzero. The period average then only acts when the fast neighbors are all blocked already, giving a second-order local error even for arbitrary blocker patterns.

### 2026-12-25T09:24:07.113918+00:00 · Research note

Generate both torus families, check every neighborhood, and compute constant Fourier coefficients as signed integers for each possible free subset including partial blocking.

### 2026-12-25T09:24:07.114279+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from itertools import product
from collections import defaultdict
def add(G,x,y):
    G[x].add(y)
    G[y].add(x)
def lattice(n,m,kagome):
    G=defaultdict(set)
    A={}
    for i,j in product(range(n),range(m)):
        if not kagome:
            for dx,dy in [(1,0),(0,1),(1,-1)]:add(G,(i,j),((i+dx)%n,(j+dy)%m))
            if (i-j)%3==0:A[i,j]=1+2*(i%3)
        else:
            for t in ([(i,j,0),(i,j,1),(i,j,2)],[(i,j,0),((i-1)%n,j,1),(i,(j-1)%m,2)]):
                for k in range(3):add(G,t[k],t[k-1])
            A[i,j,0]=1+2*((i+j)%2)
    check(len(G)==3*len(A))
    check(all(len(s)==(4 if kagome else 6) for s in G.values()))
    check(all(G[a].isdisjoint(A) for a in A))
    types=set()
    for b in G.keys()-A.keys():
        atoms=[A[x] for x in G[b] if x in A]
        check(sorted(atoms)==([1,3] if kagome else [1,3,5]))
        types.add(tuple(sorted(atoms)))
    for p in types:
        for y in product((-1,0,1),repeat=len(p)):
            if any(y):check(sum(i*j for i,j in zip(p,y))!=0)
        # Exact Fourier numerators of the row <0...0|exp(-it sum a_i X_i)
        # for all conditional free subsets and every input word.
        for mask in product((0,1),repeat=len(p)):
            free=[v for v,j in zip(p,mask) if j]
            for src in product((0,1),repeat=len(free)):
                c=defaultdict(int)
                for signs in product((-1,1),repeat=len(free)):
                    k=sum(x*y for x,y in zip(free,signs))
                    c[k]+=(-1)**sum(s for s,t in zip(src,signs) if t<0)
                check(c[0]==int(not free))
    print('kagome' if kagome else 'triangular',n,m,len(A),sorted(types))
for g in (0,1):
    for n,m in [(6,6),(12,18),(24,30)]:lattice(n,m,g)
print('local Fourier tests passed')
```

### 2026-12-25T09:24:07.213289+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "triangular 6 6 12 [(1, 3, 5)]\ntriangular 12 18 72 [(1, 3, 5)]\ntriangular 24 30 240 [(1, 3, 5)]\nkagome 6 6 36 [(1, 3)]\nkagome 12 18 216 [(1, 3)]\nkagome 24 30 720 [(1, 3)]\nlocal Fourier tests passed\n",
  "stderr": ""
}
```

### 2026-12-25T09:24:20.239857+00:00 · Research note

Find explicit legal backgrounds on which the complementary sublattice does respond at first order. They test whether the long clock lifetime is merely global freezing.

### 2026-12-25T09:24:20.240279+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from itertools import product
from collections import defaultdict
def add(G,x,y):
    G[x].add(y)
    G[y].add(x)
def lattice(n,m,kagome):
    G=defaultdict(set)
    A={}
    for i,j in product(range(n),range(m)):
        if not kagome:
            for dx,dy in [(1,0),(0,1),(1,-1)]:add(G,(i,j),((i+dx)%n,(j+dy)%m))
            if (i-j)%3==0:A[i,j]=1+2*(i%3)
        else:
            for t in ([(i,j,0),(i,j,1),(i,j,2)],[(i,j,0),((i-1)%n,j,1),(i,(j-1)%m,2)]):
                for k in range(3):add(G,t[k],t[k-1])
            A[i,j,0]=1+2*((i+j)%2)
    import itertools
    b=(6,6,1) if kagome else (7,6)
    neigh=set(G[b]).intersection(A)
    for sel in itertools.product(*[sorted(G[x]-A.keys()-G[b]-{b}) for x in sorted(neigh)]):
        if all(G[x].isdisjoint(sel) for x in sel):
            print(b,sorted(neigh),sel);break
for g in (0,1):lattice(12,12,g)
```

### 2026-12-25T09:24:20.287707+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "(7, 6) [(6, 6), (7, 7), (8, 5)] ((5, 6), (6, 8), (8, 4))\n(6, 6, 1) [(6, 6, 0), (7, 6, 0)] ((5, 6, 1), (7, 6, 1))\n",
  "stderr": ""
}
```

### 2026-12-25T09:25:18.511913+00:00 · Import redacted Codex command export for this research task

```text
[
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-12072\nnote(12072,\\\"Generate both torus families, check every neighborhood, and compute constant Fourier coefficients as signed integers for each possible free subset including partial blocking.\\\")\ntest(12072,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom itertools import product\\\\nfrom collections import defaultdict\\\\ndef add(G,x,y):\\\\n    G[x].add(y)\\\\n    G[y].add(x)\\\\ndef lattice(n,m,kagome):\\\\n    G=defaultdict(set)\\\\n    A={}\\\\n    for i,j in product(range(n),range(m)):\\\\n        if not kagome:\\\\n            for dx,dy in [(1,0),(0,1),(1,-1)]:add(G,(i,j),((i+dx)%n,(j+dy)%m))\\\\n            if (i-j)%3==0:A[i,j]=1+2*(i%3)\\\\n        else:\\\\n            for t in ([(i,j,0),(i,j,1),(i,j,2)],[(i,j,0),((i-1)%n,j,1),(i,(j-1)%m,2)]):\\\\n                for k in range(3):add(G,t[k],t[k-1])\\\\n            A[i,j,0]=1+2*((i+j)%2)\\\\n    check(len(G)==3*len(A))\\\\n    check(all(len(s)==(4 if kagome else 6) for s in G.values()))\\\\n    check(all(G[a].isdisjoint(A) for a in A))\\\\n    types=set()\\\\n    for b in G.keys()-A.keys():\\\\n        atoms=[A[x] for x in G[b] if x in A]\\\\n        check(sorted(atoms)==([1,3] if kagome else [1,3,5]))\\\\n        types.add(tuple(sorted(atoms)))\\\\n    for p in types:\\\\n        for y in product((-1,0,1),repeat=len(p)):\\\\n            if any(y):check(sum(i*j for i,j in zip(p,y))\"'!=0)'\"\\\\n        # Exact Fourier numerators of the row <0...0|exp(-it sum a_i X_i)\\\\n        # for all conditional free subsets and every input word.\\\\n        for mask in product((0,1),repeat=len(p)):\\\\n            free=[v for v,j in zip(p,mask) if j]\\\\n            for src in product((0,1),repeat=len(free)):\\\\n                c=defaultdict(int)\\\\n                for signs in product((-1,1),repeat=len(free)):\\\\n                    k=sum(x*y for x,y in zip(free,signs))\\\\n                    c[k]+=(-1)**sum(s for s,t in zip(src,signs) if t<0)\\\\n                check(c[0]==int(not free))\\\\n    print('kagome' if kagome else 'triangular',n,m,len(A),sorted(types))\\\\nfor g in (0,1):\\\\n    for n,m in [(6,6),(12,18),(24,30)]:lattice(n,m,g)\\\\nprint('local Fourier tests passed')\\\")\nPY",
    "exitCode": 0,
    "durationMs": 194,
    "output": {
      "text": "12072 triangular 6 6 12 [(1, 3, 5)]\ntriangular 12 18 72 [(1, 3, 5)]\ntriangular 24 30 240 [(1, 3, 5)]\nkagome 6 6 36 [(1, 3)]\nkagome 12 18 216 [(1, 3)]\nkagome 24 30 720 [(1, 3)]\nlocal Fourier tests passed\n \n",
      "truncated": false
    }
  },
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-12072\nnote(12072,\\\"Find explicit legal backgrounds on which the complementary sublattice does respond at first order. They test whether the long clock lifetime is merely global freezing.\\\")\ntest(12072,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom itertools import product\\\\nfrom collections import defaultdict\\\\ndef add(G,x,y):\\\\n    G[x].add(y)\\\\n    G[y].add(x)\\\\ndef lattice(n,m,kagome):\\\\n    G=defaultdict(set)\\\\n    A={}\\\\n    for i,j in product(range(n),range(m)):\\\\n        if not kagome:\\\\n            for dx,dy in [(1,0),(0,1),(1,-1)]:add(G,(i,j),((i+dx)%n,(j+dy)%m))\\\\n            if (i-j)%3==0:A[i,j]=1+2*(i%3)\\\\n        else:\\\\n            for t in ([(i,j,0),(i,j,1),(i,j,2)],[(i,j,0),((i-1)%n,j,1),(i,(j-1)%m,2)]):\\\\n                for k in range(3):add(G,t[k],t[k-1])\\\\n            A[i,j,0]=1+2*((i+j)%2)\\\\n    import itertools\\\\n    b=(6,6,1) if kagome else (7,6)\\\\n    neigh=set(G[b]).intersection(A)\\\\n    for sel in itertools.product(*[sorted(G[x]-A.keys()-G[b]-{b}) for x in sorted(neigh)]):\\\\n        if all(G[x].isdisjoint(sel) for x in sel):\\\\n            print(b,sorted(neigh),sel);break\\\\nfor g in (0,1):lattice(12,12,g)\\\")\nPY",
    "exitCode": 0,
    "durationMs": 165,
    "output": {
      "text": "12072 (7, 6) [(6, 6), (7, 7), (8, 5)] ((5, 6), (6, 8), (8, 4))\n(6, 6, 1) [(6, 6, 0), (7, 6, 0)] ((5, 6, 1), (7, 6, 1))\n \n",
      "truncated": false
    }
  }
]
```

### 2026-12-25T09:25:18.512282+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T09:25:18.621039+00:00 · python3 -IB check.py

```text
triangular 6 6 12 [(1, 3, 5)]
triangular 12 18 72 [(1, 3, 5)]
triangular 24 30 240 [(1, 3, 5)]
kagome 6 6 36 [(1, 3)]
kagome 12 18 216 [(1, 3)]
kagome 24 30 720 [(1, 3)]
local Fourier tests passed

```

### 2026-12-25T09:25:18.779461+00:00 · python3 -IOB check.py

```text
triangular 6 6 12 [(1, 3, 5)]
triangular 12 18 72 [(1, 3, 5)]
triangular 24 30 240 [(1, 3, 5)]
kagome 6 6 36 [(1, 3)]
kagome 12 18 216 [(1, 3)]
kagome 24 30 720 [(1, 3)]
local Fourier tests passed

```
