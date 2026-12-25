# PC-14041 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T10:03:48.229850+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Do complexity-based branch criteria reproduce the decoherence of hydrodynamic variables?",
  "number": 14041,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-14041",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T10:03:48.230223+00:00 · Literature search and source review

```text
{
  "query": "complexity branch selection, hydrodynamic histories, edge droplet tunneling XXZ",
  "opened": [
    "https://arxiv.org/pdf/2105.04545",
    "https://arxiv.org/pdf/2308.04494",
    "https://arxiv.org/pdf/2406.15577"
  ],
  "finding": "Use the explicitly number-conserving product-reference metric of Weingarten (3.6 and 3.8–3.17), and the T-M proxies. The scaling result for chaotic chains motivates testing a different dynamical regime."
}
```

### 2026-12-25T10:03:48.230300+00:00 · Research note

A boundary commutator bounds the width of the cell charge for every finite-cost branch starting even from delocalized Slater states. Apply the entropy penalty to force two dominant branches of a balanced cat. Test their history coherence by exact doublet dynamics.

### 2026-12-25T10:04:02.952525+00:00 · Research note

Check the reflecting two-wall-sector geometry by graph enumeration. The Hamiltonian is a diagonal degree matrix minus a small multiple of adjacency. No need to numerically resolve its tiny splitting.

### 2026-12-25T10:04:02.952979+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from itertools import combinations
from math import comb, factorial, prod
for m in range(2,9):
    basis={sum(1<<i for i in z) for z in combinations(range(2*m),m)}
    def walls(k): return (k^(k>>1)) & ((1<<(2*m-1))-1)
    a=(1<<m)-1
    b=a<<m
    check({k for k in basis if walls(k).bit_count()==1}=={a,b})
    dist={a:0}
    paths={a:1}
    queue=[a]
    for k in queue:
        moves=[k^(3<<i) for i in range(2*m-1) if walls(k)&(1<<i)]
        check(len(moves)==walls(k).bit_count())
        for w in moves:
            check(w in basis)
            if w not in dist:
                dist[w]=1+dist[k]
                queue.append(w)
                paths[w]=0
            if dist[w]==dist[k]+1: paths[w]+=paths[k]
    check(len(dist)==comb(2*m,m))
    check(dist[b]==m*m)
    hooks=prod(i+j+1 for i in range(m) for j in range(m))
    check(paths[b]*hooks==factorial(m*m))
    print(m,len(dist),dist[b],paths[b])
# U numerator I+iX, input numerator a+i b; common denominator 2
left=1/2
right=1j*1j/2
check(left*right.conjugate()==-.25 and left+right==0)
print("dark history off-diagonal", (left*right.conjugate()).real)
```

### 2026-12-25T10:04:04.558659+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "2 6 4 2\n3 20 9 42\n4 70 16 24024\n5 252 25 701149020\n6 924 36 1671643033734960\n7 3432 49 475073684264389879228560\n8 12870 64 22081374992701950398847674830857600\ndark history off-diagonal -0.25\n",
  "stderr": ""
}
```

### 2026-12-25T10:04:51.583082+00:00 · Import redacted Codex command export for this research task

```text
[
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-14041\nnote(14041,\\\"Check the reflecting two-wall-sector geometry by graph enumeration. The Hamiltonian is a diagonal degree matrix minus a small multiple of adjacency. No need to numerically resolve its tiny splitting.\\\")\ntest(14041,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom itertools import combinations\\\\nfrom math import comb, factorial, prod\\\\nfor m in range(2,9):\\\\n    basis={sum(1<<i for i in z) for z in combinations(range(2*m),m)}\\\\n    def walls(k): return (k\"'^(k>>1)) & ((1<<(2*m-1))-1)'\"\\\\n    a=(1<<m)-1\\\\n    b=a<<m\\\\n    check({k for k in basis if walls(k).bit_count()==1}=={a,b})\\\\n    dist={a:0}\\\\n    paths={a:1}\\\\n    queue=[a]\\\\n    for k in queue:\\\\n        moves=[k\"'^(3<<i) for i in range(2*m-1) if walls(k)&(1<<i)]'\"\\\\n        check(len(moves)==walls(k).bit_count())\\\\n        for w in moves:\\\\n            check(w in basis)\\\\n            if w not in dist:\\\\n                dist[w]=1+dist[k]\\\\n                queue.append(w)\\\\n                paths[w]=0\\\\n            if dist[w]==dist[k]+1: paths[w]+=paths[k]\\\\n    check(len(dist)==comb(2*m,m))\\\\n    check(dist[b]==m*m)\\\\n    hooks=prod(i+j+1 for i in range(m) for j in range(m))\\\\n    check(paths[b]*hooks==factorial(m*m))\\\\n    print(m,len(dist),dist[b],paths[b])\\\\n# U numerator I+iX, input numerator a+i b; common denominator 2\\\\nleft=1/2\\\\nright=1j*1j/2\\\\ncheck(left*right.conjugate()==-.25 and left+right==0)\\\\nprint(\\\\\\\"dark history off-diagonal\\\\\\\", (left*right.conjugate()).real)\\\")\nPY",
    "exitCode": 0,
    "durationMs": 2739,
    "output": {
      "text": "14041 2 6 4 2\n3 20 9 42\n4 70 16 24024\n5 252 25 701149020\n6 924 36 1671643033734960\n7 3432 49 475073684264389879228560\n8 12870 64 22081374992701950398847674830857600\ndark history off-diagonal -0.25\n \n",
      "truncated": false
    }
  }
]
```

### 2026-12-25T10:04:51.583363+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T10:04:52.064915+00:00 · python3 -IB check.py

```text
2 6 4 2
3 20 9 42
4 70 16 24024
5 252 25 701149020
6 924 36 1671643033734960
7 3432 49 475073684264389879228560
8 12870 64 22081374992701950398847674830857600
dark history off-diagonal -0.25

```

### 2026-12-25T10:04:53.703643+00:00 · python3 -IOB check.py

```text
2 6 4 2
3 20 9 42
4 70 16 24024
5 252 25 701149020
6 924 36 1671643033734960
7 3432 49 475073684264389879228560
8 12870 64 22081374992701950398847674830857600
dark history off-diagonal -0.25

```
