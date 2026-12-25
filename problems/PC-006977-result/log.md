# PC-6977 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T14:25:14.761829+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Can a multipartite XOR game expose a common classical and quantum facet?",
  "number": 6977,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-6977",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T14:59:08.760995+00:00 · Write exploratory program

```text
from itertools import combinations,product
# compressed maximum dimensions at incidence rank <=4
def rank(edges,m,n):
 parts=[{v} for v in range(m+n)]
 for i,j in edges:
  a=next(s for s in parts if i in s);b=next(s for s in parts if m+j in s)
  if a!=b:a.update(b);parts.remove(b)
 return m+n-len(parts)
seen=set()
for m,n in [(2,2),(2,3),(3,3),(3,4),(4,4)]:
 E=list(product(range(m),range(n)))
 for k in range(max(m,n),min(len(E),6)+1):
  for S in combinations(E,k):
   if len(set(i for i,j in S))==m and len(set(j for i,j in S))==n and rank(S,m,n)<=4 and k>rank(S,m,n):seen.add((m,n,k,rank(S,m,n)))
print(sorted(seen))
```

### 2026-12-25T14:59:08.873938+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "[(2, 2, 4, 3), (2, 3, 5, 4), (2, 3, 6, 4), (3, 3, 5, 4)]\n",
  "stderr": ""
}
```

### 2026-12-25T14:59:08.874238+00:00 · Research note

Use the unique relation among the four ternary response classes. The annihilators of the four conditioned optimal spans must sum directly. At a phase optimum, row and column totals are fixed by a positive semidefinite Laplacian. This bounds the incidence rank of the joint support by four. Only a four-cycle with one extra independent edge survives forest compression and the binary reduction. Its active signs are rigid, overloading the direct sum.

### 2026-12-25T14:59:19.442925+00:00 · Literature search and source review

```text
{
  "query": "Multipartite XOR facets with a ternary player, quantum violation and phase tests",
  "opened": [
    "https://arxiv.org/abs/1908.06669",
    "https://arxiv.org/abs/quant-ph/0102024",
    "https://arxiv.org/abs/2511.07523"
  ],
  "finding": "The two-party and all-binary results provide context. The proof uses just equatorial qubit measurements to handle three parties with one ternary site and unbounded settings at the other two, as well as binary spectators."
}
```

### 2026-12-25T15:00:27.489359+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T15:00:28.088055+00:00 · python3 -IB check.py

```text
cyclic supports 9 {(3, 3, 5, 4)}
pairs excluded by the kernel equation 672

```

### 2026-12-25T15:00:28.698281+00:00 · python3 -IOB check.py

```text
cyclic supports 9 {(3, 3, 5, 4)}
pairs excluded by the kernel equation 672

```
