# PC-11834 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T14:25:14.762163+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Six-point reconstruction from ETH free cumulants in the integrable XXZ chain",
  "number": 11834,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-11834",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T14:51:20.958892+00:00 · Write exploratory program

```text
from itertools import combinations
def pats(n):
 if n==0:yield ();return
 for p in pats(n-1):
  for x in range(max(p,default=-1)+2):
   yield p+(x,)
def nc(a):
 return not any(a[i]==a[k]!=a[j]==a[l] for i,j,k,l in combinations(range(len(a)),4))
for n in range(2,7):
 q=list(pats(n))
 need=[]
 for p in q:
  if nc(p) and len(set(p))<n:
   need.append(min(h for i in range(n) for h in range(1,n) if p[i]==p[(i+h)%n] and all(p.count(p[(i+l)%n])==1 for l in range(1,h))))
 print(n,len(q),sum(map(nc,q)),max(need),[p for p in q if not nc(p) and all(p.count(x)>=2 for x in p) and len(set(p))==3])
```

### 2026-12-25T14:51:21.003486+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "2 2 2 1 []\n3 5 5 1 []\n4 15 14 2 []\n5 52 42 2 []\n6 203 132 3 [(0, 0, 1, 2, 1, 2), (0, 1, 0, 1, 2, 2), (0, 1, 0, 2, 1, 2), (0, 1, 0, 2, 2, 1), (0, 1, 1, 2, 0, 2), (0, 1, 2, 0, 1, 2), (0, 1, 2, 0, 2, 1), (0, 1, 2, 1, 0, 2), (0, 1, 2, 1, 2, 0), (0, 1, 2, 2, 0, 1)]\n",
  "stderr": ""
}
```

### 2026-12-25T14:51:21.003675+00:00 · Research note

Peel an innermost leaf of length at most three, keeping the rest rooted at the splice. For crossing injective sums eliminate singleton vertices by contraction with forbidden coincidences subtracted. A three-site double-visit core has a loop or is a doubled triangle. Time ergodicity of the infinite bulk should suffice, since spatial translations constrain nonzero time eigenvectors.

### 2026-12-25T14:51:44.905546+00:00 · Literature search and source review

```text
{
  "query": "Integrable six-point full ETH, supplementary partition algebra and infinite-volume dynamics",
  "opened": [
    "https://arxiv.org/abs/2510.05887",
    "https://arxiv.org/abs/1103.1122"
  ],
  "finding": "The numerical fourth-order study motivates a distinct-index test. Fixed-time convergence is available from Lieb-Robinson locality. Neither input establishes mixing here."
}
```

### 2026-12-25T14:51:44.905892+00:00 · Research note

Sharpening the reduction. Retain the length-three leaves exactly instead of assuming their concentration. They occur only for an opposite pair with four other singletons. The Möbius coefficient is minus one and in a real energy basis the two rooted triples have equal real diagonals. The correction to the reconstruction is therefore three times a variance.

### 2026-12-25T14:53:22.278013+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T14:53:22.521729+00:00 · python3 -IB check.py

```text
1 1 absolute row sum 1 exceptional 0
2 2 absolute row sum 2 exceptional 0
3 5 absolute row sum 6 exceptional 0
4 14 absolute row sum 22 exceptional 0
5 42 absolute row sum 90 exceptional 0
6 132 absolute row sum 394 exceptional 3
three rooted contractions (0.1875+0j)

```

### 2026-12-25T14:53:22.775232+00:00 · python3 -IOB check.py

```text
1 1 absolute row sum 1 exceptional 0
2 2 absolute row sum 2 exceptional 0
3 5 absolute row sum 6 exceptional 0
4 14 absolute row sum 22 exceptional 0
5 42 absolute row sum 90 exceptional 0
6 132 absolute row sum 394 exceptional 3
three rooted contractions (0.1875+0j)

```
