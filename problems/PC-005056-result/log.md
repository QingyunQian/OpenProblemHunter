# PC-5056 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T15:00:58.459224+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "One-tick extremality and the 1/e bound for binary classical automata",
  "number": 5056,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-5056",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T15:07:41.493771+00:00 · Literature search and source review

```text
{
  "query": "One-tick memory bound, arbitrary absorption times and classical clocks",
  "opened": [
    "https://arxiv.org/pdf/2104.02467",
    "https://arxiv.org/abs/2212.11616"
  ],
  "finding": "The proposed optimum over multicyclic clocks implies a uniform bound. Study all absorbing kernels with last exits and a simplex mixture of compound negative binomial laws instead."
}
```

### 2026-12-25T15:07:41.494385+00:00 · Research note

Condition on the chronological loop erasure up to the first tick. At each surviving vertex the removed excursions have a compound geometric law. Combine the factors by the simplex integral for a product of reciprocals. The result is a compound negative binomial law. For positive excess, the atom is bounded by the maximum positive-count atom because partial sums of positive jumps hit a target at most once. This should give a sharp dimension-dependent envelope and equality cases. The longest repeated suffix also gives nonoverlapping block tests for general words.

### 2026-12-25T15:08:26.129595+00:00 · Write exploratory program

```text
from itertools import product
def dc(w):
 for j in range(1,len(w)):
  if any(w[i:i+len(w)-j]==w[j:] for i in range(j)):return j
 return len(w)
for n in range(3,14):
 bad=[]
 for w in map(''.join,product('01',repeat=n)):
  if dc(w)>2 and all(a not in w for a in ('001','110','0100','1011')):bad.append(w)
 print(n,len(bad))
```

### 2026-12-25T15:08:26.367273+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "3 0\n4 0\n5 0\n6 0\n7 0\n8 0\n9 0\n10 0\n11 0\n12 0\n13 0\n",
  "stderr": ""
}
```

### 2026-12-25T15:08:26.367595+00:00 · Research note

For two states, avoiding 001 and 110 leaves alternating prefixes with a terminal constant run. If the complexity exceeds two there is an alternating-to-constant switch containing 0100 or its complement. For 0100 use zero-emission row sums a,b and two-step row sums. This also proves the one-tick comparator in the entire D=3 case.

### 2026-12-25T15:10:12.338584+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T15:10:12.954002+00:00 · python3 -IB check.py

```text
dimension 1 sharp cap 1/4
dimension 2 sharp cap 8/27
dimension 3 sharp cap 81/256
dimension 4 sharp cap 1024/3125
dimension 5 sharp cap 15625/46656
binary words 8190

```

### 2026-12-25T15:10:13.555753+00:00 · python3 -IOB check.py

```text
dimension 1 sharp cap 1/4
dimension 2 sharp cap 8/27
dimension 3 sharp cap 81/256
dimension 4 sharp cap 1024/3125
dimension 5 sharp cap 15625/46656
binary words 8190

```
