# PC-13371 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T05:41:57.402831+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Causal-loop certification with binary observed variables",
  "number": 13371,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-13371",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T05:41:57.403205+00:00 · Literature search and source review

```text
{
  "query": "affects and compatibility under intervention switches, irreducibility and loop inference",
  "opened": [
    "https://arxiv.org/abs/2109.12128",
    "https://arxiv.org/abs/2211.03593",
    "https://arxiv.org/abs/2606.20476"
  ],
  "finding": "Vilasini and Colbeck use observed d-separation and cross-regime switch identities. Grothus Lemma 3.12 treats present relations, leaving absences and restricted alphabets to be checked."
}
```

### 2026-12-25T05:41:57.403587+00:00 · Research note

Test whether a topological order is recognizable using only absences. Acyclicity forces each singleton intervention to leave any earlier joint marginal unchanged against interventions on the other earlier nodes. Therefore an admissible order transfers between alphabets. For sufficiency, add a common hidden parent and all forward arrows. Audit augmented switches via moral graphs after taking ancestors.

### 2026-12-25T05:42:13.543505+00:00 · Research note

In the ordered DAG enlarge each switch by edges to later uncut observations. Ancestors do not change. In the moralized ancestor graph any extra edge incident to a switch has a two-edge bypass through the unobserved parent. This validates the factorization test without using a mechanism that observes a hard-intervention flag.

### 2026-12-25T05:42:53.909963+00:00 · Write exploratory program

```text
# Enumerate all orderings of three nodes using possible singleton effects
from itertools import permutations, product
orders=list(permutations(range(3)))
hist={}
for mask in range(1<<6):
 edges=list(permutations(range(3),2))
 c=sum(all(p.index(a)<p.index(b) for i,(a,b) in enumerate(edges) if mask>>i&1) for p in orders)
 hist[c]=hist.get(c,0)+1
print(hist)
```

### 2026-12-25T05:42:53.946089+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "{6: 1, 3: 6, 2: 6, 0: 39, 1: 12}\n",
  "stderr": ""
}
```

### 2026-12-25T05:45:20.449421+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T05:45:20.541350+00:00 · python3 -IB check.py

```text
1056 augmented observed separation queries agree

```

### 2026-12-25T05:45:20.638018+00:00 · python3 -IOB check.py

```text
1056 augmented observed separation queries agree

```
