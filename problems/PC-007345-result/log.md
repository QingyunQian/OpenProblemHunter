# PC-7345 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T14:25:14.761626+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Localization of gate contributions to higher-order OTOC fluctuations",
  "number": 7345,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-7345",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T14:25:49.561401+00:00 · Research note

Use a gate replacement to bound squared influences at arbitrary moment order by two one-sided Pauli propagation tails. The useful strip is narrow when the two typical fronts meet.

### 2026-12-25T14:27:07.567973+00:00 · Literature search and source review

```text
{
  "query": "Higher OTOC concentration and Haar circuit Pauli support propagation",
  "opened": [
    "https://arxiv.org/abs/2609.37890",
    "https://arxiv.org/abs/1705.08975"
  ],
  "finding": "The target is the location and higher-order dependence of the gate variance rather than the mean front."
}
```

### 2026-12-25T14:32:16.024213+00:00 · Write exploratory program

```text
from itertools import product
for L in [4,6,8]:
 for i in range(1,L):
    print(L,i,sum(1 for a,b in product(range(4),repeat=2) if b)/15)
    break
```

### 2026-12-25T14:32:16.057430+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "4 1 0.8\n6 1 0.8\n8 1 0.8\n",
  "stderr": ""
}
```

### 2026-12-25T14:33:54.738781+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T14:34:14.654431+00:00 · python3 -IB check.py

```text
exact support versus label walk, sizes 3 to 9, both parities, 15 layers

```

### 2026-12-25T14:34:24.915684+00:00 · python3 -IOB check.py

```text
exact support versus label walk, sizes 3 to 9, both parities, 15 layers

```
