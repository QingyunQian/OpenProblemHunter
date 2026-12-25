# PC-4563 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T14:25:14.762633+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Real dimension of the set of dual-unitary brickwork gates with local dimensions q and r",
  "number": 4563,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-4563",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T14:40:36.733517+00:00 · Research note

In a basis controlled on the smaller wire, compare the off-diagonal blocks of ordinary unitarity and transpose unitarity to second order. Test cyclic shift against a simple diagonal unitary, using tangent directions supported on two separate pairs of controls.

### 2026-12-25T14:41:31.708174+00:00 · Literature search and source review

```text
{
  "query": "Dimension of dual unitaries, tangent spaces and two-qutrit classification",
  "opened": [
    "https://arxiv.org/abs/1509.06543",
    "https://arxiv.org/abs/2105.08022",
    "https://arxiv.org/pdf/2612.13676"
  ],
  "finding": "The recent two-qutrit result already refutes the dimension formula at q=r=3. Focus on generic controlled points at arbitrary sizes and an explicit second-order obstruction."
}
```

### 2026-12-25T14:41:31.711884+00:00 · Write exploratory program

```text
for q in (3,4,5,6,7):
 d=[1j**i for i in range(q)]
 print(q,[d[i-1]-d[(i+1)%q] for i in range(q)])
```

### 2026-12-25T14:41:31.917033+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "3 [(-1-1j), (2+0j), (-1+1j)]\n4 [(-0-2j), (2+0j), 2j, (-2+0j)]\n5 [(1-1j), (2+0j), 2j, (-2+0j), (-1-1j)]\n6 [0j, (2+0j), 2j, (-2+0j), (-0-2j), 0j]\n7 [(-1-1j), (2+0j), 2j, (-2+0j), (-0-2j), (2+0j), (-1+1j)]\n",
  "stderr": ""
}
```

### 2026-12-25T14:43:03.297880+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T14:43:03.558920+00:00 · python3 -IB check.py

```text
commutators q=3..9, all oriented triangle supports and four incidence graphs

```

### 2026-12-25T14:43:03.900204+00:00 · python3 -IOB check.py

```text
commutators q=3..9, all oriented triangle supports and four incidence graphs

```
