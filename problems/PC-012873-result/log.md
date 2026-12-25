# PC-12873 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T14:25:14.762781+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Does the path graph need the most connected blocks to form a unitary design?",
  "number": 12873,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-12873",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T14:36:09.438766+00:00 · Research note

Relative CP error cannot be tested by treating a swap as positive. Instead pinch with local two-copy Haar twirls and test all local symmetry signs. In prefix parity variables this is an Ising heat-bath chain. A schedule-specific lower bound must handle disjoint-gate reordering.

### 2026-12-25T14:36:09.439103+00:00 · Write exploratory program

```text
from fractions import Fraction as F
for q in (2,3,4,8):
 a,b=q*(q+1)//2,q*(q-1)//2
 gamma=1-F(2*q,1+q*q)
 assert F(a*a-b*b,a*a+b*b)==1-gamma
 print(q,gamma,1/gamma)
```

### 2026-12-25T14:36:09.529884+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "2 1/5 5\n3 2/5 5/2\n4 9/17 17/9\n8 49/65 65/49\n",
  "stderr": ""
}
```

### 2026-12-25T14:36:53.057848+00:00 · Literature search and source review

```text
{
  "query": "Graph sampled connections and recent relative two-design results, cumulative parity and Glauber dynamics",
  "opened": [
    "https://arxiv.org/pdf/2510.23726",
    "https://arxiv.org/pdf/2612.34759",
    "https://arxiv.org/abs/2612.39505"
  ],
  "finding": "Conjecture 4 and Appendix B ask for the optimized count. The cumulative parity mapping appears in Appendix C.3 of the 1D brickwork paper. The missing-site correction and the block scheduling argument here concern i.i.d. edge draws."
}
```

### 2026-12-25T14:36:53.058129+00:00 · Research note

A naive cover argument loses a log factor. Use the down-set of first unused occurrences. A failed layered cover has disjoint vertical gaps connected by backwards causal paths. Coarsen times to edge-count buckets and count the paths with long jumps explicitly.

### 2026-12-25T14:39:45.033518+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T14:39:45.267572+00:00 · python3 -IB check.py

```text
parity and sine checks, 2187 schedules and swap lower bounds

```

### 2026-12-25T14:39:45.629626+00:00 · python3 -IOB check.py

```text
parity and sine checks, 2187 schedules and swap lower bounds

```
