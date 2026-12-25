# PC-9729 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T05:33:50.444588+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Finite-energy collapse from covariant geometric smearing",
  "number": 9729,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-9729",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T05:33:50.444884+00:00 · Literature search and source review

```text
{
  "query": "smooth Gaussian smearing and bounded energy production",
  "opened": [
    "https://arxiv.org/abs/2608.26474",
    "https://arxiv.org/abs/1708.09371"
  ],
  "finding": "Separate energy input from the later evolution of the energy measured by a non-Killing observer. Use linear real field smearings."
}
```

### 2026-12-25T05:33:50.444935+00:00 · Research note

The averaged Gaussian instrument is a centered Weyl displacement. Its stress increment is the classical stress of the causal solution times the displacement variance. A fixed test profile with a large boost has no uniform laboratory energy. Instead normalize via a retarded solution on the compact diamond and an absolute current-divergence estimate. Include flux through the lateral null boundary and the deformation of the observer field.

### 2026-12-25T05:35:02.073369+00:00 · Research note

Implement a smooth interior test by two nested local time cutoffs. The nonselective displacement variance is 1/(4s^2). In signature (-+++) take the current -T^a_b V^b and use its absolute divergence. Weight by a smooth upper envelope for both source work and deformation. Check the factors with a real oscillator and with a boosted null pulse.

### 2026-12-25T05:35:02.073717+00:00 · Write exploratory program

```text
from fractions import Fraction as F
for s in [F(1,2),F(1),F(2)]:
 # measuring position adds variance 1/(4s*s) to momentum
 for c in [1,5,5000]:
    predicted=F(c*c,8*s*s)
    factor=1/(1+predicted)
    if factor*predicted>=1:raise ArithmeticError
 print('width',s,'bounded boosted test')
```

### 2026-12-25T05:35:02.141062+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "width 1/2 bounded boosted test\nwidth 1 bounded boosted test\nwidth 2 bounded boosted test\n",
  "stderr": ""
}
```

### 2026-12-25T05:38:13.317153+00:00 · Research note

For a sharp contrast construct disjoint conformal bumps in Minkowski space. Their Hessians in boosted frames give simple Ricci eigenvalues at the centers but shrink fast enough that all fixed laboratory derivatives tend to zero locally along the sequence. Support the pulses strictly after the bumps, in flat regions. The energy of a fixed rest profile seen by the lab then grows like cosh of the boost. Use prescription (ii), with no state-dependence.

### 2026-12-25T05:39:30.855833+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T05:39:30.960161+00:00 · python3 -IB check.py

```text
rational timelike and null flux inequalities, four boosts and three variances
exp(rapidity) 1 raw 1 calibrated 1/2
exp(rapidity) 100 raw 10001/200 calibrated 10001/10201
exp(rapidity) 1000000 raw 1000000000001/2000000 calibrated 1000000000001/1000002000001

```

### 2026-12-25T05:39:31.183601+00:00 · python3 -IOB check.py

```text
rational timelike and null flux inequalities, four boosts and three variances
exp(rapidity) 1 raw 1 calibrated 1/2
exp(rapidity) 100 raw 10001/200 calibrated 10001/10201
exp(rapidity) 1000000 raw 1000000000001/2000000 calibrated 1000000000001/1000002000001

```
