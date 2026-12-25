# PC-12068 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T05:33:50.445134+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Dynamical vacuum subtraction for a flash model on curved spacetime",
  "number": 12068,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-12068",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T05:33:50.445187+00:00 · Literature search and source review

```text
{
  "query": "dynamical vacuum subtraction, finite history rule, curved spacetime",
  "opened": [
    "https://arxiv.org/abs/2610.10980",
    "https://arxiv.org/abs/1708.09371"
  ],
  "finding": "Eq. (19) gives the affine correction. The projections must use the full histories of Eqs. (43) through (45)."
}
```

### 2026-12-25T05:33:50.445230+00:00 · Research note

Test a reference mixture containing a common state dark for all possible probe settings. Replace only that component by a variable positive input. The correction can then be realized as an ordinary active branch plus an inert one. A first-flash restart of the subtraction on a normalized branch would give a different law. Use smooth local spectral cutoffs on commuting probes to make a dark state in a Hadamard representation.

### 2026-12-25T05:33:50.445259+00:00 · Write exploratory program

```text
from fractions import Fraction as F
from itertools import product
# One passive weight 1/3 and dark reference component 2/3.
p=F(2,5)
for n in range(1,6):
 mass=0
 for bits in product((0,1),repeat=n):
    j=sum(bits);ordinary=p**j*(1-p)**(n-j)
    dvs=ordinary-F(1,3)*ordinary+F(1,3)*(j==0)
    mass+=dvs
 print(n,mass, 'posterior active given no hits',2*(1-p)**n/(1+2*(1-p)**n))
print('naive restart minus correct conditional hit after the first hit',-p/3)
```

### 2026-12-25T05:33:50.504116+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "1 1 posterior active given no hits 6/11\n2 1 posterior active given no hits 18/43\n3 1 posterior active given no hits 54/179\n4 1 posterior active given no hits 162/787\n5 1 posterior active given no hits 486/3611\nnaive restart minus correct conditional hit after the first hit -2/15\n",
  "stderr": ""
}
```

### 2026-12-25T05:34:41.837709+00:00 · Research note

Add a different construction with linear Weyl pulses. A finite array of pairwise spacelike regions with arbitrarily many probes per region admits simultaneous commuting field readouts. Use compact spectral windows for a reference and a signal state. Bound the total squared strengths per cell. A strict likelihood ratio on each clicked history then dominates the vacuum contribution including all silent factors. This also avoids a spacelike propagation assumption about nonlinear apparatus couplings.

### 2026-12-25T05:34:41.838015+00:00 · Write exploratory program

```text
from fractions import Fraction as F
# z in [2,3] vs [0,1], sum angles squared <= 1/100.
# sin(2a) >= (2-8a^2/6)a, and silent product >=1-9/100
print((2-F(8,600))**2*F(91,100))
if (2-F(8,600))**2*F(91,100)<=1:raise ValueError()
```

### 2026-12-25T05:34:41.899778+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "2020291/562500\n",
  "stderr": ""
}
```

### 2026-12-25T05:36:12.714375+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T05:36:12.790305+00:00 · python3 -IB check.py

```text
two switch settings, all histories positive or zero, remote marginal invariant
11 exact posterior updates for the split reference

```

### 2026-12-25T05:36:13.007525+00:00 · python3 -IOB check.py

```text
two switch settings, all histories positive or zero, remote marginal invariant
11 exact posterior updates for the split reference

```
