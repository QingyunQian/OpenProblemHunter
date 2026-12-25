# PC-12473 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T14:25:14.760560+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Convergence of resonant Fourier corrections to a circular billiard",
  "number": 12473,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-12473",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T14:25:49.560843+00:00 · Research note

Test q=3 and the first harmonic sin(2t) of the deformation. A high-frequency perturbation at second order probes the principal derivatives of the resonant projection. The action variation removes the unknown change in the orbit.

### 2026-12-25T14:27:07.567429+00:00 · Literature search and source review

```text
{
  "query": "High-order persistence of resonant caustics, convergence of the correction series, prior PC-12473 solutions",
  "opened": [
    "https://arxiv.org/pdf/2503.07488",
    "https://arxiv.org/abs/1706.07968"
  ],
  "finding": "Section 6.2 poses convergence. Approximation by tables with caustics does not establish convergence of the fixed-support Taylor correction."
}
```

### 2026-12-25T14:27:07.568040+00:00 · Write exploratory program

```text
from fractions import Fraction as F
from math import factorial
c=[]
for r in range(13):
 e=lambda j:F(3,2)**j/factorial(j)
 c.append((e(r)-int(r==0)-sum(e(j)*c[r-j] for j in range(1,r+1)))/3)
print(c)
```

### 2026-12-25T14:27:07.644139+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "[Fraction(0, 1), Fraction(1, 2), Fraction(1, 8), Fraction(-1, 16), Fraction(-5, 128), Fraction(7, 1280), Fraction(49, 5120), Fraction(53, 71680), Fraction(-443, 229376), Fraction(-1259, 2293760), Fraction(14201, 45875200), Fraction(26171, 144179200), Fraction(-7111, 230686720)]\n",
  "stderr": ""
}
```

### 2026-12-25T14:28:10.795261+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T14:28:10.891222+00:00 · python3 -IB check.py

```text
impact multiplier i, quotient and step-three differences through degree 18

```

### 2026-12-25T14:28:11.164151+00:00 · python3 -IOB check.py

```text
impact multiplier i, quotient and step-three differences through degree 18

```
