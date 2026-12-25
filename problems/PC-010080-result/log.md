# PC-10080 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T14:25:14.761367+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Which hydrodynamic component grows in a nonvacuum quantum Euler cascade?",
  "number": 10080,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-10080",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T14:25:49.561501+00:00 · Research note

Examine the high-frequency half-wave and its conjugate over a short interval. Check whether the constructed Fourier support avoids reflected frequencies.

### 2026-12-25T14:27:07.567884+00:00 · Literature search and source review

```text
{
  "query": "Quantum Euler component growth, Wiener estimates and diffusion in a finite cubic resonant system",
  "opened": [
    "https://arxiv.org/pdf/2410.21080",
    "https://arxiv.org/pdf/0808.1742"
  ],
  "finding": "Use the finite cascade building blocks from Propositions 2.1 and 2.2 in the latter, then separate mirrored copies by a generic translation. No quantitative cost bound in the target growth factor is requested."
}
```

### 2026-12-25T14:29:29.732173+00:00 · Write exploratory program

```text
from itertools import product
L=[(0,0),(1,0),(0,2),(1,2)]
for h in range(1,20):
 M=[(a+h,b+2*h) for a,b in L]
 S=M+[(-a,-b)for a,b in M]+[(0,0)]
 bad=sum(1 for x,y,z in product(range(9),repeat=3) if len({x,y,z})==3 and len({x//4,y//4,z//4})>1 and sum((S[x][j]-S[y][j])*(S[z][j]-S[y][j]) for j in range(2))==0)
 if not bad:print("no mixed right triples at",h,2*h);break
```

### 2026-12-25T14:29:29.819503+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "no mixed right triples at 1 2\n",
  "stderr": ""
}
```

### 2026-12-25T14:30:50.681455+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T14:30:50.785630+00:00 · python3 -IB check.py

```text
mirrored rectangle closure, no mixed triples, free phases and splitting passed

```

### 2026-12-25T14:30:51.000709+00:00 · python3 -IOB check.py

```text
mirrored rectangle closure, no mixed triples, free phases and splitting passed

```
