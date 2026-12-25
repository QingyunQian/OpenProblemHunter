# PC-14166 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T08:40:46.818519+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Depth-uniform conditional-mutual-information decay for nonunital noisy circuits at weaker noise",
  "number": 14166,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-14166",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T08:40:46.818580+00:00 · Literature search and source review

```text
{
  "query": "Nonunital circuit sampling via strong noise, reset cluster expansions and polynomial-time sampling",
  "opened": [
    "https://arxiv.org/pdf/2612.01582",
    "https://arxiv.org/pdf/2610.00548"
  ],
  "finding": "Pu et al. give the reset expansion, connectedness and quasi-polynomial windows. The statistical mechanics sampler for depolarizing noise discusses extensions in its outlook."
}
```

### 2026-12-25T08:40:46.818651+00:00 · Research note

Use a per-vertex ratio for the connected-support gas instead of separate factorial coefficient estimates. Terminal factors only need the normalized observable residual, interior factors cost diamond norm. For a converse, output spins plus noisy edge parities on a subdivided square. Use two distant interior vertices and compare errors to a minimum disagreement configuration on dual contours.

### 2026-12-25T08:46:17.843880+00:00 · Research note

The conditional inference test can use output spins as the hidden assignment. Then errors on edges depend only on the flips during the five layers. Check a planar graph by exhaustive masks and a conservative contour constant.

### 2026-12-25T08:46:17.844394+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from fractions import Fraction as Q
from itertools import product
from math import e
for d in range(1,21):
    a=Q(1,2*(d+1))
    r=a*(1-a)**(d+1)/(1+a)**d
    check(r>1/(2*e*(d+1)))
    t=Q(0)
    for _ in range(8):
        t=r*(1+t)**d/(1-a)**(d+1)
        check(t<=a)
print('ratio bounds and tree recursion verified')
# Six spins in a free rectangular grid. Uniform vertex spins, with edge
# outputs corrupted by every possible edge mask. Verify the cut condition.
E=[(i,j) for i in range(6) for j in range(i+1,6) if j==i+3 or (j==i+1 and i//3==j//3)]
def cut(x):
    return sum((((x>>a)^(x>>b))&1)<<k for k,(a,b) in enumerate(E))
D={cut(x):x for x in range(32)}
check(len(D)==32)
count=0
for z in range(128):
    r=min(D,key=lambda u:(u^z).bit_count())
    for t in D:
        check((t&(r^z)).bit_count()*2<=t.bit_count())
    for x in range(64):
        check(cut(x)==cut(x^63))
    if (D[r]&1):
        count+=1
        check((r&z).bit_count()*2>=r.bit_count())
print('all 128 edge masks checked, endpoint failures',count)
# Exact conservative geometric bound at reset strength 2^-216
s=Q(4*2**15,2**27)
check(20*s/(1-s)**2<Q(1,4))
print('contour sum',20*s/(1-s)**2)
```

### 2026-12-25T08:49:03.510219+00:00 · Research note

Iterating the rational tree bound with no rounding exceeded the exploratory time limit because denominators grow exponentially. Instead verify its invariant endpoint exactly and use floating-point iterates only for illustration.

### 2026-12-25T08:49:03.519844+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from fractions import Fraction as Q
from itertools import product
from math import e
for d in range(1,21):
    a=Q(1,2*(d+1))
    r=a*(1-a)**(d+1)/(1+a)**d
    check(r>1/(2*e*(d+1)))
    check(r*(1+a)**d/(1-a)**(d+1)==a)
    t=0.
    for _ in range(8):
        t=float(r)*(1+t)**d/(1-float(a))**(d+1)
        check(t<=float(a)+1e-12)
print('ratio bounds and tree recursion verified')
# Six spins in a free rectangular grid. Uniform vertex spins, with edge
# outputs corrupted by every possible edge mask. Verify the cut condition.
E=[(i,j) for i in range(6) for j in range(i+1,6) if j==i+3 or (j==i+1 and i//3==j//3)]
def cut(x):
    return sum((((x>>a)^(x>>b))&1)<<k for k,(a,b) in enumerate(E))
D={cut(x):x for x in range(32)}
check(len(D)==32)
count=0
for z in range(128):
    r=min(D,key=lambda u:(u^z).bit_count())
    for t in D:
        check((t&(r^z)).bit_count()*2<=t.bit_count())
    for x in range(64):
        check(cut(x)==cut(x^63))
    if (D[r]&1):
        count+=1
        check((r&z).bit_count()*2>=r.bit_count())
print('all 128 edge masks checked, endpoint failures',count)
# Exact conservative geometric bound at reset strength 2^-216
s=Q(4*2**15,2**27)
check(20*s/(1-s)**2<Q(1,4))
print('contour sum',20*s/(1-s)**2)
```

### 2026-12-25T08:49:03.970331+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "ratio bounds and tree recursion verified\nall 128 edge masks checked, endpoint failures 56\ncontour sum 20480/1046529\n",
  "stderr": ""
}
```

### 2026-12-25T08:49:06.620362+00:00 · Import redacted Codex command export for this research task

```text
[
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-14166\nnote(14166,\\\"Iterating the rational tree bound with no rounding exceeded the exploratory time limit because denominators grow exponentially. Instead verify its invariant endpoint exactly and use floating-point iterates only for illustration.\\\")\ntest(14166,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom fractions import Fraction as Q\\\\nfrom itertools import product\\\\nfrom math import e\\\\nfor d in range(1,21):\\\\n    a=Q(1,2*(d+1))\\\\n    r=a*(1-a)**(d+1)/(1+a)**d\\\\n    check(r>1/(2*e*(d+1)))\\\\n    check(r*(1+a)**d/(1-a)**(d+1)==a)\\\\n    t=0.\\\\n    for _ in range(8):\\\\n        t=float(r)*(1+t)**d/(1-float(a))**(d+1)\\\\n        check(t<=float(a)+1e-12)\\\\nprint('ratio bounds and tree recursion verified')\\\\n# Six spins in a free rectangular grid. Uniform vertex spins, with edge\\\\n# outputs corrupted by every possible edge mask. Verify the cut condition.\\\\nE=[(i,j) for i in range(6) for j in range(i+1,6) if j==i+3 or (j==i+1 and i//3==j//3)]\\\\ndef cut(x):\\\\n    return sum((((x>>a)\"'^(x>>b))&1)<<k for k,(a,b) in enumerate(E))'\"\\\\nD={cut(x):x for x in range(32)}\\\\ncheck(len(D)==32)\\\\ncount=0\\\\nfor z in range(128):\\\\n    r=min(D,key=lambda u:(u\"'^z).bit_count())'\"\\\\n    for t in D:\\\\n        check((t&(r\"'^z)).bit_count()*2<=t.bit_count())'\"\\\\n    for x in range(64):\\\\n        check(cut(x)==cut(x\"'^63))'\"\\\\n    if (D[r]&1):\\\\n        count+=1\\\\n        check((r&z).bit_count()*2>=r.bit_count())\\\\nprint('all 128 edge masks checked, endpoint failures',count)\\\\n# Exact conservative geometric bound at reset strength 2\"'^-216'\"\\\\ns=Q(4*2**15,2**27)\\\\ncheck(20*s/(1-s)**2<Q(1,4))\\\\nprint('contour sum',20*s/(1-s)**2)\\\")\nPY",
    "exitCode": 0,
    "durationMs": 1801,
    "output": {
      "text": "14166 ratio bounds and tree recursion verified\nall 128 edge masks checked, endpoint failures 56\ncontour sum 20480/1046529\n \n",
      "truncated": false
    }
  }
]
```

### 2026-12-25T08:49:06.620695+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T08:49:07.219987+00:00 · python3 -IB check.py

```text
ratio bounds and tree recursion verified
all 128 edge masks checked, endpoint failures 56
contour sum 20480/1046529

```

### 2026-12-25T08:49:07.672819+00:00 · python3 -IOB check.py

```text
ratio bounds and tree recursion verified
all 128 edge masks checked, endpoint failures 56
contour sum 20480/1046529

```
