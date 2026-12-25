# PC-15471 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T10:22:45.671289+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Classical sampling cost of concordant circuits as a function of basis ambiguity",
  "number": 15471,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-15471",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T10:22:45.671633+00:00 · Literature search and source review

```text
{
  "query": "concordant computation exact simulation, unknown conditional degeneracies, basis ambiguity and sampling complexity",
  "opened": [
    "https://arxiv.org/pdf/2510.03225",
    "https://arxiv.org/pdf/1507.07196"
  ],
  "finding": "The first paper's Remark 3 asks for a graded bound; LBF failure does not itself show sampling hardness. The earlier work makes exact arithmetic an important issue."
}
```

### 2026-12-25T10:22:45.671691+00:00 · Research note

Outlier viewpoint. At most A of D input columns need not be product labels in the correct output axes. Two fits to more than D-D/d columns have d-1 common axes per site. Propagate approximate projectors with linear, not square-root, error loss. A Hall threshold yields an exact allowed permutation without detecting true zeros.

### 2026-12-25T10:23:33.095970+00:00 · Research note

A more efficient extraction uses support counts for approximate local lines. Bad labels occupy fewer than m=D/d slots. For any far line, its common suffix approximation must fit inside at most floor((m-1)/2) suffixes. Use the matrix residual on the pure column projector to preserve linear precision. Include the entry-access lower bound separately from succinct gates.

### 2026-12-25T10:23:33.096318+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from fractions import Fraction as F
from itertools import product
def rot(x,y):
    return [(x,y),(-y,x)]
axes=[rot(F(1),F(0)),rot(F(3,5),F(4,5)),rot(F(5,13),F(12,13))]
def line(v):
    return tuple(x*y for x in v for y in v)
def passing(cols):
    return {line(v) for v in cols if 2*sum(line(w)==line(v) for w in cols)>len(cols)//2}
for m in (2,4,8):
    tests=0
    for circuit in product(range(3),repeat=m):
        counts=[circuit.count(i) for i in range(3)]
        dominant=max(counts)
        cols=sum((axes[i] for i in circuit),[])
        if 2*(m-dominant)<m:
            check(passing(cols)==set(map(line,axes[counts.index(dominant)])))
            tests+=1
    example=[0]*(m//2)+[1]*(m//2)
    check(not passing(sum((axes[i] for i in example),[])))
    print("contexts",m,"strict",tests,"equal-split ambiguity verified")
# Simulate removing weak edges from a doubly stochastic transition.
# The actual squared overlaps can be arbitrarily small.
for size in (3,5,9):
    den=1000001
    T=[[F(int(i==j),den)+F(den-1,den)*int((i+2)%size==j)
        for j in range(size)] for i in range(size)]
    g=[[x>F(1,2*size**2) for x in row] for row in T]
    for bits in range(1,1<<size):
        covered=sum(any(bits>>i&1 and g[i][j] for i in range(size)) for j in range(size))
        check(covered>=bits.bit_count())
    print("Hall subsets passed",size)
for d in range(2,12):
    for m in range(1,30):
        for bad in range(m):
            check(sum(x<=m/2 for x in [m-bad]+[m]*(d-1))<=1)
            r=m//2+1
            check(r*(1-F(1,2*d*m)) > bad//2)
print("Bessel slack ok")
```

### 2026-12-25T10:23:46.701085+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "contexts 2 strict 3 equal-split ambiguity verified\ncontexts 4 strict 27 equal-split ambiguity verified\ncontexts 8 strict 1731 equal-split ambiguity verified\nHall subsets passed 3\nHall subsets passed 5\nHall subsets passed 9\nBessel slack ok\n",
  "stderr": ""
}
```

### 2026-12-25T10:25:09.908310+00:00 · Import redacted Codex command export for this research task

```text
[
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-15471\nnote(15471,\\\"A more efficient extraction uses support counts for approximate local lines. Bad labels occupy fewer than m=D/d slots. For any far line, its common suffix approximation must fit inside at most floor((m-1)/2) suffixes. Use the matrix residual on the pure column projector to preserve linear precision. Include the entry-access lower bound separately from succinct gates.\\\")\ntest(15471,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom fractions import Fraction as F\\\\nfrom itertools import product\\\\ndef rot(x,y):\\\\n    return [(x,y),(-y,x)]\\\\naxes=[rot(F(1),F(0)),rot(F(3,5),F(4,5)),rot(F(5,13),F(12,13))]\\\\ndef line(v):\\\\n    return tuple(x*y for x in v for y in v)\\\\ndef passing(cols):\\\\n    return {line(v) for v in cols if 2*sum(line(w)==line(v) for w in cols)>len(cols)//2}\\\\nfor m in (2,4,8):\\\\n    tests=0\\\\n    for circuit in product(range(3),repeat=m):\\\\n        counts=[circuit.count(i) for i in range(3)]\\\\n        dominant=max(counts)\\\\n        cols=sum((axes[i] for i in circuit),[])\\\\n        if 2*(m-dominant)<m:\\\\n            check(passing(cols)==set(map(line,axes[counts.index(dominant)])))\\\\n            tests+=1\\\\n    example=[0]*(m//2)+[1]*(m//2)\\\\n    check(not passing(sum((axes[i] for i in example),[])))\\\\n    print(\\\\\\\"contexts\\\\\\\",m,\\\\\\\"strict\\\\\\\",tests,\\\\\\\"equal-split ambiguity verified\\\\\\\")\\\\n# Simulate removing weak edges from a doubly stochastic transition.\\\\n# The actual squared overlaps can be arbitrarily small.\\\\nfor size in (3,5,9):\\\\n    den=1000001\\\\n    T=[[F(int(i==j),den)+F(den-1,den)*int((i+2)%size==j)\\\\n        for j in range(size)] for i in range(size)]\\\\n    g=[[x>F(1,2*size**2) for x in row] for row in T]\\\\n    for bits in range(1,1<<size):\\\\n        covered=sum(any(bits>>i&1 and g[i][j] for i in range(size)) for j in range(size))\\\\n        check(covered>=bits.bit_count())\\\\n    print(\\\\\\\"Hall subsets passed\\\\\\\",size)\\\\nfor d in range(2,12):\\\\n    for m in range(1,30):\\\\n        for bad in range(m):\\\\n            check(sum(x<=m/2 for x in [m-bad]+[m]*(d-1))<=1)\\\\n            r=m//2+1\\\\n            check(r*(1-F(1,2*d*m)) > bad//2)\\\\nprint(\\\\\\\"Bessel slack ok\\\\\\\")\\\")\nPY",
    "exitCode": 0,
    "durationMs": 13757,
    "output": {
      "text": "15471 contexts 2 strict 3 equal-split ambiguity verified\ncontexts 4 strict 27 equal-split ambiguity verified\ncontexts 8 strict 1731 equal-split ambiguity verified\nHall subsets passed 3\nHall subsets passed 5\nHall subsets passed 9\nBessel slack ok\n \n",
      "truncated": false
    }
  }
]
```

### 2026-12-25T10:25:09.918991+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T10:25:22.688810+00:00 · python3 -IB check.py

```text
contexts 2 strict 3 equal-split ambiguity verified
contexts 4 strict 27 equal-split ambiguity verified
contexts 8 strict 1731 equal-split ambiguity verified
Hall subsets passed 3
Hall subsets passed 5
Hall subsets passed 9
Bessel slack ok

```

### 2026-12-25T10:25:30.350791+00:00 · python3 -IOB check.py

```text
contexts 2 strict 3 equal-split ambiguity verified
contexts 4 strict 27 equal-split ambiguity verified
contexts 8 strict 1731 equal-split ambiguity verified
Hall subsets passed 3
Hall subsets passed 5
Hall subsets passed 9
Bessel slack ok

```
