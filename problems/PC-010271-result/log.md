# PC-10271 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T11:53:13.105545+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Local content (EPR2) of partially entangled pure two-qudit states under projective measurements",
  "number": 10271,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-10271",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T11:53:13.105888+00:00 · Literature search and source review

```text
{
  "query": "EPR2 local content degenerate leading Schmidt coefficient Hardy ladder projective measurements monotonicity entanglement entropy",
  "opened": [
    "https://arxiv.org/abs/1204.2982",
    "https://arxiv.org/pdf/2604.26605",
    "https://arxiv.org/pdf/0712.2307"
  ],
  "finding": "Portmann, Branciard and Gisin solve the projective qubit case. Renner et al. give a selected-outcome lower bound. Scarani gives a two-qutrit family."
}
```

### 2026-12-25T11:53:13.105944+00:00 · Research note

A full-support input basis steers to the leading Schmidt subspace by repeated exact implications. Restrict the whole local fraction to the first two axes. For a lower bound normalize the positive parts of a signed diagonal witness over all outcomes instead of selecting a single pair.

### 2026-12-25T11:53:33.485136+00:00 · Research note

Use rational reflection bases and their unions to check pointwise and normalization inequalities. Compare two full-rank qutrit entropies via integer powers, without evaluating logarithms.

### 2026-12-25T11:53:33.495841+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from fractions import Fraction as F
from itertools import product
# Compare entropy exactly by exponentiating the difference to a common power.
# A=(99,99,2)/200 and B=(5,1,1)/7.
K=1400
def exp_H(v):
    out=F(1)
    for a in v:
        out*=F(sum(v),a)**(K*a//sum(v))
    return out
check(exp_H([99,99,2])<exp_H([5,1,1]))
print("strict full-rank entropy reversal certified")
# Householder projective bases and their half-weight union as a POVM.
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def basis(t):
    return [[int(i==j)-F(2*x*y,dot(t,t)) for j,y in enumerate(t)]
            for i,x in enumerate(t)]
s=[8,3,2,1]
def score(x):return max(0,s[0]*x[0]**2-sum(z*v*v for z,v in zip(s[1:],x[1:])))
tests=0
for t in product((1,2),repeat=4):
    for w in product((1,3),repeat=4):
        a=basis(t)+basis(w)
        norm=sum(map(score,a))/2
        check(norm>=s[0]-sum(s[1:]))
        for x,y in product(a,repeat=2):
            check(sum(z*u*v for z,u,v in zip(s,x,y))**2>=score(x)*score(y))
            tests+=1
print(tests,"rank-one pair inequalities")
# Normalized D^r propagation suppresses every subleading component.
for r in [2,8,30]:
    for j in range(1,4):
        check(F(s[j]**(2*r),sum(x**(2*r) for x in s))<=F(3,8)**(2*r))
print("steering-ratio checks OK")
```

### 2026-12-25T11:53:37.604442+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "strict full-rank entropy reversal certified\n16384 rank-one pair inequalities\nsteering-ratio checks OK\n",
  "stderr": ""
}
```

### 2026-12-25T11:54:13.022193+00:00 · Import redacted Codex command export for this research task

```text
[
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-10271\nnote(10271,\\\"Use rational reflection bases and their unions to check pointwise and normalization inequalities. Compare two full-rank qutrit entropies via integer powers, without evaluating logarithms.\\\")\ntest(10271,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom fractions import Fraction as F\\\\nfrom itertools import product\\\\n# Compare entropy exactly by exponentiating the difference to a common power.\\\\n# A=(99,99,2)/200 and B=(5,1,1)/7.\\\\nK=1400\\\\ndef exp_H(v):\\\\n    out=F(1)\\\\n    for a in v:\\\\n        out*=F(sum(v),a)**(K*a//sum(v))\\\\n    return out\\\\ncheck(exp_H([99,99,2])<exp_H([5,1,1]))\\\\nprint(\\\\\\\"strict full-rank entropy reversal certified\\\\\\\")\\\\n# Householder projective bases and their half-weight union as a POVM.\\\\ndef dot(x,y):return sum(a*b for a,b in zip(x,y))\\\\ndef basis(t):\\\\n    return [[int(i==j)-F(2*x*y,dot(t,t)) for j,y in enumerate(t)]\\\\n            for i,x in enumerate(t)]\\\\ns=[8,3,2,1]\\\\ndef score(x):return max(0,s[0]*x[0]**2-sum(z*v*v for z,v in zip(s[1:],x[1:])))\\\\ntests=0\\\\nfor t in product((1,2),repeat=4):\\\\n    for w in product((1,3),repeat=4):\\\\n        a=basis(t)+basis(w)\\\\n        norm=sum(map(score,a))/2\\\\n        check(norm>=s[0]-sum(s[1:]))\\\\n        for x,y in product(a,repeat=2):\\\\n            check(sum(z*u*v for z,u,v in zip(s,x,y))**2>=score(x)*score(y))\\\\n            tests+=1\\\\nprint(tests,\\\\\\\"rank-one pair inequalities\\\\\\\")\\\\n# Normalized D\"'^r propagation suppresses every subleading component.'\"\\\\nfor r in [2,8,30]:\\\\n    for j in range(1,4):\\\\n        check(F(s[j]**(2*r),sum(x**(2*r) for x in s))<=F(3,8)**(2*r))\\\\nprint(\\\\\\\"steering-ratio checks OK\\\\\\\")\\\")\nPY",
    "exitCode": 0,
    "durationMs": 4695,
    "output": {
      "text": "10271 strict full-rank entropy reversal certified\n16384 rank-one pair inequalities\nsteering-ratio checks OK\n \n",
      "truncated": false
    }
  }
]
```

### 2026-12-25T11:54:13.031623+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T11:54:16.966676+00:00 · python3 -IB check.py

```text
strict full-rank entropy reversal certified
16384 rank-one pair inequalities
steering-ratio checks OK

```

### 2026-12-25T11:54:21.268259+00:00 · python3 -IOB check.py

```text
strict full-rank entropy reversal certified
16384 rank-one pair inequalities
steering-ratio checks OK

```
