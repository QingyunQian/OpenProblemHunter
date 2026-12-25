# PC-10272 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T11:55:01.989040+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Exact EPR2 local content of Scarani's one-parameter family of two-qutrit states",
  "number": 10272,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-10272",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T11:55:01.989383+00:00 · Literature search and source review

```text
{
  "query": "Scarani projective two-qutrit local content, Renner full nonlocality, Lobo projective versus general operations",
  "opened": [
    "https://arxiv.org/pdf/0712.2307",
    "https://arxiv.org/pdf/2604.26605",
    "https://inspirehep.net/files/fbbfb18b81253b063cc94f67bd7bb095",
    "https://github.com/OpenRSI-Foundation/physics-commons/issues/7546"
  ],
  "finding": "The projective-measurement question is stricter than allowing POVMs or local conversion. My PC-10271 result covers the degenerate maximum. The new case is the unique-maximum side."
}
```

### 2026-12-25T11:55:01.989451+00:00 · Research note

Use repeated real rank-one basis splits. The squared slope satisfies x_next=1+2x/gamma^2. The terminal set must be kept small without postselecting. Round angles on a fine circle first and then switch to a coarser grid. At criticality the branch angle approaches pi/4, so its late rounding errors have a summable square.

### 2026-12-25T11:55:19.817834+00:00 · Research note

Sharper observation. The forbidden vector lies in the radial plane. An angular perturbation changes its amplitude quadratically, giving fourth-power probability divided by one plus squared slope. A single grid now works even at gamma squared equal to two.

### 2026-12-25T11:55:19.818386+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from math import sin,cos,sqrt,atan2,pi
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def vec(r,t): return (r*cos(t),r*sin(t),1.)
for g in (1.01,1.25,sqrt(2)):
    s=0.
    for layer in range(400):
        t=pi*layer/27
        r=sqrt(s)
        m=sqrt(s+g*g)
        w=[x/m for x in (r*cos(t),r*sin(t),g)]
        v=[-sin(t),cos(t),0]
        bad=(g*cos(t)/m,g*sin(t)/m,-r/m)
        B=[bad]+[[(x+k*y)/sqrt(2) for x,y in zip(w,v)] for k in (-1,1)]
        check(all(abs(dot(u,z)-int(i==j))<1e-12 for i,u in enumerate(B) for j,z in enumerate(B)))
        for e in (.01,-.21,.3):
            q=vec(r,t+e)
            p=dot(bad,(q[0],q[1],g))**2/((2+g*g)*(1+s))
            check(p<=e**4/(4*(1+s))+1e-26)
        s=1+2*s/(g*g)
        for x in B[1:]:
            check(abs((x[0]**2+x[1]**2)/x[2]**2/s-1)<1e-12)
    check(s>=399.99)
    print("400 split levels verified at gamma %.8f"%g)
# Conservative rational envelope using pi^4<100, H_n<=1+ceil(log_2 n).
from fractions import Fraction as F
for M in [16,64,256,1024]:
    N=M**4
    bound=F(50*(1+(N-1).bit_length()),M**3)+F(2*M,N+1)
    check(bound<1)
    print("M",M,"upper envelope %.9g"%bound)
```

### 2026-12-25T11:55:20.100082+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "400 split levels verified at gamma 1.01000000\n400 split levels verified at gamma 1.25000000\n400 split levels verified at gamma 1.41421356\nM 16 upper envelope 0.208007805\nM 64 upper envelope 0.00477600098\nM 256 upper envelope 9.84668732e-05\nM 1024 upper envelope 1.91107392e-06\n",
  "stderr": ""
}
```

### 2026-12-25T11:56:01.304477+00:00 · Import redacted Codex command export for this research task

```text
[
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-10272\nnote(10272,\\\"Sharper observation. The forbidden vector lies in the radial plane. An angular perturbation changes its amplitude quadratically, giving fourth-power probability divided by one plus squared slope. A single grid now works even at gamma squared equal to two.\\\")\ntest(10272,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom math import sin,cos,sqrt,atan2,pi\\\\ndef dot(a,b):return sum(x*y for x,y in zip(a,b))\\\\ndef vec(r,t): return (r*cos(t),r*sin(t),1.)\\\\nfor g in (1.01,1.25,sqrt(2)):\\\\n    s=0.\\\\n    for layer in range(400):\\\\n        t=pi*layer/27\\\\n        r=sqrt(s)\\\\n        m=sqrt(s+g*g)\\\\n        w=[x/m for x in (r*cos(t),r*sin(t),g)]\\\\n        v=[-sin(t),cos(t),0]\\\\n        bad=(g*cos(t)/m,g*sin(t)/m,-r/m)\\\\n        B=[bad]+[[(x+k*y)/sqrt(2) for x,y in zip(w,v)] for k in (-1,1)]\\\\n        check(all(abs(dot(u,z)-int(i==j))<1e-12 for i,u in enumerate(B) for j,z in enumerate(B)))\\\\n        for e in (.01,-.21,.3):\\\\n            q=vec(r,t+e)\\\\n            p=dot(bad,(q[0],q[1],g))**2/((2+g*g)*(1+s))\\\\n            check(p<=e**4/(4*(1+s))+1e-26)\\\\n        s=1+2*s/(g*g)\\\\n        for x in B[1:]:\\\\n            check(abs((x[0]**2+x[1]**2)/x[2]**2/s-1)<1e-12)\\\\n    check(s>=399.99)\\\\n    print(\\\\\\\"400 split levels verified at gamma %.8f\\\\\\\"%g)\\\\n# Conservative rational envelope using pi\"'^4<100, H_n<=1+ceil(log_2 n).'\"\\\\nfrom fractions import Fraction as F\\\\nfor M in [16,64,256,1024]:\\\\n    N=M**4\\\\n    bound=F(50*(1+(N-1).bit_length()),M**3)+F(2*M,N+1)\\\\n    check(bound<1)\\\\n    print(\\\\\\\"M\\\\\\\",M,\\\\\\\"upper envelope %.9g\\\\\\\"%bound)\\\")\nPY",
    "exitCode": 0,
    "durationMs": 1089,
    "output": {
      "text": "10272 400 split levels verified at gamma 1.01000000\n400 split levels verified at gamma 1.25000000\n400 split levels verified at gamma 1.41421356\nM 16 upper envelope 0.208007805\nM 64 upper envelope 0.00477600098\nM 256 upper envelope 9.84668732e-05\nM 1024 upper envelope 1.91107392e-06\n \n",
      "truncated": false
    }
  }
]
```

### 2026-12-25T11:56:01.304755+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T11:56:01.465244+00:00 · python3 -IB check.py

```text
400 split levels verified at gamma 1.01000000
400 split levels verified at gamma 1.25000000
400 split levels verified at gamma 1.41421356
M 16 upper envelope 0.208007805
M 64 upper envelope 0.00477600098
M 256 upper envelope 9.84668732e-05
M 1024 upper envelope 1.91107392e-06

```

### 2026-12-25T11:56:01.835173+00:00 · python3 -IOB check.py

```text
400 split levels verified at gamma 1.01000000
400 split levels verified at gamma 1.25000000
400 split levels verified at gamma 1.41421356
M 16 upper envelope 0.208007805
M 64 upper envelope 0.00477600098
M 256 upper envelope 9.84668732e-05
M 1024 upper envelope 1.91107392e-06

```
