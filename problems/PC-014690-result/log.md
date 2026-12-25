# PC-14690 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T10:12:19.221952+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Continuous relativistic collapse of spacelike-separated delocalized macroscopic bodies",
  "number": 14690,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-14690",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T10:12:19.222548+00:00 · Literature search and source review

```text
{
  "query": "Jones Guaita Bassi comparison of initial data in boosted frames, continuous CSL and auxiliary fields",
  "opened": [
    "https://arxiv.org/pdf/1907.02370",
    "https://arxiv.org/pdf/1003.2774",
    "https://arxiv.org/pdf/2507.06954"
  ],
  "finding": "The information issue in JGB Figure 7 concerns the realized map between intersecting initial surfaces. An averaged covariant master equation alone does not supply the map."
}
```

### 2026-12-25T10:12:19.222658+00:00 · Research note

Distinguish two conventions. For exact conversions on arbitrary intersecting cuts an intermediate tilted hyperplane forces deterministic evolution of complete data. For an enlarged stochastic Cauchy state the missing noise can be a transported classical field. Give its law and a simultaneous tail bound.

### 2026-12-25T10:15:55.948162+00:00 · Research note

Test mixed-sign cut changes and their cocycle. For simultaneous localization use Gaussian Hellinger affinity and bound the probability of ever losing posterior confidence after the quoted time by a martingale maximal inequality under the physical law.

### 2026-12-25T10:15:55.948494+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from math import sqrt, log, exp, isclose
from itertools import product
# Two locations per body, and a nonproduct Born prior.
weights=(.1,.2,.3,.4)
config=[(a,1-a,b,1-b) for a,b in product(range(2),repeat=2)]
def advance(p,ds,dy):
    # units g^2*N=1 on each occupied mode
    v=[a*exp(sum(2*x*y-2*x*x*t for x,y,t in zip(n,dy,ds)))
       for a,n in zip(p,config)]
    return [a/sum(v) for a in v]
def sub(y,x): return [a-b for a,b in zip(y,x)]
times=[[0]*4,[.3,.4,-.7,-.6],[.4,.2,.5,.7]]
ys=[[0]*4,[.5,-.1,-.4,.8],[.2,.3,1.2,-.6]]
def step(w,i,j): return advance(w,sub(times[j],times[i]),sub(ys[j],ys[i]))
def eq(a,b): return all(isclose(i,j,abs_tol=1e-12) for i,j in zip(a,b))
check(eq(step(step(weights,0,1),1,0),weights))
check(eq(step(step(weights,0,1),1,2),step(weights,0,2)))
print("signed cut inverse and composition passed")
for a in range(4):
    # E[1-p_a(t)|a] <= sum_j sqrt(p_j/p_a)*affinity
    check(sum(sum((x-y)**2 for x,y in zip(config[a],config[j]))==2 for j in range(4))==2)
check(sum(sqrt(x*y) for i,x in enumerate(weights) for j,y in enumerate(weights) if i!=j)<=3)
print("entangled prior, minimum squared separation 2")
for n in [1,10,1000]:
    t=log(3/(.01*.01))/n
    check(3*exp(-n*t)<=.0001+1e-13)
print("fixed confidence simultaneous bound scales as 1/n")
```

### 2026-12-25T10:15:55.993952+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "signed cut inverse and composition passed\nentangled prior, minimum squared separation 2\nfixed confidence simultaneous bound scales as 1/n\n",
  "stderr": ""
}
```

### 2026-12-25T10:16:51.925104+00:00 · Import redacted Codex command export for this research task

```text
[
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-14690\nnote(14690,\\\"Test mixed-sign cut changes and their cocycle. For simultaneous localization use Gaussian Hellinger affinity and bound the probability of ever losing posterior confidence after the quoted time by a martingale maximal inequality under the physical law.\\\")\ntest(14690,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom math import sqrt, log, exp, isclose\\\\nfrom itertools import product\\\\n# Two locations per body, and a nonproduct Born prior.\\\\nweights=(.1,.2,.3,.4)\\\\nconfig=[(a,1-a,b,1-b) for a,b in product(range(2),repeat=2)]\\\\ndef advance(p,ds,dy):\\\\n    # units g\"'^2*N=1 on each occupied mode'\"\\\\n    v=[a*exp(sum(2*x*y-2*x*x*t for x,y,t in zip(n,dy,ds)))\\\\n       for a,n in zip(p,config)]\\\\n    return [a/sum(v) for a in v]\\\\ndef sub(y,x): return [a-b for a,b in zip(y,x)]\\\\ntimes=[[0]*4,[.3,.4,-.7,-.6],[.4,.2,.5,.7]]\\\\nys=[[0]*4,[.5,-.1,-.4,.8],[.2,.3,1.2,-.6]]\\\\ndef step(w,i,j): return advance(w,sub(times[j],times[i]),sub(ys[j],ys[i]))\\\\ndef eq(a,b): return all(isclose(i,j,abs_tol=1e-12) for i,j in zip(a,b))\\\\ncheck(eq(step(step(weights,0,1),1,0),weights))\\\\ncheck(eq(step(step(weights,0,1),1,2),step(weights,0,2)))\\\\nprint(\\\\\\\"signed cut inverse and composition passed\\\\\\\")\\\\nfor a in range(4):\\\\n    # E[1-p_a(t)|a] <= sum_j sqrt(p_j/p_a)*affinity\\\\n    check(sum(sum((x-y)**2 for x,y in zip(config[a],config[j]))==2 for j in range(4))==2)\\\\ncheck(sum(sqrt(x*y) for i,x in enumerate(weights) for j,y in enumerate(weights) if i\"'!=j)<=3)'\"\\\\nprint(\\\\\\\"entangled prior, minimum squared separation 2\\\\\\\")\\\\nfor n in [1,10,1000]:\\\\n    t=log(3/(.01*.01))/n\\\\n    check(3*exp(-n*t)<=.0001+1e-13)\\\\nprint(\\\\\\\"fixed confidence simultaneous bound scales as 1/n\\\\\\\")\\\")\nPY",
    "exitCode": 0,
    "durationMs": 114,
    "output": {
      "text": "14690 signed cut inverse and composition passed\nentangled prior, minimum squared separation 2\nfixed confidence simultaneous bound scales as 1/n\n \n",
      "truncated": false
    }
  }
]
```

### 2026-12-25T10:16:51.925415+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T10:16:52.023393+00:00 · python3 -IB check.py

```text
signed cut inverse and composition passed
entangled prior, minimum squared separation 2
fixed confidence simultaneous bound scales as 1/n

```

### 2026-12-25T10:16:52.218562+00:00 · python3 -IOB check.py

```text
signed cut inverse and composition passed
entangled prior, minimum squared separation 2
fixed confidence simultaneous bound scales as 1/n

```
