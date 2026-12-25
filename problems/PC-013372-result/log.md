# PC-13372 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T05:41:57.403412+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "The conical-spacetime causal-loop obstruction under σ- or p-separation",
  "number": 13372,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-13372",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T05:41:57.403548+00:00 · Literature search and source review

```text
{
  "query": "affects and compatibility under intervention switches, irreducibility and loop inference",
  "opened": [
    "https://arxiv.org/abs/2109.12128",
    "https://arxiv.org/abs/2211.03593",
    "https://arxiv.org/abs/2606.20476"
  ],
  "finding": "Vilasini and Colbeck use observed d-separation and cross-regime switch identities. Grothus Lemma 3.12 treats present relations, leaving absences and restricted alphabets to be checked."
}
```

### 2026-12-25T05:41:57.403629+00:00 · Research note

An irredundant contributor to the common future of any remaining set cannot affect any others in that set, including background interventions. Peel this sink recursively. This needs no separation theorem on the cyclic graph. For actual mechanisms with support preservation, use finite auxiliary labels so hard intervention can be detected except on a small collision event, then correct that event by exact residual probabilities.

### 2026-12-25T05:41:57.403661+00:00 · Literature search and source review

```text
{
  "query": "postselected teleportation, cyclic causal models and interventions",
  "opened": [
    "https://arxiv.org/abs/2502.04168"
  ],
  "finding": "The paper distinguishes observations from extra intervention semantics. Specify hard replacements of measure-and-copy vertices and test positivity on a common acyclic cut."
}
```

### 2026-12-25T05:42:13.543846+00:00 · Research note

For a fixed intervention prefix J, the event that all forced sites mismatch their secret tags has near-unit conditional mass averaged over prefixes. Its contribution to each positive prefix approaches that prefix probability. The remaining contributions use smaller recognized sets. Support under additionally fixing a realized outcome is the exact requirement to prevent negative residuals. Verify with a strongly confounded law whose probabilities violate the untagged instrumental bound.

### 2026-12-25T05:42:53.849814+00:00 · Literature search and source review

```text
{
  "query": "sigma separation and structural solvability, finite observed vertex convention",
  "opened": [
    "https://arxiv.org/abs/1611.06221",
    "https://arxiv.org/abs/2502.04168"
  ],
  "finding": "Use stable hard interventions in uniquely solvable SCMs and label-only observed outputs in cut networks. A forced branch replaces the observed POVM effect by identity, so realized support is inherited."
}
```

### 2026-12-25T05:42:53.850211+00:00 · Write exploratory program

```text
from fractions import Fraction as F
# Binary pair. Untagged mass 0.45 at 0,0 exceeds forced probability 0.1.
for K in (2,4,5,8,16):
    a=F(1,2*K)
    correction=(F(1,10)-a*F(9,10))/(1-a)
    print(K,correction,0<=correction<=1)
```

### 2026-12-25T05:42:53.909658+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "2 -1/6 False\n4 -1/70 False\n5 1/90 True\n8 7/150 True\n16 23/310 True\n",
  "stderr": ""
}
```

### 2026-12-25T05:45:52.697287+00:00 · Write exploratory program

```text
def check(x):
    if not x:raise ValueError
from itertools import product
from fractions import Fraction as F
# Enumerate hidden recognition sets exactly. The bit mask D indicates
# real interventions. H is the set recognized by the downstream nodes.
K=10000
def target(i,D,x):
    return F(1+((i+sum(x)*3+D*2)%5),6)
kernel={}
def arrivals(D,x):
    a={0:F(1)}
    for i,value in enumerate(x):
        b={}
        for H,w in a.items():
            q=kernel[i,H,x[:i]]
            match=q if value else 1-q
            if (D>>i)&1:
                b[H]=w*match/K
                b[H|(1<<i)]=w*(1-match/K)
            else:b[H]=w*match
        a=b
    return a
count=0
for i in range(4):
    for D in range(1<<i):
        for x in product((0,1),repeat=i):
            a=arrivals(D,x)
            p=target(i,D,x)
            residual=p*sum(a.values())-sum(w*kernel[i,H,x] for H,w in a.items() if H!=D)
            kernel[i,D,x]=residual/a[D]
            check(0<=kernel[i,D,x]<=1)
            check(sum(w*kernel[i,H,x] for H,w in a.items())==p*sum(a.values()))
            count+=1
for D in range(16):
    for x in product((0,1),repeat=4):
        q=F(1)
        for i,v in enumerate(x):
            if not ((D>>i)&1):
                p=target(i,D%(1<<i),x[:i])
                q*=p if v else 1-p
        check(sum(arrivals(D,x).values())==q)
print(count,"exact local corrections and 256 forced-value joint entries")
# Structural-zero test with three variables. One forced site changes
# the success probability of a live bit. A zero bit cannot turn on
# when its preceding bit is zero, including after a do replacement.
def target(i,D,x):
    if i==0:return F(1,2)
    if x[-1]==0:return F(0)
    return F(1+(D%3),4)
kernel={}
for i in range(3):
    for D in range(1<<i):
        for x in product((0,1),repeat=i):
            a=arrivals(D,x)
            s=sum(a.values())
            if not s:kernel[i,D,x]=F(0);continue
            residual=target(i,D,x)*s-sum(w*kernel[i,H,x] for H,w in a.items() if H!=D)
            kernel[i,D,x]=residual/a[D]
            check(0<=kernel[i,D,x]<=1)
for D in range(8):
    for x in product((0,1),repeat=3):
        q=F(1)
        for i,v in enumerate(x):
            if not ((D>>i)&1):
                p=target(i,D%(1<<i),x[:i])
                q*=p if v else 1-p
        check(sum(arrivals(D,x).values())==q)
print("64 entries with support zeros")
```

### 2026-12-25T05:45:52.799442+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "85 exact local corrections and 256 forced-value joint entries\n64 entries with support zeros\n",
  "stderr": ""
}
```

### 2026-12-25T05:49:25.328916+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T05:49:25.425779+00:00 · python3 -IB check.py

```text
85 exact local corrections and 256 forced-value joint entries
64 entries with support zeros

```

### 2026-12-25T05:49:25.649287+00:00 · python3 -IOB check.py

```text
85 exact local corrections and 256 forced-value joint entries
64 entries with support zeros

```
