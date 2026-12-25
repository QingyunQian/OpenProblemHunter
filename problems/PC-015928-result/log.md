# PC-15928 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T09:43:15.455441+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "High-probability spectral-norm light cones for Brownian short-range spin dynamics in two and more dimensions",
  "number": 15928,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-15928",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T09:43:15.455749+00:00 · Research note

Group forward adjoint histories by the sites ever touched in a short block. Test a swap with a spectator. Tracial p of order log D pays only for touched sites. The swap avoids any net over the space of local probes and yields a composable deterministic influence inequality.

### 2026-12-25T09:43:51.948391+00:00 · Literature search and source review

```text
{
  "query": "spectral norm Brownian circuits lattice dimension Chen Lieb Robinson velocity uniform smoothness",
  "opened": [
    "https://arxiv.org/pdf/2103.09186",
    "https://arxiv.org/pdf/2303.07386"
  ],
  "finding": "Chen uses uniform smoothness and treats the growing dimension in a chain. Use a short-block swap expansion to control spectral norm without assuming one-dimensional interval support."
}
```

### 2026-12-25T09:43:52.484230+00:00 · Research note

Use a single extra qubit and exact signed real rotations. Compare all grouped prefixes with direct full conjugation on the square including repeated edges.

### 2026-12-25T09:43:52.484635+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from collections import defaultdict
from itertools import product
# Real rotations using skew signed permutation generators on edges of a plaquette.
d=32
edges=[(0,1),(0,2),(2,3),(1,3),(0,1),(3,2)]
def gate(X,e,sign):
    # Differential of a Y rotation on one end conditioned by Z at the other.
    i,j=e
    def col(x):
        m=sign*(-1)**(((x>>i)^(x>>j))&1)
        return ((x,3),(x^(1<<i),4*m))
    R=defaultdict(int)
    for (x,y),a in X.items():
        for u,b in col(x):
            for v,c in col(y):R[u,v]+=a*b*c
    return {k:v for k,v in R.items() if v}
def accum(D,X,r):
    for k,v in X.items():D[k]=D.get(k,0)+r*v
def swap(x):return x^(17 if ((x^(x>>4))&1) else 0)
S={(swap(x),x):1 for x in range(d)}
tot=0
for signs in product([-1,1],repeat=len(edges)):
    paths={1:S}
    direct=S
    for e,s in zip(edges,signs):
        a,b=e
        E=(1<<a)|(1<<b)
        direct=gate(direct,e,s)
        new=defaultdict(dict)
        for k,X in paths.items():
            if k&E==E:
                accum(new[k],gate(X,e,s),1)
            else:
                accum(new[k],X,25)
                if k&E:
                    accum(new[k|E],gate(X,e,s),1)
                    accum(new[k|E],X,-25)
        paths={k:{i:v for i,v in V.items() if v} for k,V in new.items()}
        comb={}
        for k,X in paths.items():
            accum(comb,X,1)
            for i in range(4):
                if k>>i&1:continue
                for (x,y),v in X.items():
                    check(((x^y)>>i)&1==0 and X[x^(1<<i),y^(1<<i)]==v)
        check(direct=={k:v for k,v in comb.items() if v})
        tot+=1
    check(sum(v*v for v in direct.values())==d*25**(2*len(edges)))
print('exact swap expansions verified at',tot,'prefixes')
# Verify the growth-history counting bound even with overlapping schedules.
for sign in [1,-1]:
    step=edges[::sign]*3
    C={1:1}
    for a,b in step:
        E=1<<a|1<<b
        new=defaultdict(int,C)
        for k,v in C.items():
            if k&E and k&E!=E:new[k|E]+=v
        C=new
    for k,v in C.items():
        internal=sum(k&((1<<a)|(1<<b))==((1<<a)|(1<<b)) for a,b in step)
        from math import comb
        check(v<=comb(internal,k.bit_count()-1))
    print('support counts',sorted(C.items()))
```

### 2026-12-25T09:43:57.875639+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "exact swap expansions verified at 384 prefixes\nsupport counts [(1, 1), (3, 6), (5, 3), (7, 18), (11, 9), (13, 12), (15, 132)]\nsupport counts [(1, 1), (3, 6), (5, 3), (7, 18), (11, 9), (13, 6), (15, 87)]\n",
  "stderr": ""
}
```

### 2026-12-25T09:45:06.281989+00:00 · Import redacted Codex command export for this research task

```text
[
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-15928\nnote(15928,\\\"Use a single extra qubit and exact signed real rotations. Compare all grouped prefixes with direct full conjugation on the square including repeated edges.\\\")\ntest(15928,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom collections import defaultdict\\\\nfrom itertools import product\\\\n# Real rotations using skew signed permutation generators on edges of a plaquette.\\\\nd=32\\\\nedges=[(0,1),(0,2),(2,3),(1,3),(0,1),(3,2)]\\\\ndef gate(X,e,sign):\\\\n    # Differential of a Y rotation on one end conditioned by Z at the other.\\\\n    i,j=e\\\\n    def col(x):\\\\n        m=sign*(-1)**(((x>>i)\"'^(x>>j))&1)'\"\\\\n        return ((x,3),(x\"'^(1<<i),4*m))'\"\\\\n    R=defaultdict(int)\\\\n    for (x,y),a in X.items():\\\\n        for u,b in col(x):\\\\n            for v,c in col(y):R[u,v]+=a*b*c\\\\n    return {k:v for k,v in R.items() if v}\\\\ndef accum(D,X,r):\\\\n    for k,v in X.items():D[k]=D.get(k,0)+r*v\\\\ndef swap(x):return x\"'^(17 if ((x''^(x>>4))&1) else 0)'\"\\\\nS={(swap(x),x):1 for x in range(d)}\\\\ntot=0\\\\nfor signs in product([-1,1],repeat=len(edges)):\\\\n    paths={1:S}\\\\n    direct=S\\\\n    for e,s in zip(edges,signs):\\\\n        a,b=e\\\\n        E=(1<<a)|(1<<b)\\\\n        direct=gate(direct,e,s)\\\\n        new=defaultdict(dict)\\\\n        for k,X in paths.items():\\\\n            if k&E==E:\\\\n                accum(new[k],gate(X,e,s),1)\\\\n            else:\\\\n                accum(new[k],X,25)\\\\n                if k&E:\\\\n                    accum(new[k|E],gate(X,e,s),1)\\\\n                    accum(new[k|E],X,-25)\\\\n        paths={k:{i:v for i,v in V.items() if v} for k,V in new.items()}\\\\n        comb={}\\\\n        for k,X in paths.items():\\\\n            accum(comb,X,1)\\\\n            for i in range(4):\\\\n                if k>>i&1:continue\\\\n                for (x,y),v in X.items():\\\\n                    check(((x\"'^y)>>i)&1==0 and X[x''^(1<<i),y''^(1<<i)]==v)'\"\\\\n        check(direct=={k:v for k,v in comb.items() if v})\\\\n        tot+=1\\\\n    check(sum(v*v for v in direct.values())==d*25**(2*len(edges)))\\\\nprint('exact swap expansions verified at',tot,'prefixes')\\\\n# Verify the growth-history counting bound even with overlapping schedules.\\\\nfor sign in [1,-1]:\\\\n    step=edges[::sign]*3\\\\n    C={1:1}\\\\n    for a,b in step:\\\\n        E=1<<a|1<<b\\\\n        new=defaultdict(int,C)\\\\n        for k,v in C.items():\\\\n            if k&E and k&E\"'!=E:new[k|E]+=v'\"\\\\n        C=new\\\\n    for k,v in C.items():\\\\n        internal=sum(k&((1<<a)|(1<<b))==((1<<a)|(1<<b)) for a,b in step)\\\\n        from math import comb\\\\n        check(v<=comb(internal,k.bit_count()-1))\\\\n    print('support counts',sorted(C.items()))\\\")\nPY",
    "exitCode": 0,
    "durationMs": 5748,
    "output": {
      "text": "15928 exact swap expansions verified at 384 prefixes\nsupport counts [(1, 1), (3, 6), (5, 3), (7, 18), (11, 9), (13, 12), (15, 132)]\nsupport counts [(1, 1), (3, 6), (5, 3), (7, 18), (11, 9), (13, 6), (15, 87)]\n \n",
      "truncated": false
    }
  }
]
```

### 2026-12-25T09:45:06.282256+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T09:45:07.926497+00:00 · python3 -IB check.py

```text
exact swap expansions verified at 384 prefixes
support counts [(1, 1), (3, 6), (5, 3), (7, 18), (11, 9), (13, 12), (15, 132)]
support counts [(1, 1), (3, 6), (5, 3), (7, 18), (11, 9), (13, 6), (15, 87)]

```

### 2026-12-25T09:45:10.253900+00:00 · python3 -IOB check.py

```text
exact swap expansions verified at 384 prefixes
support counts [(1, 1), (3, 6), (5, 3), (7, 18), (11, 9), (13, 12), (15, 132)]
support counts [(1, 1), (3, 6), (5, 3), (7, 18), (11, 9), (13, 6), (15, 87)]

```
