# PC-3781 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T10:18:48.005854+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Asymptotic equal spacing of the nearest-neighbor cluster scar tower in quasilocal square lattices",
  "number": 3781,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-3781",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T10:18:48.006152+00:00 · Literature search and source review

```text
{
  "query": "quasilocality and exact scar tower spacing O'Dea; Lee radius one cross tilings and packing",
  "opened": [
    "https://arxiv.org/pdf/2601.14206"
  ],
  "finding": "O'Dea et al. Corollary 2 treats strict locality. Their discussion of exponentially suppressed range motivates an estimate uniform at positive densities. The five-color cross packing used here is elementary."
}
```

### 2026-12-25T10:18:48.006215+00:00 · Research note

A coefficient-by-coefficient estimate loses the square root of the packing multiplicity. Use two switchable isolated crosses, make the test bra a coherent sum over a common exterior and force it by local repacking. To pay only a perimeter times a logarithm in the exponent, descend to a square where the hole count is proportional to its side.

### 2026-12-25T10:19:33.214075+00:00 · Research note

For two packings with the same occupied set, the signed difference of centers lies in the joint kernel of the cross polynomial and its step-seven version by reduction mod seven. Eliminate one variable. Check the resulting coefficients, the tenfold small-torus multiplicity, and the exact projected-vector identities.

### 2026-12-25T10:19:33.214498+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from itertools import combinations
from math import comb
# trace polynomials. D_7(s)+D_7(-1-s)+1 has degree six.
D=[[2],[0,1]]
for j in range(2,8):
    c=[0]+D[-1]
    for k,x in enumerate(D[-2]): c[k]-=x
    D.append(c)
e=D[7].copy()
e[0]+=1
for j,x in enumerate(D[7]):
    for k in range(j+1): e[k]+=x*(-1)**j*comb(j,k)
check(e[-1]==0 and e[-2]==-7)
print("eliminant low to high",e)
for L in (5,6,7,8,10):
    def cross(i):
        x,y=divmod(i,L)
        return sum(1<<(((x+a)%L)*L+(y+b)%L) for a,b in [(0,0),(1,0),(-1,0),(0,1),(0,-1)])
    B=list(map(cross,range(L*L)))
    # enumerate only disjoint tilings
    def w(p):
        out={}
        def visit(i,mask,left):
            if left==0:
                out[mask]=out.get(mask,0)+1
                return
            for j in range(i,len(B)):
                if not B[j]&mask:
                    visit(j+1,mask|B[j],left-1)
        visit(0,0,p)
        return out
    top=5 if L==5 else (3 if L<=8 else 2)
    W=[w(p) for p in range(top+1)]
    if L==5: check(W[5]=={(1<<25)-1:10})
    print(L,[sum(d.values()) for d in W],max(v for d in W for v in d.values()))
    if L>=7:
        a,b=0,(L//2)*L+L//2
        def box(i):
            return sum(1<<j for j in range(L*L)
                       if all((r-s)%L in [0,1,2,L-1,L-2] for r,s in zip(divmod(i,L),divmod(j,L))))
        for i in (a,b):
            for p in range(1,len(W)):
                def project(d,bits):
                    return {x^bits:c for x,c in d.items() if x&box(i)==bits}
                check(project(W[p],B[i])==project(W[p-1],0))
print("coherent single-island identities verified")
```

### 2026-12-25T10:19:40.414562+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "eliminant low to high [0, -14, 7, 35, 0, -21, -7, 0]\n5 [1, 25, 150, 200, 50, 10] 10\n6 [1, 36, 414, 1788] 1\n7 [1, 49, 882, 7350] 1\n8 [1, 64, 1632, 21440] 1\n10 [1, 100, 4350] 1\ncoherent single-island identities verified\n",
  "stderr": ""
}
```

### 2026-12-25T10:20:40.681652+00:00 · Import redacted Codex command export for this research task

```text
[
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-3781\nnote(3781,\\\"For two packings with the same occupied set, the signed difference of centers lies in the joint kernel of the cross polynomial and its step-seven version by reduction mod seven. Eliminate one variable. Check the resulting coefficients, the tenfold small-torus multiplicity, and the exact projected-vector identities.\\\")\ntest(3781,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom itertools import combinations\\\\nfrom math import comb\\\\n# trace polynomials. D_7(s)+D_7(-1-s)+1 has degree six.\\\\nD=[[2],[0,1]]\\\\nfor j in range(2,8):\\\\n    c=[0]+D[-1]\\\\n    for k,x in enumerate(D[-2]): c[k]-=x\\\\n    D.append(c)\\\\ne=D[7].copy()\\\\ne[0]+=1\\\\nfor j,x in enumerate(D[7]):\\\\n    for k in range(j+1): e[k]+=x*(-1)**j*comb(j,k)\\\\ncheck(e[-1]==0 and e[-2]==-7)\\\\nprint(\\\\\\\"eliminant low to high\\\\\\\",e)\\\\nfor L in (5,6,7,8,10):\\\\n    def cross(i):\\\\n        x,y=divmod(i,L)\\\\n        return sum(1<<(((x+a)%L)*L+(y+b)%L) for a,b in [(0,0),(1,0),(-1,0),(0,1),(0,-1)])\\\\n    B=list(map(cross,range(L*L)))\\\\n    # enumerate only disjoint tilings\\\\n    def w(p):\\\\n        out={}\\\\n        def visit(i,mask,left):\\\\n            if left==0:\\\\n                out[mask]=out.get(mask,0)+1\\\\n                return\\\\n            for j in range(i,len(B)):\\\\n                if not B[j]&mask:\\\\n                    visit(j+1,mask|B[j],left-1)\\\\n        visit(0,0,p)\\\\n        return out\\\\n    top=5 if L==5 else (3 if L<=8 else 2)\\\\n    W=[w(p) for p in range(top+1)]\\\\n    if L==5: check(W[5]=={(1<<25)-1:10})\\\\n    print(L,[sum(d.values()) for d in W],max(v for d in W for v in d.values()))\\\\n    if L>=7:\\\\n        a,b=0,(L//2)*L+L//2\\\\n        def box(i):\\\\n            return sum(1<<j for j in range(L*L)\\\\n                       if all((r-s)%L in [0,1,2,L-1,L-2] for r,s in zip(divmod(i,L),divmod(j,L))))\\\\n        for i in (a,b):\\\\n            for p in range(1,len(W)):\\\\n                def project(d,bits):\\\\n                    return {x\"'^bits:c for x,c in d.items() if x&box(i)==bits}'\"\\\\n                check(project(W[p],B[i])==project(W[p-1],0))\\\\nprint(\\\\\\\"coherent single-island identities verified\\\\\\\")\\\")\nPY",
    "exitCode": 0,
    "durationMs": 7403,
    "output": {
      "text": "3781 eliminant low to high [0, -14, 7, 35, 0, -21, -7, 0]\n5 [1, 25, 150, 200, 50, 10] 10\n6 [1, 36, 414, 1788] 1\n7 [1, 49, 882, 7350] 1\n8 [1, 64, 1632, 21440] 1\n10 [1, 100, 4350] 1\ncoherent single-island identities verified\n \n",
      "truncated": false
    }
  }
]
```

### 2026-12-25T10:20:40.682062+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T10:20:51.822580+00:00 · python3 -IB check.py

```text
eliminant low to high [0, -14, 7, 35, 0, -21, -7, 0]
5 [1, 25, 150, 200, 50, 10] 10
6 [1, 36, 414, 1788] 1
7 [1, 49, 882, 7350] 1
8 [1, 64, 1632, 21440] 1
10 [1, 100, 4350] 1
coherent single-island identities verified

```

### 2026-12-25T10:21:04.195456+00:00 · python3 -IOB check.py

```text
eliminant low to high [0, -14, 7, 35, 0, -21, -7, 0]
5 [1, 25, 150, 200, 50, 10] 10
6 [1, 36, 414, 1788] 1
7 [1, 49, 882, 7350] 1
8 [1, 64, 1632, 21440] 1
10 [1, 100, 4350] 1
coherent single-island identities verified

```
