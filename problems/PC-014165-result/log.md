# PC-14165 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T08:40:46.817873+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Polynomial-time classical sampling of two-dimensional circuits under strong nonunital noise",
  "number": 14165,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-14165",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T08:40:46.818271+00:00 · Literature search and source review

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

### 2026-12-25T08:40:46.818617+00:00 · Research note

Compute the univariate log of each normalized marginal restricted to an active support, then use subset inclusion-exclusion. This counts repeated locations without needing to generate partitions. Truncate the increment at a single newly measured output. Complexity is exponential only in Taylor order. Use a direct complex deletion-ratio proof for high noise.

### 2026-12-25T08:41:33.504446+00:00 · Research note

Check a complete depth-three example including both disconnected supports and powers higher than support size. Compare a restricted-log inversion to the unrestricted Taylor coefficients.

### 2026-12-25T08:41:33.511393+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from itertools import product, combinations
from fractions import Fraction as Q
from functools import lru_cache
from math import log
# Three parallel time steps. Each is an invertible CNOT followed by identical
# reset-mixture noise on the two bits. Test a nonuniform reset and all prefixes.
q=Q(1,3)
p=Q(1,2000)
m=6
def table(s,x):
    prob={(0,0):Q(1)}
    for j in range(3):
        after={}
        for (a,b),mass in prob.items():
            v=(a,a^b) if j%2 else (a^b,b)
            for y in product(range(2),repeat=2):
                w=mass
                for i in range(2):
                    r=q if y[i] else 1-q
                    w*=int(y[i]==v[i])-r if (2*j+i) in s else r
                after[y]=after.get(y,0)+w
        prob=after
    z=Q(1)
    for b in x:z*=q if b else 1-q
    return sum(a for y,a in prob.items() if y[:len(x)]==x)/z
def subsets(s):
    return (frozenset(t) for j in range(len(s)+1) for t in combinations(s,j))
def connected(s):
    return bool(s) and len({v//2 for v in s})==max(s)//2-min(s)//2+1
for x in [(0,),(1,),*product(range(2),repeat=2)]:
    @lru_cache(None)
    def w(s):return table(s,x)
    @lru_cache(None)
    def lg(s):
        a=[Q(0)]*(m+1)
        for t in subsets(s):a[len(t)]+=w(t)
        check(a[0]==1)
        h=[Q(0)]
        for i in range(1,m+1):
            h.append(a[i]-sum(j*h[j]*a[i-j] for j in range(1,i))/i)
        return h
    S=frozenset(range(6))
    recovered=[Q(0)]*(m+1)
    for s in subsets(S):
        v=[sum((-1)**(len(s)-len(t))*lg(t)[i] for t in subsets(s)) for i in range(m+1)]
        check(not any(v[:len(s)]))
        if not connected(s) or not s.intersection(range(4,4+len(x))):
            check(not any(v))
        else:
            for i in range(m+1):recovered[i]+=v[i]
    check(recovered==lg(S))
    exact=sum(w(t)*p**len(t) for t in subsets(S))
    check(abs(log(float(exact))-float(sum(a*p**i for i,a in enumerate(recovered))))<1e-12)
    print('prefix',x,'all 64 supports OK')
```

### 2026-12-25T08:41:35.187778+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 1,
  "stdout": "",
  "stderr": "Traceback (most recent call last):\n  File \"<string>\", line 48, in <module>\n  File \"<string>\", line 2, in check\nArithmeticError: test failed\n"
}
```

### 2026-12-25T08:42:33.155817+00:00 · Research note

The empty sum in the first logarithmic coefficient divided two Python integers, introducing a float. Seed the sum with Fraction(0) so that support cancellation is tested in exact arithmetic.

### 2026-12-25T08:42:33.156325+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from itertools import product, combinations
from fractions import Fraction as Q
from functools import lru_cache
from math import log
# Three parallel time steps. Each is an invertible CNOT followed by identical
# reset-mixture noise on the two bits. Test a nonuniform reset and all prefixes.
q=Q(1,3)
p=Q(1,2000)
m=6
def table(s,x):
    prob={(0,0):Q(1)}
    for j in range(3):
        after={}
        for (a,b),mass in prob.items():
            v=(a,a^b) if j%2 else (a^b,b)
            for y in product(range(2),repeat=2):
                w=mass
                for i in range(2):
                    r=q if y[i] else 1-q
                    w*=int(y[i]==v[i])-r if (2*j+i) in s else r
                after[y]=after.get(y,0)+w
        prob=after
    z=Q(1)
    for b in x:z*=q if b else 1-q
    return sum(a for y,a in prob.items() if y[:len(x)]==x)/z
def subsets(s):
    return (frozenset(t) for j in range(len(s)+1) for t in combinations(s,j))
def connected(s):
    return bool(s) and len({v//2 for v in s})==max(s)//2-min(s)//2+1
for x in [(0,),(1,),*product(range(2),repeat=2)]:
    @lru_cache(None)
    def w(s):return table(s,x)
    @lru_cache(None)
    def lg(s):
        a=[Q(0)]*(m+1)
        for t in subsets(s):a[len(t)]+=w(t)
        check(a[0]==1)
        h=[Q(0)]
        for i in range(1,m+1):
            h.append(a[i]-sum((j*h[j]*a[i-j] for j in range(1,i)),Q(0))/i)
        return h
    S=frozenset(range(6))
    recovered=[Q(0)]*(m+1)
    for s in subsets(S):
        v=[sum((-1)**(len(s)-len(t))*lg(t)[i] for t in subsets(s)) for i in range(m+1)]
        check(not any(v[:len(s)]))
        if not connected(s) or not s.intersection(range(4,4+len(x))):
            check(not any(v))
        else:
            for i in range(m+1):recovered[i]+=v[i]
    check(recovered==lg(S))
    exact=sum(w(t)*p**len(t) for t in subsets(S))
    check(abs(log(float(exact))-float(sum(a*p**i for i,a in enumerate(recovered))))<1e-12)
    print('prefix',x,'all 64 supports OK')
```

### 2026-12-25T08:42:33.680058+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "prefix (0,) all 64 supports OK\nprefix (1,) all 64 supports OK\nprefix (0, 0) all 64 supports OK\nprefix (0, 1) all 64 supports OK\nprefix (1, 0) all 64 supports OK\nprefix (1, 1) all 64 supports OK\n",
  "stderr": ""
}
```

### 2026-12-25T08:44:02.042799+00:00 · Import redacted Codex command export for this research task

```text
[
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-14165\nnote(14165,\\\"Check a complete depth-three example including both disconnected supports and powers higher than support size. Compare a restricted-log inversion to the unrestricted Taylor coefficients.\\\")\ntest(14165,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom itertools import product, combinations\\\\nfrom fractions import Fraction as Q\\\\nfrom functools import lru_cache\\\\nfrom math import log\\\\n# Three parallel time steps. Each is an invertible CNOT followed by identical\\\\n# reset-mixture noise on the two bits. Test a nonuniform reset and all prefixes.\\\\nq=Q(1,3)\\\\np=Q(1,2000)\\\\nm=6\\\\ndef table(s,x):\\\\n    prob={(0,0):Q(1)}\\\\n    for j in range(3):\\\\n        after={}\\\\n        for (a,b),mass in prob.items():\\\\n            v=(a,a\"'^b) if j%2 else (a''^b,b)'\"\\\\n            for y in product(range(2),repeat=2):\\\\n                w=mass\\\\n                for i in range(2):\\\\n                    r=q if y[i] else 1-q\\\\n                    w*=int(y[i]==v[i])-r if (2*j+i) in s else r\\\\n                after[y]=after.get(y,0)+w\\\\n        prob=after\\\\n    z=Q(1)\\\\n    for b in x:z*=q if b else 1-q\\\\n    return sum(a for y,a in prob.items() if y[:len(x)]==x)/z\\\\ndef subsets(s):\\\\n    return (frozenset(t) for j in range(len(s)+1) for t in combinations(s,j))\\\\ndef connected(s):\\\\n    return bool(s) and len({v//2 for v in s})==max(s)//2-min(s)//2+1\\\\nfor x in [(0,),(1,),*product(range(2),repeat=2)]:\\\\n    @lru_cache(None)\\\\n    def w(s):return table(s,x)\\\\n    @lru_cache(None)\\\\n    def lg(s):\\\\n        a=[Q(0)]*(m+1)\\\\n        for t in subsets(s):a[len(t)]+=w(t)\\\\n        check(a[0]==1)\\\\n        h=[Q(0)]\\\\n        for i in range(1,m+1):\\\\n            h.append(a[i]-sum(j*h[j]*a[i-j] for j in range(1,i))/i)\\\\n        return h\\\\n    S=frozenset(range(6))\\\\n    recovered=[Q(0)]*(m+1)\\\\n    for s in subsets(S):\\\\n        v=[sum((-1)**(len(s)-len(t))*lg(t)[i] for t in subsets(s)) for i in range(m+1)]\\\\n        check(not any(v[:len(s)]))\\\\n        if not connected(s) or not s.intersection(range(4,4+len(x))):\\\\n            check(not any(v))\\\\n        else:\\\\n            for i in range(m+1):recovered[i]+=v[i]\\\\n    check(recovered==lg(S))\\\\n    exact=sum(w(t)*p**len(t) for t in subsets(S))\\\\n    check(abs(log(float(exact))-float(sum(a*p**i for i,a in enumerate(recovered))))<1e-12)\\\\n    print('prefix',x,'all 64 supports OK')\\\")\nPY",
    "exitCode": 0,
    "durationMs": 3576,
    "output": {
      "text": "14165  Traceback (most recent call last):\n  File \"<string>\", line 48, in <module>\n  File \"<string>\", line 2, in check\nArithmeticError: test failed\n\n",
      "truncated": false
    }
  },
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-14165\nnote(14165,\\\"The empty sum in the first logarithmic coefficient divided two Python integers, introducing a float. Seed the sum with Fraction(0) so that support cancellation is tested in exact arithmetic.\\\")\ntest(14165,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom itertools import product, combinations\\\\nfrom fractions import Fraction as Q\\\\nfrom functools import lru_cache\\\\nfrom math import log\\\\n# Three parallel time steps. Each is an invertible CNOT followed by identical\\\\n# reset-mixture noise on the two bits. Test a nonuniform reset and all prefixes.\\\\nq=Q(1,3)\\\\np=Q(1,2000)\\\\nm=6\\\\ndef table(s,x):\\\\n    prob={(0,0):Q(1)}\\\\n    for j in range(3):\\\\n        after={}\\\\n        for (a,b),mass in prob.items():\\\\n            v=(a,a\"'^b) if j%2 else (a''^b,b)'\"\\\\n            for y in product(range(2),repeat=2):\\\\n                w=mass\\\\n                for i in range(2):\\\\n                    r=q if y[i] else 1-q\\\\n                    w*=int(y[i]==v[i])-r if (2*j+i) in s else r\\\\n                after[y]=after.get(y,0)+w\\\\n        prob=after\\\\n    z=Q(1)\\\\n    for b in x:z*=q if b else 1-q\\\\n    return sum(a for y,a in prob.items() if y[:len(x)]==x)/z\\\\ndef subsets(s):\\\\n    return (frozenset(t) for j in range(len(s)+1) for t in combinations(s,j))\\\\ndef connected(s):\\\\n    return bool(s) and len({v//2 for v in s})==max(s)//2-min(s)//2+1\\\\nfor x in [(0,),(1,),*product(range(2),repeat=2)]:\\\\n    @lru_cache(None)\\\\n    def w(s):return table(s,x)\\\\n    @lru_cache(None)\\\\n    def lg(s):\\\\n        a=[Q(0)]*(m+1)\\\\n        for t in subsets(s):a[len(t)]+=w(t)\\\\n        check(a[0]==1)\\\\n        h=[Q(0)]\\\\n        for i in range(1,m+1):\\\\n            h.append(a[i]-sum((j*h[j]*a[i-j] for j in range(1,i)),Q(0))/i)\\\\n        return h\\\\n    S=frozenset(range(6))\\\\n    recovered=[Q(0)]*(m+1)\\\\n    for s in subsets(S):\\\\n        v=[sum((-1)**(len(s)-len(t))*lg(t)[i] for t in subsets(s)) for i in range(m+1)]\\\\n        check(not any(v[:len(s)]))\\\\n        if not connected(s) or not s.intersection(range(4,4+len(x))):\\\\n            check(not any(v))\\\\n        else:\\\\n            for i in range(m+1):recovered[i]+=v[i]\\\\n    check(recovered==lg(S))\\\\n    exact=sum(w(t)*p**len(t) for t in subsets(S))\\\\n    check(abs(log(float(exact))-float(sum(a*p**i for i,a in enumerate(recovered))))<1e-12)\\\\n    print('prefix',x,'all 64 supports OK')\\\")\nPY",
    "exitCode": 0,
    "durationMs": 2298,
    "output": {
      "text": "14165 prefix (0,) all 64 supports OK\nprefix (1,) all 64 supports OK\nprefix (0, 0) all 64 supports OK\nprefix (0, 1) all 64 supports OK\nprefix (1, 0) all 64 supports OK\nprefix (1, 1) all 64 supports OK\n \n",
      "truncated": false
    }
  }
]
```

### 2026-12-25T08:44:02.043243+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T08:44:04.364165+00:00 · python3 -IB check.py

```text
prefix (0,) all 64 supports OK
prefix (1,) all 64 supports OK
prefix (0, 0) all 64 supports OK
prefix (0, 1) all 64 supports OK
prefix (1, 0) all 64 supports OK
prefix (1, 1) all 64 supports OK

```

### 2026-12-25T08:44:09.150043+00:00 · python3 -IOB check.py

```text
prefix (0,) all 64 supports OK
prefix (1,) all 64 supports OK
prefix (0, 0) all 64 supports OK
prefix (0, 1) all 64 supports OK
prefix (1, 0) all 64 supports OK
prefix (1, 1) all 64 supports OK

```
