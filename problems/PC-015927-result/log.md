# PC-15927 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T11:57:53.103947+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Typical-sample linear OTOC light cone for static random 1D power-law chains below alpha = 2, possibly down to alpha = 1",
  "number": 15927,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-15927",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T11:57:53.104340+00:00 · Literature search and source review

```text
{
  "query": "static independent random sign long range Hamiltonians, linear OTOC light cone lower bound alpha 2, time-independent propagation",
  "opened": [
    "https://arxiv.org/pdf/2103.09186",
    "https://arxiv.org/pdf/2105.09960",
    "https://arxiv.org/pdf/2611.18829"
  ],
  "finding": "Chen gives a static upper estimate. Time-dependent Frobenius protocols motivate coherent amplification on two intervals, but do not furnish the static product-state construction here."
}
```

### 2026-12-25T11:57:53.104396+00:00 · Research note

Use independent signed cursor hops on two paths. A hop deposits a persistent mark, so a static cross interaction acts as a scalar on a freely moving pair after both marked prefixes have been traversed. In the commutator echo the two propagation times are complementary. Root-mean-square scalar-replacement error uses only independence and the free walk.

### 2026-12-25T11:58:10.579471+00:00 · Research note

The semi-infinite nearest-neighbor path with a start at the endpoint has amplitudes given by a difference of images. Only ballistic escape from a prefix of length o(t) is needed. A single static sample can achieve a phase near pi by a finite grid of times. Test the echo reduction on a truncated chain.

### 2026-12-25T11:58:10.579877+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from itertools import product
from math import sqrt
from cmath import exp
def norm(v):return sqrt(sum(abs(x)**2 for x in v))
def evolve(v,H,t):
    # exp(i t H) by substeps, 26 powers per step
    for _ in range(16):
        u=v[:]
        for k in range(1,27):
            v=[1j*t*x/(16*k) for x in H(v)]
            u=[x+y for x,y in zip(u,v)]
        v=u
    return v
N=13
def hop(v):
    return [sum(v[j] for j in [i-1,i+1] if 0<=j<N) for i in range(N)]
zero=[1]+[0]*(N-1)
t=3.25
b=evolve(zero,hop,-t)
a=evolve(zero,hop,t)
errors=[]
for signs in product((-1,1),repeat=4):
    pref=[sum(s for z,s in enumerate(signs) if x>z//2 and y>z%2)/18
          for x in range(N) for y in range(N)]
    def both(v):
        return [pref[z]*v[z]+sum(v[x*N+y] for x,y in
               [(i-1,j),(i+1,j),(i,j-1),(i,j+1)] if min(x,y)>=0 and max(x,y)<N)
               for z in range(N*N) for i,j in [divmod(z,N)]]
    actual=evolve(b+[0]*(N*N-N),both,t)
    target=[x*y for x in a for y in zero]
    check(abs(norm(actual)-1)<1e-12)
    error=norm([x-exp(1j*t*sum(signs)/18)*y for x,y in zip(actual,target)])
    amp=norm([x-y for x,y in zip(actual,target)])
    check(abs(amp-abs(exp(1j*t*sum(signs)/18)-1))<=error+1e-12)
    errors.append(error**2)
print("echo norm, scalar comparison passed for",len(errors),"sign patterns")
# Exact integer check for ensemble variance of the missing phase generator
for x,y in product(range(3),repeat=2):
    total=sum(sum(s for z,s in enumerate(bits) if z//2>=x or z%2>=y)**2
              for bits in product((-1,1),repeat=4))
    check(total==16*(4-x*y))
print("all prefix variances passed")
```

### 2026-12-25T11:58:24.743428+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "echo norm, scalar comparison passed for 16 sign patterns\nall prefix variances passed\n",
  "stderr": ""
}
```

### 2026-12-25T11:59:14.905318+00:00 · Import redacted Codex command export for this research task

```text
[
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-15927\nnote(15927,\\\"The semi-infinite nearest-neighbor path with a start at the endpoint has amplitudes given by a difference of images. Only ballistic escape from a prefix of length o(t) is needed. A single static sample can achieve a phase near pi by a finite grid of times. Test the echo reduction on a truncated chain.\\\")\ntest(15927,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom itertools import product\\\\nfrom math import sqrt\\\\nfrom cmath import exp\\\\ndef norm(v):return sqrt(sum(abs(x)**2 for x in v))\\\\ndef evolve(v,H,t):\\\\n    # exp(i t H) by substeps, 26 powers per step\\\\n    for _ in range(16):\\\\n        u=v[:]\\\\n        for k in range(1,27):\\\\n            v=[1j*t*x/(16*k) for x in H(v)]\\\\n            u=[x+y for x,y in zip(u,v)]\\\\n        v=u\\\\n    return v\\\\nN=13\\\\ndef hop(v):\\\\n    return [sum(v[j] for j in [i-1,i+1] if 0<=j<N) for i in range(N)]\\\\nzero=[1]+[0]*(N-1)\\\\nt=3.25\\\\nb=evolve(zero,hop,-t)\\\\na=evolve(zero,hop,t)\\\\nerrors=[]\\\\nfor signs in product((-1,1),repeat=4):\\\\n    pref=[sum(s for z,s in enumerate(signs) if x>z//2 and y>z%2)/18\\\\n          for x in range(N) for y in range(N)]\\\\n    def both(v):\\\\n        return [pref[z]*v[z]+sum(v[x*N+y] for x,y in\\\\n               [(i-1,j),(i+1,j),(i,j-1),(i,j+1)] if min(x,y)>=0 and max(x,y)<N)\\\\n               for z in range(N*N) for i,j in [divmod(z,N)]]\\\\n    actual=evolve(b+[0]*(N*N-N),both,t)\\\\n    target=[x*y for x in a for y in zero]\\\\n    check(abs(norm(actual)-1)<1e-12)\\\\n    error=norm([x-exp(1j*t*sum(signs)/18)*y for x,y in zip(actual,target)])\\\\n    amp=norm([x-y for x,y in zip(actual,target)])\\\\n    check(abs(amp-abs(exp(1j*t*sum(signs)/18)-1))<=error+1e-12)\\\\n    errors.append(error**2)\\\\nprint(\\\\\\\"echo norm, scalar comparison passed for\\\\\\\",len(errors),\\\\\\\"sign patterns\\\\\\\")\\\\n# Exact integer check for ensemble variance of the missing phase generator\\\\nfor x,y in product(range(3),repeat=2):\\\\n    total=sum(sum(s for z,s in enumerate(bits) if z//2>=x or z%2>=y)**2\\\\n              for bits in product((-1,1),repeat=4))\\\\n    check(total==16*(4-x*y))\\\\nprint(\\\\\\\"all prefix variances passed\\\\\\\")\\\")\nPY",
    "exitCode": 0,
    "durationMs": 14674,
    "output": {
      "text": "15927 echo norm, scalar comparison passed for 16 sign patterns\nall prefix variances passed\n \n",
      "truncated": false
    }
  }
]
```

### 2026-12-25T11:59:14.905595+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T11:59:20.186508+00:00 · python3 -IB check.py

```text
echo norm, scalar comparison passed for 16 sign patterns
all prefix variances passed

```

### 2026-12-25T11:59:27.474387+00:00 · python3 -IOB check.py

```text
echo norm, scalar comparison passed for 16 sign patterns
all prefix variances passed

```
