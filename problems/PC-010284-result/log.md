# PC-10284 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T06:20:03.255739+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Space–depth tradeoff for quantum Tanner syndrome extraction with final readout",
  "number": 10284,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-10284",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T06:20:03.256149+00:00 · Literature search and source review

```text
{
  "query": "Syndrome extraction, final measurement only, Pauli frame, grid tradeoff and depth without classical feedforward",
  "opened": [
    "https://arxiv.org/pdf/2609.39705"
  ],
  "finding": "The current version Theorem 38 already gives the exact no-frame depth for N at least 2n, and its upper construction uses independent checks. Theorem 25 gives the general adaptive lower bound. Theorem 26 permits intermediate measurements and resets. The variant with no resets and final measurements only motivates a fresh-port construction."
}
```

### 2026-12-25T06:20:03.256215+00:00 · Research note

Tile by boxes of side proportional to n/sqrt(N). Allow O(side^2) logical ports per box. Route each demand by a horizontal then vertical path of boxes with fresh halves along each step. Prepare every Bell pair by a constant number of matching batches of neighboring boxes. Bell projections and remote gate ancillas can all be read at the end, since all frame operators propagate through Clifford gates.

### 2026-12-25T06:20:03.256252+00:00 · Research note

For approximate unframed measurements use normalized Choi input. A logical on a union of separated small tiles exists by counting dimensions on the discarded sites. A split anticommuting with a check gives a Z2 fair correlated pair in every ideal conditional Choi vector. The data ignoring the record are independent on the two regions conditional on any fixed circuit seed, forcing squared fidelity at most one half even with shared randomness.

### 2026-12-25T06:20:36.363890+00:00 · Literature search and source review

```text
{
  "query": "Remote controlled gates with shared entanglement",
  "opened": [
    "https://arxiv.org/pdf/quant-ph/0005101"
  ],
  "finding": "Eisert, Jacobs, Papadopoulos and Plenio give the entanglement-assisted remote controlled gate. Here both outcomes and all intermediate Bell outcomes remain unread until the final layer."
}
```

### 2026-12-25T06:20:36.364329+00:00 · Write exploratory program

```text
def check(v):
    if not v:raise ArithmeticError
from itertools import product
from collections import Counter
from math import isqrt

def chains(r):
    # Internal Bell bras labelled by (bit flip, phase).
    for out in product(range(4),repeat=r-1):
        u=v=0
        for j in out:
            u^=j&1
            v^=j>>1
        for h,k in product(range(2),repeat=2):
            phases=set()
            for c,t in product(range(2),repeat=2):
                amps=Counter()
                for bits in product(range(2),repeat=r):
                    if bits[0]^c!=h: continue
                    if any((bits[i]^bits[i+1])!=(j&1) for i,j in enumerate(out)): continue
                    phase=k*bits[-1]+sum(bits[i]*(j>>1) for i,j in enumerate(out))
                    target=t^bits[-1]
                    amps[c,target]+=(-1)**phase
                seen=(c,t^c^h^u)
                check(len(amps)==1 and abs(amps[seen])==1)
                phases.add(amps[seen]*(-1)**((k^v)*c))
            check(len(phases)==1)
    print('links',r,'joint outcomes',4**r)

for r in range(1,6):
    chains(r)

for n in (19,127,512):
    for g in (1,2,3,5,13,n):
        wires=[(i%g,(i//g+i)%g) for i in range(2*n)]
        load=(2*n+g-1)//g
        for j in (0,1): check(max(Counter(p[j] for p in wires).values())<=load)
        delta=3
        ports=Counter(wires)
        for i,(a,b) in enumerate(wires):
            for k in range(delta):
                c,d=wires[(i+1+k*n//4)%(2*n)]
                while b!=d:
                    nxt=b+(1 if d>b else -1)
                    ports[a,b]+=1
                    ports[a,nxt]+=1
                    b=nxt
                while a!=c:
                    nxt=a+(1 if c>a else -1)
                    ports[a,b]+=1
                    ports[nxt,b]+=1
                    a=nxt
                a,b=wires[i]
        check(max(ports.values())<=(4*delta+1)*load)
    print('wire and port loads checked at n',n)
# For rational marginal biases the squared affinity to a fair correlated bit
# is at most 1/2 iff 4*pq*(1-p)*(1-q) <= (p+q-2*p*q)^2.
for a,b in product(range(101),repeat=2):
    check((100*(a+b)-2*a*b)**2-4*a*b*(100-a)*(100-b)==10000*(a-b)**2)
print('affinity certificate OK')
```

### 2026-12-25T06:20:38.685671+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "links 1 joint outcomes 4\nlinks 2 joint outcomes 16\nlinks 3 joint outcomes 64\nlinks 4 joint outcomes 256\nlinks 5 joint outcomes 1024\nwire and port loads checked at n 19\nwire and port loads checked at n 127\nwire and port loads checked at n 512\naffinity certificate OK\n",
  "stderr": ""
}
```

### 2026-12-25T06:20:58.349209+00:00 · Literature search and source review

```text
{
  "query": "Version and attribution check",
  "opened": [
    "https://arxiv.org/abs/2609.39705",
    "https://arxiv.org/abs/quant-ph/0005101"
  ],
  "finding": "Version 3 of Chu and Jiang is dated 24 December. Attribute the main unframed result to their Theorem 38. The framed upper construction here uses no intermediate resets and the approximate converse uses a fair pair measurement on the Choi state."
}
```

### 2026-12-25T06:22:17.685040+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T06:22:19.799836+00:00 · python3 -IB check.py

```text
links 1 joint outcomes 4
links 2 joint outcomes 16
links 3 joint outcomes 64
links 4 joint outcomes 256
links 5 joint outcomes 1024
wire and port loads checked at n 19
wire and port loads checked at n 127
wire and port loads checked at n 512
affinity certificate OK

```

### 2026-12-25T06:22:21.950387+00:00 · python3 -IOB check.py

```text
links 1 joint outcomes 4
links 2 joint outcomes 16
links 3 joint outcomes 64
links 4 joint outcomes 256
links 5 joint outcomes 1024
wire and port loads checked at n 19
wire and port loads checked at n 127
wire and port loads checked at n 512
affinity certificate OK

```
