# PC-10283 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T09:11:11.759010+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Uniform intrinsic syndrome cost across balanced cuts of quantum Tanner codes",
  "number": 10283,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-10283",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T09:11:11.759425+00:00 · Literature search and source review

```text
{
  "query": "Chu intrinsic cut quantum Tanner balanced stabilizer cost, Leverrier Zemor Theorem 17 robustness puncturing",
  "opened": [
    "https://arxiv.org/pdf/2609.39705v1",
    "https://arxiv.org/pdf/2202.13641"
  ],
  "finding": "Chu gives a small-region theorem. Leverrier and Zémor Definitions 5 and 8 impose support covers, with Theorems 9 and 17 supplying the random-code and goodness results."
}
```

### 2026-12-25T09:11:11.759504+00:00 · Research note

Use component direct sums. A global puncture leaves unequal rectangles. It suffices to recover a thin cover on each and sharpen just once on the full punctured matrix.

### 2026-12-25T09:11:47.251766+00:00 · Research note

Check the rank splitting locally and stress the cover bounds with overlapping row and column words in split codes punctured in different halves.

### 2026-12-25T09:11:47.252054+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
# Tiny split model. Test sharp covers by direct enumeration after puncturing.
from itertools import combinations
def span(b):
    out=[0]
    for w in b:out += [i^w for i in out]
    return out
def rank(v):
    piv={}
    for x in v:
        while x:
            k=x.bit_length()
            if k not in piv:
                piv[k]=x
                break
            x ^= piv[k]
    return len(piv)
def tensor(a,b,n):
    return sum(b<<(n*i) for i in range(n) if a>>i&1)
def dual(b,n):
    return [x for x in range(1<<n) if all((x&y).bit_count()%2==0 for y in b)]
a=[7,56];b=[3,6,24,48]
n=6
mask=tensor(7,63,n)
for l,r in [(a,b),(dual(a,n),dual(b,n))]:
    M=[tensor(i,j,n) for i in l for j in r]
    check(rank(v&mask for v in M)+rank(v&~mask for v in M)==rank(M)==8)
print('both local projection ranks add')
# Four pairs of short simplex constituents of length seven, one deletion each side.
S=[sum(((i&j).bit_count()%2)<<(j-1) for j in range(1,8)) for i in [1,2,4]]
def split_puncture(t):
    return span([(s&((1<<t)-1))|((s>>(t+1))<<t) for s in S+[s<<7 for s in S]])[1:]
def cover(rows,i,j):
    for top in combinations(range(len(rows)),i):
        u=0
        for k,r in enumerate(rows):
            if k not in top:u|=r
        if u.bit_count()<=j:return True
    return False
count=0
for h,k in [(0,2),(6,7),(12,9)]:
    A,B=map(split_puncture,(h,k))
    da,db=[min(x.bit_count() for x in C) for C in [A,B]]
    check(da==db==3)
    for x in A:
        for y in B:
            r,s=(x+3*y)%13,(x*7+y)%13
            rows=[(y if i==r else 0)^(((x>>i)&1)<<s) for i in range(13)]
            w=sum(q.bit_count() for q in rows)
            check(w>=da and w>=db and cover(rows,min(13,w//db),w//da))
            count+=1
print(count,'punctured row-column tests passed')
```

### 2026-12-25T09:11:47.453972+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "both local projection ranks add\n11907 punctured row-column tests passed\n",
  "stderr": ""
}
```

### 2026-12-25T09:12:51.136712+00:00 · Import redacted Codex command export for this research task

```text
[
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-10283\nnote(10283,\\\"Check the rank splitting locally and stress the cover bounds with overlapping row and column words in split codes punctured in different halves.\\\")\ntest(10283,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\n# Tiny split model. Test sharp covers by direct enumeration after puncturing.\\\\nfrom itertools import combinations\\\\ndef span(b):\\\\n    out=[0]\\\\n    for w in b:out += [i\"'^w for i in out]'\"\\\\n    return out\\\\ndef rank(v):\\\\n    piv={}\\\\n    for x in v:\\\\n        while x:\\\\n            k=x.bit_length()\\\\n            if k not in piv:\\\\n                piv[k]=x\\\\n                break\\\\n            x \"'^= piv[k]'\"\\\\n    return len(piv)\\\\ndef tensor(a,b,n):\\\\n    return sum(b<<(n*i) for i in range(n) if a>>i&1)\\\\ndef dual(b,n):\\\\n    return [x for x in range(1<<n) if all((x&y).bit_count()%2==0 for y in b)]\\\\na=[7,56];b=[3,6,24,48]\\\\nn=6\\\\nmask=tensor(7,63,n)\\\\nfor l,r in [(a,b),(dual(a,n),dual(b,n))]:\\\\n    M=[tensor(i,j,n) for i in l for j in r]\\\\n    check(rank(v&mask for v in M)+rank(v&~mask for v in M)==rank(M)==8)\\\\nprint('both local projection ranks add')\\\\n# Four pairs of short simplex constituents of length seven, one deletion each side.\\\\nS=[sum(((i&j).bit_count()%2)<<(j-1) for j in range(1,8)) for i in [1,2,4]]\\\\ndef split_puncture(t):\\\\n    return span([(s&((1<<t)-1))|((s>>(t+1))<<t) for s in S+[s<<7 for s in S]])[1:]\\\\ndef cover(rows,i,j):\\\\n    for top in combinations(range(len(rows)),i):\\\\n        u=0\\\\n        for k,r in enumerate(rows):\\\\n            if k not in top:u|=r\\\\n        if u.bit_count()<=j:return True\\\\n    return False\\\\ncount=0\\\\nfor h,k in [(0,2),(6,7),(12,9)]:\\\\n    A,B=map(split_puncture,(h,k))\\\\n    da,db=[min(x.bit_count() for x in C) for C in [A,B]]\\\\n    check(da==db==3)\\\\n    for x in A:\\\\n        for y in B:\\\\n            r,s=(x+3*y)%13,(x*7+y)%13\\\\n            rows=[(y if i==r else 0)\"'^(((x>>i)&1)<<s) for i in range(13)]'\"\\\\n            w=sum(q.bit_count() for q in rows)\\\\n            check(w>=da and w>=db and cover(rows,min(13,w//db),w//da))\\\\n            count+=1\\\\nprint(count,'punctured row-column tests passed')\\\")\nPY",
    "exitCode": 0,
    "durationMs": 275,
    "output": {
      "text": "10283 both local projection ranks add\n11907 punctured row-column tests passed\n \n",
      "truncated": false
    }
  }
]
```

### 2026-12-25T09:12:51.137013+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T09:12:51.364656+00:00 · python3 -IB check.py

```text
both local projection ranks add
11907 punctured row-column tests passed

```

### 2026-12-25T09:12:51.600622+00:00 · python3 -IOB check.py

```text
both local projection ranks add
11907 punctured row-column tests passed

```
