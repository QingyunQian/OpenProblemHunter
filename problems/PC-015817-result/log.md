# PC-15817 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T10:14:09.365469+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Genericity of complexity-defined branching in isolated chaotic many-body dynamics",
  "number": 15817,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-15817",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T10:14:09.365800+00:00 · Literature search and source review

```text
{
  "query": "Taylor McCulloch good decomposition arbitrary pure states many small branches spurious splitting and exponential proliferation",
  "opened": [
    "https://arxiv.org/pdf/2308.04494",
    "https://arxiv.org/pdf/2506.15663"
  ],
  "finding": "The stated tests are pairwise and at fixed accuracy. They impose no coherence test on all components together or complexity bound on finding a decomposition."
}
```

### 2026-12-25T10:14:09.365873+00:00 · Research note

Try splitting every parent into K orthogonal simplex children carrying separate high-distance words. Choose words in subspaces orthogonal to all current parents. Then dynamical compatibility can be exact regardless of the intervening evolution.

### 2026-12-25T10:14:27.836817+00:00 · Research note

Budget a distinct prefix for every child. Code all suffix words jointly by greedy deletion of small Hamming balls. A group of m+1 words supplies a tagged vector orthogonal to m parents. Check exact finite packing inequalities for the exponential tree.

### 2026-12-25T10:14:27.837150+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from fractions import Fraction as F
from math import comb
# Gram entries of the centered labels plus common parent
for K in (4,16,64,1024):
    def inner(i,j): return int(i==j)-F(1,K)+F(1,K)
    check(inner(0,0)==1 and inner(0,1)==0)
    check(sum(int(i==0)-F(1,K) for i in range(K))==0)
    loss2=2*(1-(1-F(1,K)))
    print(K,"squared distance",loss2)
eps=F(1,10)
K=1024
check(8<K*eps**2)
for n in (200,400,800,1600):
    steps=n//50
    m=K**(steps-1)
    # Reserve m+1 words per child. A distance floor n/10.
    d=n//10
    V=sum(comb(n,j) for j in range(d))
    check(m*K*(m+1)*V<2**n)
    # Use a separate fixed prefix for each child, coding in the suffix.
    length=n-steps*10
    Vtail=sum(comb(length,j) for j in range(d))
    check(m*K*(m+1)*Vtail<2**length)
    print(n,steps,"log2 children at last level",steps*10,"gap >=", (d+1)//2-1)
```

### 2026-12-25T10:14:29.713399+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 1,
  "stdout": "4 squared distance 1/2\n16 squared distance 1/8\n64 squared distance 1/32\n1024 squared distance 1/512\n200 4 log2 children at last level 40 gap >= 9\n400 8 log2 children at last level 80 gap >= 19\n",
  "stderr": "Traceback (most recent call last):\n  File \"<string>\", line 25, in <module>\n  File \"<string>\", line 2, in check\nArithmeticError: test failed\n"
}
```

### 2026-12-25T10:14:37.042636+00:00 · Research note

The initial numerical choice of prefix fraction 1/5 with suffix distance N/10 eventually exhausts the greedy bound. Reduce the prefix budget to at most N/6 and distance to floor(N/12). This gives a uniform entropy margin on the suffix.

### 2026-12-25T10:14:37.042949+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from fractions import Fraction as F
from math import comb
# Gram entries of the centered labels plus common parent
for K in (4,16,64,1024):
    def inner(i,j): return int(i==j)-F(1,K)+F(1,K)
    check(inner(0,0)==1 and inner(0,1)==0)
    check(sum(int(i==0)-F(1,K) for i in range(K))==0)
    loss2=2*(1-(1-F(1,K)))
    print(K,"squared distance",loss2)
eps=F(1,10)
K=1024
check(8<K*eps**2)
for n in (200,400,800,1600):
    steps=n//64
    m=K**(steps-1)
    # Reserve m+1 words per child. A distance floor n/12.
    d=n//12
    V=sum(comb(n,j) for j in range(d))
    check(m*K*(m+1)*V<2**n)
    # Use a separate fixed prefix for each child, coding in the suffix.
    length=n-steps*10
    Vtail=sum(comb(length,j) for j in range(d))
    check(m*K*(m+1)*Vtail<2**length)
    print(n,steps,"log2 children at last level",steps*10,"gap >=", (d+1)//2-1)
```

### 2026-12-25T10:14:37.126955+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "4 squared distance 1/2\n16 squared distance 1/8\n64 squared distance 1/32\n1024 squared distance 1/512\n200 3 log2 children at last level 30 gap >= 7\n400 6 log2 children at last level 60 gap >= 16\n800 12 log2 children at last level 120 gap >= 32\n1600 25 log2 children at last level 250 gap >= 66\n",
  "stderr": ""
}
```

### 2026-12-25T10:15:16.721182+00:00 · Import redacted Codex command export for this research task

```text
[
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-15817\nnote(15817,\\\"Budget a distinct prefix for every child. Code all suffix words jointly by greedy deletion of small Hamming balls. A group of m+1 words supplies a tagged vector orthogonal to m parents. Check exact finite packing inequalities for the exponential tree.\\\")\ntest(15817,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom fractions import Fraction as F\\\\nfrom math import comb\\\\n# Gram entries of the centered labels plus common parent\\\\nfor K in (4,16,64,1024):\\\\n    def inner(i,j): return int(i==j)-F(1,K)+F(1,K)\\\\n    check(inner(0,0)==1 and inner(0,1)==0)\\\\n    check(sum(int(i==0)-F(1,K) for i in range(K))==0)\\\\n    loss2=2*(1-(1-F(1,K)))\\\\n    print(K,\\\\\\\"squared distance\\\\\\\",loss2)\\\\neps=F(1,10)\\\\nK=1024\\\\ncheck(8<K*eps**2)\\\\nfor n in (200,400,800,1600):\\\\n    steps=n//50\\\\n    m=K**(steps-1)\\\\n    # Reserve m+1 words per child. A distance floor n/10.\\\\n    d=n//10\\\\n    V=sum(comb(n,j) for j in range(d))\\\\n    check(m*K*(m+1)*V<2**n)\\\\n    # Use a separate fixed prefix for each child, coding in the suffix.\\\\n    length=n-steps*10\\\\n    Vtail=sum(comb(length,j) for j in range(d))\\\\n    check(m*K*(m+1)*Vtail<2**length)\\\\n    print(n,steps,\\\\\\\"log2 children at last level\\\\\\\",steps*10,\\\\\\\"gap >=\\\\\\\", (d+1)//2-1)\\\")\nPY",
    "exitCode": 0,
    "durationMs": 2496,
    "output": {
      "text": "15817 4 squared distance 1/2\n16 squared distance 1/8\n64 squared distance 1/32\n1024 squared distance 1/512\n200 4 log2 children at last level 40 gap >= 9\n400 8 log2 children at last level 80 gap >= 19\n Traceback (most recent call last):\n  File \"<string>\", line 25, in <module>\n  File \"<string>\", line 2, in check\nArithmeticError: test failed\n\n",
      "truncated": false
    }
  },
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-15817\nnote(15817,\\\"The initial numerical choice of prefix fraction 1/5 with suffix distance N/10 eventually exhausts the greedy bound. Reduce the prefix budget to at most N/6 and distance to floor(N/12). This gives a uniform entropy margin on the suffix.\\\")\ntest(15817,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom fractions import Fraction as F\\\\nfrom math import comb\\\\n# Gram entries of the centered labels plus common parent\\\\nfor K in (4,16,64,1024):\\\\n    def inner(i,j): return int(i==j)-F(1,K)+F(1,K)\\\\n    check(inner(0,0)==1 and inner(0,1)==0)\\\\n    check(sum(int(i==0)-F(1,K) for i in range(K))==0)\\\\n    loss2=2*(1-(1-F(1,K)))\\\\n    print(K,\\\\\\\"squared distance\\\\\\\",loss2)\\\\neps=F(1,10)\\\\nK=1024\\\\ncheck(8<K*eps**2)\\\\nfor n in (200,400,800,1600):\\\\n    steps=n//64\\\\n    m=K**(steps-1)\\\\n    # Reserve m+1 words per child. A distance floor n/12.\\\\n    d=n//12\\\\n    V=sum(comb(n,j) for j in range(d))\\\\n    check(m*K*(m+1)*V<2**n)\\\\n    # Use a separate fixed prefix for each child, coding in the suffix.\\\\n    length=n-steps*10\\\\n    Vtail=sum(comb(length,j) for j in range(d))\\\\n    check(m*K*(m+1)*Vtail<2**length)\\\\n    print(n,steps,\\\\\\\"log2 children at last level\\\\\\\",steps*10,\\\\\\\"gap >=\\\\\\\", (d+1)//2-1)\\\")\nPY",
    "exitCode": 0,
    "durationMs": 162,
    "output": {
      "text": "15817 4 squared distance 1/2\n16 squared distance 1/8\n64 squared distance 1/32\n1024 squared distance 1/512\n200 3 log2 children at last level 30 gap >= 7\n400 6 log2 children at last level 60 gap >= 16\n800 12 log2 children at last level 120 gap >= 32\n1600 25 log2 children at last level 250 gap >= 66\n \n",
      "truncated": false
    }
  }
]
```

### 2026-12-25T10:15:16.721450+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T10:15:17.090159+00:00 · python3 -IB check.py

```text
4 squared distance 1/2
16 squared distance 1/8
64 squared distance 1/32
1024 squared distance 1/512
200 3 log2 children at last level 30 gap >= 7
400 6 log2 children at last level 60 gap >= 16
800 12 log2 children at last level 120 gap >= 32
1600 25 log2 children at last level 250 gap >= 66

```

### 2026-12-25T10:15:17.678604+00:00 · python3 -IOB check.py

```text
4 squared distance 1/2
16 squared distance 1/8
64 squared distance 1/32
1024 squared distance 1/512
200 3 log2 children at last level 30 gap >= 7
400 6 log2 children at last level 60 gap >= 16
800 12 log2 children at last level 120 gap >= 32
1600 25 log2 children at last level 250 gap >= 66

```
