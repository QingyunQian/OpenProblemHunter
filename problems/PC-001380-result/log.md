# PC-1380 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T09:00:17.231679+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "A common integrable Hamiltonian for two deformations of the PXP chain",
  "number": 1380,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-1380",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T09:15:53.154769+00:00 · Literature search and source review

```text
{
  "query": "constrained short integrable range charges PXP deformations",
  "opened": [
    "https://arxiv.org/pdf/2312.16288",
    "https://arxiv.org/pdf/2405.15848"
  ],
  "finding": "The deformation question connects a spacing-ratio feature to an integrable parent. Classification by local charges motivates testing a specified larger ansatz directly."
}
```

### 2026-12-25T09:15:53.155179+00:00 · Research note

Use local symbols. Attach guards to all flips before multiplication. At the end compress and expand zero projectors as one minus number. Lift charges to three independent copies so the entire parameter plane has one integer linear system.

### 2026-12-25T09:16:20.086233+00:00 · Research note

Measure the exact rank of the lifted commutators for projected densities through five sites.

### 2026-12-25T09:16:20.086623+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from functools import lru_cache

# Letters 0,1,2,3 are |a><b| indexed by 2*a+b, -1 is identity.
def guard(s,t):
    u={t+i:v for i,v in enumerate(s) if v!=-1}
    for i in list(u):
        for j in [i-1,i+1]:
            if j not in u:u[j]=0
    return u
def mul(*args):
    z={}
    for a in args:
        for i,f in a.items():
            if i in z:
                if (z[i]&1)!=f//2:return {}
                z[i]=(z[i]&2)|(f&1)
            else:z[i]=f
    for i,x in z.items():
        if x&z.get(i+1,0):return {}
    zeros=[i for i,f in z.items() if f==0 and not z.get(i+1,0) and not z.get(i-1,0)]
    nz={i:f for i,f in z.items() if f}
    out={}
    for s in product([0,1],repeat=len(zeros)):
        e=nz.copy()
        for j,a in zip(zeros,s):
            if a:e[j]=3
        if any(i+1 in e and e[i+1]&a for i,a in e.items()):continue
        w=tuple(e.get(i,-1) for i in range(min(e),max(e)+1)) if e else ()
        out[w]=out.get(w,0)+(-1)**sum(s)
    return out
def add(a,b,s=1):
    for i,j in b.items():
        v=a.get(i,0)+s*j
        if v:a[i]=v
        elif i in a:del a[i]
def Hams():
    H={(1,):1,(2,):1}
    P={}
    for q in H:
        P[q]=2
        P[(3,-1)+q]=-2
        P[q+(-1,3)]=-2
    K={}
    for j in [-1,0,1,2]:
        s=1 if j%2 else -1
        for a,b,c in product(H,repeat=3):
            u,v,w=guard(a,j),guard(b,0),guard(c,1)
            add(K,mul(u,v,w),s)
            add(K,mul(u,w,v),-s)
            add(K,mul(v,w,u),-s)
            add(K,mul(w,v,u),s)
    return H,P,K
def basis(r):
    return [x for l in range(1,r+1) for x in product([-1,1,2,3],repeat=l)
            if x[0]!=-1 and x[-1]!=-1 and all(u<0 or v<0 or not (u&v) for u,v in zip(x,x[1:]))]
def comm(a,h):
    out={}
    x=guard(a,0)
    for b,v in h.items():
        for j in range(-len(b),len(a)+1):
            y=guard(b,j)
            add(out,mul(x,y),v)
            add(out,mul(y,x),-v)
    return out
def matrix(B,H):
    rows=defaultdict(dict)
    for j,b in enumerate(B):
        for k,h in enumerate(H):
            for m,v in comm(b,h).items():rows[m][3*j+k]=v
    return list(rows.values())
def pivots(rows):
    P={}
    for r in sorted(rows,key=len):
        r=r.copy()
        while r:
            i=max(r)
            if i not in P:
                P[i]={j:F(v,r[i]) for j,v in r.items()}
                break
            add(r,P[i],-r[i])
    return P
def run(r):
    B=basis(r)
    H=Hams()
    print(H)
    rows=matrix(B,H)
    P=pivots(rows)
    print(r,len(B),len(rows),len(P),3*len(B)-len(P))
    print('free',[(B[i//3],i%3) for i in range(3*len(B)) if i not in P][:20])
run(5)
```

### 2026-12-25T09:16:20.390133+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "({(1,): 1, (2,): 1}, {(1,): 2, (3, -1, 1): -2, (1, -1, 3): -2, (2,): 2, (3, -1, 2): -2, (2, -1, 3): -2}, {(1, 2, 1): -2, (2, 1, 2): -2, (1,): -2, (3, -1, 1): 1, (2,): -2, (3, -1, 2): 1, (1, -1, 3): 1, (2, -1, 3): 1})\n5 105 862 299 16\nfree [((1,), 0), ((1,), 1), ((1,), 2), ((2,), 0), ((3,), 0), ((3,), 1), ((3,), 2), ((1, 2), 0), ((1, 2), 1), ((1, 2), 2), ((2, 1), 0), ((2, 1), 1), ((1, -1, 1), 0), ((1, -1, 3), 0), ((1, -1, 3), 1), ((1, 2, 1), 0)]\n",
  "stderr": ""
}
```

### 2026-12-25T09:16:35.444877+00:00 · Research note

Use vanishing of any active component to eliminate all three components at that word until saturation.

### 2026-12-25T09:16:35.445212+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from functools import lru_cache

# Letters 0,1,2,3 are |a><b| indexed by 2*a+b, -1 is identity.
def guard(s,t):
    u={t+i:v for i,v in enumerate(s) if v!=-1}
    for i in list(u):
        for j in [i-1,i+1]:
            if j not in u:u[j]=0
    return u
def mul(*args):
    z={}
    for a in args:
        for i,f in a.items():
            if i in z:
                if (z[i]&1)!=f//2:return {}
                z[i]=(z[i]&2)|(f&1)
            else:z[i]=f
    for i,x in z.items():
        if x&z.get(i+1,0):return {}
    zeros=[i for i,f in z.items() if f==0 and not z.get(i+1,0) and not z.get(i-1,0)]
    nz={i:f for i,f in z.items() if f}
    out={}
    for s in product([0,1],repeat=len(zeros)):
        e=nz.copy()
        for j,a in zip(zeros,s):
            if a:e[j]=3
        if any(i+1 in e and e[i+1]&a for i,a in e.items()):continue
        w=tuple(e.get(i,-1) for i in range(min(e),max(e)+1)) if e else ()
        out[w]=out.get(w,0)+(-1)**sum(s)
    return out
def add(a,b,s=1):
    for i,j in b.items():
        v=a.get(i,0)+s*j
        if v:a[i]=v
        elif i in a:del a[i]
def Hams():
    H={(1,):1,(2,):1}
    P={}
    for q in H:
        P[q]=2
        P[(3,-1)+q]=-2
        P[q+(-1,3)]=-2
    K={}
    for j in [-1,0,1,2]:
        s=1 if j%2 else -1
        for a,b,c in product(H,repeat=3):
            u,v,w=guard(a,j),guard(b,0),guard(c,1)
            add(K,mul(u,v,w),s)
            add(K,mul(u,w,v),-s)
            add(K,mul(v,w,u),-s)
            add(K,mul(w,v,u),s)
    return H,P,K
def basis(r):
    return [x for l in range(1,r+1) for x in product([-1,1,2,3],repeat=l)
            if x[0]!=-1 and x[-1]!=-1 and all(u<0 or v<0 or not (u&v) for u,v in zip(x,x[1:]))]
def comm(a,h):
    out={}
    x=guard(a,0)
    for b,v in h.items():
        for j in range(-len(b),len(a)+1):
            y=guard(b,j)
            add(out,mul(x,y),v)
            add(out,mul(y,x),-v)
    return out
def matrix(B,H):
    rows=defaultdict(dict)
    for j,b in enumerate(B):
        for k,h in enumerate(H):
            for m,v in comm(b,h).items():rows[m][3*j+k]=v
    return list(rows.values())
def pivots(rows):
    P={}
    for r in sorted(rows,key=len):
        r=r.copy()
        while r:
            i=max(r)
            if i not in P:
                P[i]={j:F(v,r[i]) for j,v in r.items()}
                break
            add(r,P[i],-r[i])
    return P
def test_r(r):
    B=basis(r)
    H=Hams()
    rows=matrix(B,H)
    P=pivots(rows)
    supp=[]
    Y=[]
    for i in range(3*len(B)):
        if i not in P: Y.append({i:F(1)})
        else:
            y={}
            for j,v in P[i].items():
                if i!=j:add(y,Y[j],-v)
            Y.append(y)
    for k in range(3):
        supp.append(set(b for i,b in enumerate(B) if Y[3*i+k]))
    print('initial',r,len(B),len(rows),len(P),3*len(B)-len(P),list(map(len,supp)),[max(map(len,s)) for s in supp])
    for mask in ([0,1,2],[0,2],[0,1],[0]):
        subset=set.intersection(*(supp[k] for k in mask))
        while True:
            no=[Y[3*i+k] for i,b in enumerate(B) for k in range(3) if k not in mask or b not in subset]
            q=pivots(no)
            def red(v):
                v=v.copy()
                for k in sorted(q,reverse=True):
                    if k in v:add(v,q[k],-v[k])
                return v
            cut=set(b for i,b in enumerate(B) if all(red(Y[3*i+k]) for k in mask))
            if cut==subset:break
            subset=cut
        print(mask,len(cut),3*len(B)-len(P)-len(q),max(map(len,cut)),[''.join('.abn'[i%4] if i!=-1 else '_' for i in v) for v in sorted(cut)][:45])
test_r(5)
test_r(6)
```

### 2026-12-25T09:16:37.835978+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "initial 5 105 862 299 16 [53, 21, 23] [5, 4, 4]\n[0, 1, 2] 8 7 3 ['a', 'a_n', 'aba', 'b', 'b_n', 'bab', 'n_a', 'n_b']\n[0, 2] 8 4 3 ['a', 'a_n', 'aba', 'b', 'b_n', 'bab', 'n_a', 'n_b']\n[0, 1] 6 3 3 ['a', 'a_n', 'b', 'b_n', 'n_a', 'n_b']\n[0] 2 1 1 ['a', 'b']\ninitial 6 272 2244 793 23 [116, 43, 33] [6, 6, 5]\n[0, 1, 2] 8 7 3 ['a', 'a_n', 'aba', 'b', 'b_n', 'bab', 'n_a', 'n_b']\n[0, 2] 8 4 3 ['a', 'a_n', 'aba', 'b', 'b_n', 'bab', 'n_a', 'n_b']\n[0, 1] 6 3 3 ['a', 'a_n', 'b', 'b_n', 'n_a', 'n_b']\n[0] 2 1 1 ['a', 'b']\n",
  "stderr": ""
}
```

### 2026-12-25T09:16:46.138882+00:00 · Research note

Change to X, density-assisted flip, and triple-flip coordinates. Test the open chart with nonzero bare flip.

### 2026-12-25T09:16:46.139227+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from functools import lru_cache

# Letters 0,1,2,3 are |a><b| indexed by 2*a+b, -1 is identity.
def guard(s,t):
    u={t+i:v for i,v in enumerate(s) if v!=-1}
    for i in list(u):
        for j in [i-1,i+1]:
            if j not in u:u[j]=0
    return u
def mul(*args):
    z={}
    for a in args:
        for i,f in a.items():
            if i in z:
                if (z[i]&1)!=f//2:return {}
                z[i]=(z[i]&2)|(f&1)
            else:z[i]=f
    for i,x in z.items():
        if x&z.get(i+1,0):return {}
    zeros=[i for i,f in z.items() if f==0 and not z.get(i+1,0) and not z.get(i-1,0)]
    nz={i:f for i,f in z.items() if f}
    out={}
    for s in product([0,1],repeat=len(zeros)):
        e=nz.copy()
        for j,a in zip(zeros,s):
            if a:e[j]=3
        if any(i+1 in e and e[i+1]&a for i,a in e.items()):continue
        w=tuple(e.get(i,-1) for i in range(min(e),max(e)+1)) if e else ()
        out[w]=out.get(w,0)+(-1)**sum(s)
    return out
def add(a,b,s=1):
    for i,j in b.items():
        v=a.get(i,0)+s*j
        if v:a[i]=v
        elif i in a:del a[i]
def Hams():
    H={(1,):1,(2,):1}
    P={}
    for q in H:
        P[q]=2
        P[(3,-1)+q]=-2
        P[q+(-1,3)]=-2
    K={}
    for j in [-1,0,1,2]:
        s=1 if j%2 else -1
        for a,b,c in product(H,repeat=3):
            u,v,w=guard(a,j),guard(b,0),guard(c,1)
            add(K,mul(u,v,w),s)
            add(K,mul(u,w,v),-s)
            add(K,mul(v,w,u),-s)
            add(K,mul(w,v,u),s)
    return H,{i:1 for i in P if len(i)>1},{(1,2,1):1,(2,1,2):1}
def basis(r):
    return [x for l in range(1,r+1) for x in product([-1,1,2,3],repeat=l)
            if x[0]!=-1 and x[-1]!=-1 and all(u<0 or v<0 or not (u&v) for u,v in zip(x,x[1:]))]
def comm(a,h):
    out={}
    x=guard(a,0)
    for b,v in h.items():
        for j in range(-len(b),len(a)+1):
            y=guard(b,j)
            add(out,mul(x,y),v)
            add(out,mul(y,x),-v)
    return out
def matrix(B,H):
    rows=defaultdict(dict)
    for j,b in enumerate(B):
        for k,h in enumerate(H):
            for m,v in comm(b,h).items():rows[m][3*j+k]=v
    return list(rows.values())
def pivots(rows):
    P={}
    for r in sorted(rows,key=len):
        r=r.copy()
        while r:
            i=max(r)
            if i not in P:
                P[i]={j:F(v,r[i]) for j,v in r.items()}
                break
            add(r,P[i],-r[i])
    return P
def test_r(r):
    B=basis(r)
    H=Hams()
    rows=matrix(B,H)
    P=pivots(rows)
    supp=[]
    Y=[]
    for i in range(3*len(B)):
        if i not in P: Y.append({i:F(1)})
        else:
            y={}
            for j,v in P[i].items():
                if i!=j:add(y,Y[j],-v)
            Y.append(y)
    for k in range(3):
        supp.append(set(b for i,b in enumerate(B) if Y[3*i+k]))
    print('initial',r,len(B),len(rows),len(P),3*len(B)-len(P),list(map(len,supp)),[max(map(len,s)) for s in supp])
    for mask in ([0,1,2],[0,2],[0,1],[0]):
        subset=set.intersection(*(supp[k] for k in mask))
        while True:
            no=[Y[3*i+k] for i,b in enumerate(B) for k in range(3) if k not in mask or b not in subset]
            q=pivots(no)
            def red(v):
                v=v.copy()
                for k in sorted(q,reverse=True):
                    if k in v:add(v,q[k],-v[k])
                return v
            cut=set(b for i,b in enumerate(B) if all(red(Y[3*i+k]) for k in mask))
            if cut==subset:break
            subset=cut
        print(mask,len(cut),3*len(B)-len(P)-len(q),max(map(len,cut)),[''.join('.abn'[i%4] if i!=-1 else '_' for i in v) for v in sorted(cut)][:45])
test_r(6)
```

### 2026-12-25T09:16:47.353641+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "initial 6 272 2244 793 23 [112, 43, 33] [6, 6, 5]\n[0, 1, 2] 8 7 3 ['a', 'a_n', 'aba', 'b', 'b_n', 'bab', 'n_a', 'n_b']\n[0, 2] 4 3 3 ['a', 'aba', 'b', 'bab']\n[0, 1] 6 3 3 ['a', 'a_n', 'b', 'b_n', 'n_a', 'n_b']\n[0] 2 1 1 ['a', 'b']\n",
  "stderr": ""
}
```

### 2026-12-25T09:16:53.601945+00:00 · Research note

Inspect the remaining one-dimensional quotient modulo the six symmetric tensors at range seven.

### 2026-12-25T09:16:53.602275+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from functools import lru_cache

# Letters 0,1,2,3 are |a><b| indexed by 2*a+b, -1 is identity.
def guard(s,t):
    u={t+i:v for i,v in enumerate(s) if v!=-1}
    for i in list(u):
        for j in [i-1,i+1]:
            if j not in u:u[j]=0
    return u
def mul(*args):
    z={}
    for a in args:
        for i,f in a.items():
            if i in z:
                if (z[i]&1)!=f//2:return {}
                z[i]=(z[i]&2)|(f&1)
            else:z[i]=f
    for i,x in z.items():
        if x&z.get(i+1,0):return {}
    zeros=[i for i,f in z.items() if f==0 and not z.get(i+1,0) and not z.get(i-1,0)]
    nz={i:f for i,f in z.items() if f}
    out={}
    for s in product([0,1],repeat=len(zeros)):
        e=nz.copy()
        for j,a in zip(zeros,s):
            if a:e[j]=3
        if any(i+1 in e and e[i+1]&a for i,a in e.items()):continue
        w=tuple(e.get(i,-1) for i in range(min(e),max(e)+1)) if e else ()
        out[w]=out.get(w,0)+(-1)**sum(s)
    return out
def add(a,b,s=1):
    for i,j in b.items():
        v=a.get(i,0)+s*j
        if v:a[i]=v
        elif i in a:del a[i]
def Hams():
    H={(1,):1,(2,):1}
    P={}
    for q in H:
        P[q]=2
        P[(3,-1)+q]=-2
        P[q+(-1,3)]=-2
    K={}
    for j in [-1,0,1,2]:
        s=1 if j%2 else -1
        for a,b,c in product(H,repeat=3):
            u,v,w=guard(a,j),guard(b,0),guard(c,1)
            add(K,mul(u,v,w),s)
            add(K,mul(u,w,v),-s)
            add(K,mul(v,w,u),-s)
            add(K,mul(w,v,u),s)
    return H,{i:1 for i in P if len(i)>1},{(1,2,1):1,(2,1,2):1}
def basis(r):
    return [x for l in range(1,r+1) for x in product([-1,1,2,3],repeat=l)
            if x[0]!=-1 and x[-1]!=-1 and all(u<0 or v<0 or not (u&v) for u,v in zip(x,x[1:]))]
def comm(a,h):
    out={}
    x=guard(a,0)
    for b,v in h.items():
        for j in range(-len(b),len(a)+1):
            y=guard(b,j)
            add(out,mul(x,y),v)
            add(out,mul(y,x),-v)
    return out
def matrix(B,H):
    rows=defaultdict(dict)
    for j,b in enumerate(B):
        for k,h in enumerate(H):
            for m,v in comm(b,h).items():rows[m][3*j+k]=v
    return list(rows.values())
def pivots(rows):
    P={}
    for r in sorted(rows,key=len):
        r=r.copy()
        while r:
            i=max(r)
            if i not in P:
                P[i]={j:F(v,r[i]) for j,v in r.items()}
                break
            add(r,P[i],-r[i])
    return P
def test_r(r):
    B=basis(r)
    H=Hams()
    rows=matrix(B,H)
    P=pivots(rows)
    supp=[]
    Y=[]
    for i in range(3*len(B)):
        if i not in P: Y.append({i:F(1)})
        else:
            y={}
            for j,v in P[i].items():
                if i!=j:add(y,Y[j],-v)
            Y.append(y)
    for k in range(3):
        supp.append(set(b for i,b in enumerate(B) if Y[3*i+k]))
    print('initial',r,len(B),len(rows),len(P),3*len(B)-len(P),list(map(len,supp)),[max(map(len,s)) for s in supp])
    for mask in ([0,1,2],[0,2],[0,1],[0]):
        subset=set.intersection(*(supp[k] for k in mask))
        while True:
            no=[Y[3*i+k] for i,b in enumerate(B) for k in range(3) if k not in mask or b not in subset]
            q=pivots(no)
            def red(v):
                v=v.copy()
                for k in sorted(q,reverse=True):
                    if k in v:add(v,q[k],-v[k])
                return v
            cut=set(b for i,b in enumerate(B) if all(red(Y[3*i+k]) for k in mask))
            if cut==subset:break
            subset=cut
        print(mask,len(cut),3*len(B)-len(P)-len(q),max(map(len,cut)),[''.join('.abn'[i%4] if i!=-1 else '_' for i in v) for v in sorted(cut)][:45])
        if len(mask)==3:
            for i,b in enumerate(B):
                if b in cut:print(b,[{j:str(v) for j,v in red(Y[3*i+k]).items()} for k in mask])
test_r(7)
```

### 2026-12-25T09:17:01.632863+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "initial 7 715 5895 2118 27 [240, 75, 77] [7, 6, 6]\n[0, 1, 2] 8 7 3 ['a', 'a_n', 'aba', 'b', 'b_n', 'bab', 'n_a', 'n_b']\n(1,) [{0: '1'}, {1: '1'}, {2: '1'}]\n(2,) [{0: '1'}, {4: '1'}, {4: '-2', 1: '2', 2: '1'}]\n(1, -1, 3) [{4: '1'}, {22: '1'}, {23: '1'}]\n(1, 2, 1) [{1: '2', 2: '1', 4: '-2'}, {23: '1'}, {26: '1'}]\n(2, -1, 3) [{1: '1'}, {22: '1'}, {23: '1'}]\n(2, 1, 2) [{2: '1'}, {23: '1'}, {26: '1'}]\n(3, -1, 1) [{4: '1'}, {22: '1'}, {23: '1'}]\n(3, -1, 2) [{1: '1'}, {22: '1'}, {23: '1'}]\n[0, 2] 4 3 3 ['a', 'aba', 'b', 'bab']\n[0, 1] 6 3 3 ['a', 'a_n', 'b', 'b_n', 'n_a', 'n_b']\n[0] 2 1 1 ['a', 'b']\n",
  "stderr": ""
}
```

### 2026-12-25T09:17:23.924654+00:00 · Research note

After saturation, check equality of coefficients in the first copy and independence of the three exterior brackets directly by rational elimination.

### 2026-12-25T09:17:23.925064+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from collections import defaultdict
from fractions import Fraction as F
from itertools import product

# Letters 0,1,2,3 are |a><b| indexed by 2*a+b, -1 is identity.
def guard(s,t):
    u={t+i:v for i,v in enumerate(s) if v!=-1}
    for i in list(u):
        for j in [i-1,i+1]:
            if j not in u:u[j]=0
    return u
def mul(*args):
    z={}
    for a in args:
        for i,f in a.items():
            if i in z:
                if (z[i]&1)!=f//2:return {}
                z[i]=(z[i]&2)|(f&1)
            else:z[i]=f
    for i,x in z.items():
        if x&z.get(i+1,0):return {}
    zeros=[i for i,f in z.items() if f==0 and not z.get(i+1,0) and not z.get(i-1,0)]
    nz={i:f for i,f in z.items() if f}
    out={}
    for s in product([0,1],repeat=len(zeros)):
        e=nz.copy()
        for j,a in zip(zeros,s):
            if a:e[j]=3
        if any(i+1 in e and e[i+1]&a for i,a in e.items()):continue
        w=tuple(e.get(i,-1) for i in range(min(e),max(e)+1)) if e else ()
        out[w]=out.get(w,0)+(-1)**sum(s)
    return out
def add(a,b,s=1):
    for i,j in b.items():
        v=a.get(i,0)+s*j
        if v:a[i]=v
        elif i in a:del a[i]
def Hams():
    H={(1,):1,(2,):1}
    P={}
    for q in H:
        P[q]=2
        P[(3,-1)+q]=-2
        P[q+(-1,3)]=-2
    K={}
    for j in [-1,0,1,2]:
        s=1 if j%2 else -1
        for a,b,c in product(H,repeat=3):
            u,v,w=guard(a,j),guard(b,0),guard(c,1)
            add(K,mul(u,v,w),s)
            add(K,mul(u,w,v),-s)
            add(K,mul(v,w,u),-s)
            add(K,mul(w,v,u),s)
    return H,P,K
def basis(r):
    return [x for l in range(1,r+1) for x in product([-1,1,2,3],repeat=l)
            if x[0]!=-1 and x[-1]!=-1 and all(u<0 or v<0 or not (u&v) for u,v in zip(x,x[1:]))]
def comm(a,h):
    out={}
    x=guard(a,0)
    for b,v in h.items():
        for j in range(-len(b),len(a)+1):
            y=guard(b,j)
            add(out,mul(x,y),v)
            add(out,mul(y,x),-v)
    return out
def matrix(B,H):
    rows=defaultdict(dict)
    for j,b in enumerate(B):
        for k,h in enumerate(H):
            for m,v in comm(b,h).items():rows[m][3*j+k]=v
    return list(rows.values())
def pivots(rows):
    P={}
    for r in sorted(rows,key=len):
        r=r.copy()
        while r:
            i=max(r)
            if i not in P:
                P[i]={j:F(v,r[i]) for j,v in r.items()}
                break
            add(r,P[i],-r[i])
    return P
def test_r(r):
    B=basis(r)
    orig,P,K=Hams()
    H=[orig,{i:1 for i in P if len(i)>1},{(1,2,1):1,(2,1,2):1}]
    a={}; add(a,H[0],2);add(a,H[1],-2);check(a==P)
    a={};add(a,H[0],-2);add(a,H[1]);add(a,H[2],-2);check(a==K)
    rows=matrix(B,H)
    P=pivots(rows)
    supp=[]
    Y=[]
    for i in range(3*len(B)):
        if i not in P: Y.append({i:F(1)})
        else:
            y={}
            for j,v in P[i].items():
                if i!=j:add(y,Y[j],-v)
            Y.append(y)
    for k in range(3):
        supp.append(set(b for i,b in enumerate(B) if Y[3*i+k]))
    print('r, words, equations, rank, kernel',r,len(B),len(rows),len(P),3*len(B)-len(P))
    check(len(B)==715 and len(rows)==5895 and len(P)==2118)
    for mask in ([0,1,2],[0,2],[0,1],[0]):
        subset=set.intersection(*(supp[k] for k in mask))
        while True:
            no=[Y[3*i+k] for i,b in enumerate(B) for k in range(3) if k not in mask or b not in subset]
            q=pivots(no)
            def red(v):
                v=v.copy()
                for k in sorted(q,reverse=True):
                    if k in v:add(v,q[k],-v[k])
                return v
            cut=set(b for i,b in enumerate(B) if all(red(Y[3*i+k]) for k in mask))
            if cut==subset:break
            subset=cut
        # All first-copy words agree within each active Hamiltonian group.
        check(cut==set().union(*(set(H[k]) for k in mask)))
        first=[red(y) for y in Y[::3]]
        for k in mask:
            check(all(first[B.index(t)]==first[B.index(next(iter(H[k])))] for t in H[k]))
        print('active',mask,'saturated support',len(cut),'projected to span of active forces')
    # Ordinary exterior square has zero kernel.
    check(len(pivots([bracket(H[i],H[j]) for i,j in [(0,1),(0,2),(1,2)]]))==3)
    print('independent pairwise brackets')
def bracket(a,b):
    z={}
    for t,v in a.items():add(z,comm(t,b),v)
    return z
test_r(7)
```

### 2026-12-25T09:17:28.580728+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 1,
  "stdout": "r, words, equations, rank, kernel 7 715 5895 2118 27\n",
  "stderr": "Traceback (most recent call last):\n  File \"<string>\", line 133, in <module>\n  File \"<string>\", line 124, in test_r\n  File \"<string>\", line 2, in check\nArithmeticError: test failed\n"
}
```

### 2026-12-25T09:17:42.979809+00:00 · Research note

The unspecialized seven-dimensional lift can distinguish the two assisted-flip orientations. Transfer one equality on bare flips to all copies before testing membership in the Hamiltonian span.

### 2026-12-25T09:17:42.980179+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from collections import defaultdict
from fractions import Fraction as F
from itertools import product

# Letters 0,1,2,3 are |a><b| indexed by 2*a+b, -1 is identity.
def guard(s,t):
    u={t+i:v for i,v in enumerate(s) if v!=-1}
    for i in list(u):
        for j in [i-1,i+1]:
            if j not in u:u[j]=0
    return u
def mul(*args):
    z={}
    for a in args:
        for i,f in a.items():
            if i in z:
                if (z[i]&1)!=f//2:return {}
                z[i]=(z[i]&2)|(f&1)
            else:z[i]=f
    for i,x in z.items():
        if x&z.get(i+1,0):return {}
    zeros=[i for i,f in z.items() if f==0 and not z.get(i+1,0) and not z.get(i-1,0)]
    nz={i:f for i,f in z.items() if f}
    out={}
    for s in product([0,1],repeat=len(zeros)):
        e=nz.copy()
        for j,a in zip(zeros,s):
            if a:e[j]=3
        if any(i+1 in e and e[i+1]&a for i,a in e.items()):continue
        w=tuple(e.get(i,-1) for i in range(min(e),max(e)+1)) if e else ()
        out[w]=out.get(w,0)+(-1)**sum(s)
    return out
def add(a,b,s=1):
    for i,j in b.items():
        v=a.get(i,0)+s*j
        if v:a[i]=v
        elif i in a:del a[i]
def Hams():
    H={(1,):1,(2,):1}
    P={}
    for q in H:
        P[q]=2
        P[(3,-1)+q]=-2
        P[q+(-1,3)]=-2
    K={}
    for j in [-1,0,1,2]:
        s=1 if j%2 else -1
        for a,b,c in product(H,repeat=3):
            u,v,w=guard(a,j),guard(b,0),guard(c,1)
            add(K,mul(u,v,w),s)
            add(K,mul(u,w,v),-s)
            add(K,mul(v,w,u),-s)
            add(K,mul(w,v,u),s)
    return H,P,K
def basis(r):
    return [x for l in range(1,r+1) for x in product([-1,1,2,3],repeat=l)
            if x[0]!=-1 and x[-1]!=-1 and all(u<0 or v<0 or not (u&v) for u,v in zip(x,x[1:]))]
def comm(a,h):
    out={}
    x=guard(a,0)
    for b,v in h.items():
        for j in range(-len(b),len(a)+1):
            y=guard(b,j)
            add(out,mul(x,y),v)
            add(out,mul(y,x),-v)
    return out
def matrix(B,H):
    rows=defaultdict(dict)
    for j,b in enumerate(B):
        for k,h in enumerate(H):
            for m,v in comm(b,h).items():rows[m][3*j+k]=v
    return list(rows.values())
def pivots(rows):
    P={}
    for r in sorted(rows,key=len):
        r=r.copy()
        while r:
            i=max(r)
            if i not in P:
                P[i]={j:F(v,r[i]) for j,v in r.items()}
                break
            add(r,P[i],-r[i])
    return P
def test_r(r):
    B=basis(r)
    orig,P,K=Hams()
    H=[orig,{i:1 for i in P if len(i)>1},{(1,2,1):1,(2,1,2):1}]
    a={}; add(a,H[0],2);add(a,H[1],-2);check(a==P)
    a={};add(a,H[0],-2);add(a,H[1]);add(a,H[2],-2);check(a==K)
    rows=matrix(B,H)
    P=pivots(rows)
    supp=[]
    Y=[]
    for i in range(3*len(B)):
        if i not in P: Y.append({i:F(1)})
        else:
            y={}
            for j,v in P[i].items():
                if i!=j:add(y,Y[j],-v)
            Y.append(y)
    for k in range(3):
        supp.append(set(b for i,b in enumerate(B) if Y[3*i+k]))
    print('r, words, equations, rank, kernel',r,len(B),len(rows),len(P),3*len(B)-len(P))
    check(len(B)==715 and len(rows)==5895 and len(P)==2118)
    for mask in ([0,1,2],[0,2],[0,1],[0]):
        subset=set.intersection(*(supp[k] for k in mask))
        while True:
            no=[Y[3*i+k] for i,b in enumerate(B) for k in range(3) if k not in mask or b not in subset]
            q=pivots(no)
            def red(v):
                v=v.copy()
                for k in sorted(q,reverse=True):
                    if k in v:add(v,q[k],-v[k])
                return v
            cut=set(b for i,b in enumerate(B) if all(red(Y[3*i+k]) for k in mask))
            if cut==subset:break
            subset=cut
        # All first-copy words agree within each active Hamiltonian group.
        check(cut==set().union(*(set(H[k]) for k in mask)))
        # Bare raising and lowering agree in the first copy.
        u,v=B.index((1,)),B.index((2,))
        check(red(Y[3*u])==red(Y[3*v]))
        # Therefore they agree in every copy since the bare coefficient is nonzero.
        for k in range(3):
            a=Y[3*u+k].copy()
            add(a,Y[3*v+k],-1)
            no.append(a)
        q=pivots(no)
        first=[red(y) for y in Y[::3]]
        for k in mask:
            check(all(first[B.index(t)]==first[B.index(next(iter(H[k])))] for t in H[k]))
        print('active',mask,'saturated support',len(cut),'projected to span of active forces')
    # Ordinary exterior square has zero kernel.
    check(len(pivots([bracket(H[i],H[j]) for i,j in [(0,1),(0,2),(1,2)]]))==3)
    print('independent pairwise brackets')
def bracket(a,b):
    z={}
    for t,v in a.items():add(z,comm(t,b),v)
    return z
test_r(7)
```

### 2026-12-25T09:17:47.329838+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "r, words, equations, rank, kernel 7 715 5895 2118 27\nactive [0, 1, 2] saturated support 8 projected to span of active forces\nactive [0, 2] saturated support 4 projected to span of active forces\nactive [0, 1] saturated support 6 projected to span of active forces\nactive [0] saturated support 2 projected to span of active forces\nindependent pairwise brackets\n",
  "stderr": ""
}
```

### 2026-12-25T09:18:13.430218+00:00 · Research note

Independently compare K on all allowed 12-site configurations and short commutators on a fixed subsample using direct projected matrix units.

### 2026-12-25T09:18:13.430630+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from collections import defaultdict
from fractions import Fraction as F
from itertools import product

# Letters 0,1,2,3 are |a><b| indexed by 2*a+b, -1 is identity.
def guard(s,t):
    u={t+i:v for i,v in enumerate(s) if v!=-1}
    for i in list(u):
        for j in [i-1,i+1]:
            if j not in u:u[j]=0
    return u
def mul(*args):
    z={}
    for a in args:
        for i,f in a.items():
            if i in z:
                if (z[i]&1)!=f//2:return {}
                z[i]=(z[i]&2)|(f&1)
            else:z[i]=f
    for i,x in z.items():
        if x&z.get(i+1,0):return {}
    zeros=[i for i,f in z.items() if f==0 and not z.get(i+1,0) and not z.get(i-1,0)]
    nz={i:f for i,f in z.items() if f}
    out={}
    for s in product([0,1],repeat=len(zeros)):
        e=nz.copy()
        for j,a in zip(zeros,s):
            if a:e[j]=3
        if any(i+1 in e and e[i+1]&a for i,a in e.items()):continue
        w=tuple(e.get(i,-1) for i in range(min(e),max(e)+1)) if e else ()
        out[w]=out.get(w,0)+(-1)**sum(s)
    return out
def add(a,b,s=1):
    for i,j in b.items():
        v=a.get(i,0)+s*j
        if v:a[i]=v
        elif i in a:del a[i]
def Hams():
    H={(1,):1,(2,):1}
    P={}
    for q in H:
        P[q]=2
        P[(3,-1)+q]=-2
        P[q+(-1,3)]=-2
    K={}
    for j in [-1,0,1,2]:
        s=1 if j%2 else -1
        for a,b,c in product(H,repeat=3):
            u,v,w=guard(a,j),guard(b,0),guard(c,1)
            add(K,mul(u,v,w),s)
            add(K,mul(u,w,v),-s)
            add(K,mul(v,w,u),-s)
            add(K,mul(w,v,u),s)
    return H,P,K
def basis(r):
    return [x for l in range(1,r+1) for x in product([-1,1,2,3],repeat=l)
            if x[0]!=-1 and x[-1]!=-1 and all(u<0 or v<0 or not (u&v) for u,v in zip(x,x[1:]))]
def comm(a,h):
    out={}
    x=guard(a,0)
    for b,v in h.items():
        for j in range(-len(b),len(a)+1):
            y=guard(b,j)
            add(out,mul(x,y),v)
            add(out,mul(y,x),-v)
    return out
def matrix(B,H):
    rows=defaultdict(dict)
    for j,b in enumerate(B):
        for k,h in enumerate(H):
            for m,v in comm(b,h).items():rows[m][3*j+k]=v
    return list(rows.values())
def pivots(rows):
    P={}
    for r in sorted(rows,key=len):
        r=r.copy()
        while r:
            i=max(r)
            if i not in P:
                P[i]={j:F(v,r[i]) for j,v in r.items()}
                break
            add(r,P[i],-r[i])
    return P
def test_r(r):
    B=basis(r)
    orig,P,K=Hams()
    H=[orig,{i:1 for i in P if len(i)>1},{(1,2,1):1,(2,1,2):1}]
    a={}; add(a,H[0],2);add(a,H[1],-2);check(a==P)
    a={};add(a,H[0],-2);add(a,H[1]);add(a,H[2],-2);check(a==K)
    rows=matrix(B,H)
    P=pivots(rows)
    supp=[]
    Y=[]
    for i in range(3*len(B)):
        if i not in P: Y.append({i:F(1)})
        else:
            y={}
            for j,v in P[i].items():
                if i!=j:add(y,Y[j],-v)
            Y.append(y)
    for k in range(3):
        supp.append(set(b for i,b in enumerate(B) if Y[3*i+k]))
    print('r, words, equations, rank, kernel',r,len(B),len(rows),len(P),3*len(B)-len(P))
    check(len(B)==715 and len(rows)==5895 and len(P)==2118)
    for mask in ([0,1,2],[0,2],[0,1],[0]):
        subset=set.intersection(*(supp[k] for k in mask))
        while True:
            no=[Y[3*i+k] for i,b in enumerate(B) for k in range(3) if k not in mask or b not in subset]
            q=pivots(no)
            def red(v):
                v=v.copy()
                for k in sorted(q,reverse=True):
                    if k in v:add(v,q[k],-v[k])
                return v
            cut=set(b for i,b in enumerate(B) if all(red(Y[3*i+k]) for k in mask))
            if cut==subset:break
            subset=cut
        # All first-copy words agree within each active Hamiltonian group.
        check(cut==set().union(*(set(H[k]) for k in mask)))
        # Bare raising and lowering agree in the first copy.
        u,v=B.index((1,)),B.index((2,))
        check(red(Y[3*u])==red(Y[3*v]))
        # Therefore they agree in every copy since the bare coefficient is nonzero.
        for k in range(3):
            a=Y[3*u+k].copy()
            add(a,Y[3*v+k],-1)
            no.append(a)
        q=pivots(no)
        first=[red(y) for y in Y[::3]]
        for k in mask:
            check(all(first[B.index(t)]==first[B.index(next(iter(H[k])))] for t in H[k]))
        print('active',mask,'saturated support',len(cut),'projected to span of active forces')
    # Ordinary exterior square has zero kernel.
    check(len(pivots([bracket(H[i],H[j]) for i,j in [(0,1),(0,2),(1,2)]]))==3)
    print('independent pairwise brackets')
def bracket(a,b):
    z={}
    for t,v in a.items():add(z,comm(t,b),v)
    return z

# Independent direct projected actions on a small ring.
def direct(n):
    S={i for i in range(1<<n) if not i&(2*i | (i>>(n-1)))}
    H,P,K=Hams()
    def act(z,x):
        r={}
        for w,a in z.items():
            for t in range(n):
                y=x
                for j,k in enumerate(w):
                    site=(j+t)%n
                    if k!=-1:
                        if x>>site&1!=k%2:break
                        if k!=3:y^=1<<site
                else:
                    if y in S:add(r,{y:a})
        return r
    def half(x,b):
        return {x^(1<<j):1 for j in range(b,n,2) if x^(1<<j) in S}
    def after(op,z):
        w={}
        for y,a in z.items():add(w,op(y),a)
        return w
    def dif(x,y):
        add(x,y,-1)
        return x
    def bracket0(f,g):
        return lambda x:dif(after(f,g(x)),after(g,f(x)))
    even,odd=lambda x:half(x,0),lambda x:half(x,1)
    kk=bracket0(lambda x:dif(odd(x),even(x)),bracket0(even,odd))
    for x in sorted(S):check(act(K,x)==kk(x))
    for w in basis(4):
        f=lambda x:act({w:1},x)
        z=comm(w,K)
        for x in sorted(S)[::23]:
            check(bracket0(f,kk)(x)==act(z,x))
    print('direct ring check',n,len(S))
direct(12)
test_r(7)
```

### 2026-12-25T09:18:18.770184+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "direct ring check 12 322\nr, words, equations, rank, kernel 7 715 5895 2118 27\nactive [0, 1, 2] saturated support 8 projected to span of active forces\nactive [0, 2] saturated support 4 projected to span of active forces\nactive [0, 1] saturated support 6 projected to span of active forces\nactive [0] saturated support 2 projected to span of active forces\nindependent pairwise brackets\n",
  "stderr": ""
}
```

### 2026-12-25T09:19:20.742240+00:00 · Import redacted Codex command export for this research task

```text
[
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-1380\nnote(1380,\\\"Measure the exact rank of the lifted commutators for projected densities through five sites.\\\")\ntest(1380,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom collections import defaultdict\\\\nfrom fractions import Fraction as F\\\\nfrom itertools import product\\\\nfrom functools import lru_cache\\\\n\\\\n# Letters 0,1,2,3 are |a><b| indexed by 2*a+b, -1 is identity.\\\\ndef guard(s,t):\\\\n    u={t+i:v for i,v in enumerate(s) if v\"'!=-1}'\"\\\\n    for i in list(u):\\\\n        for j in [i-1,i+1]:\\\\n            if j not in u:u[j]=0\\\\n    return u\\\\ndef mul(*args):\\\\n    z={}\\\\n    for a in args:\\\\n        for i,f in a.items():\\\\n            if i in z:\\\\n                if (z[i]&1)\"'!=f//2:return {}'\"\\\\n                z[i]=(z[i]&2)|(f&1)\\\\n            else:z[i]=f\\\\n    for i,x in z.items():\\\\n        if x&z.get(i+1,0):return {}\\\\n    zeros=[i for i,f in z.items() if f==0 and not z.get(i+1,0) and not z.get(i-1,0)]\\\\n    nz={i:f for i,f in z.items() if f}\\\\n    out={}\\\\n    for s in product([0,1],repeat=len(zeros)):\\\\n        e=nz.copy()\\\\n        for j,a in zip(zeros,s):\\\\n            if a:e[j]=3\\\\n        if any(i+1 in e and e[i+1]&a for i,a in e.items()):continue\\\\n        w=tuple(e.get(i,-1) for i in range(min(e),max(e)+1)) if e else ()\\\\n        out[w]=out.get(w,0)+(-1)**sum(s)\\\\n    return out\\\\ndef add(a,b,s=1):\\\\n    for i,j in b.items():\\\\n        v=a.get(i,0)+s*j\\\\n        if v:a[i]=v\\\\n        elif i in a:del a[i]\\\\ndef Hams():\\\\n    H={(1,):1,(2,):1}\\\\n    P={}\\\\n    for q in H:\\\\n        P[q]=2\\\\n        P[(3,-1)+q]=-2\\\\n        P[q+(-1,3)]=-2\\\\n    K={}\\\\n    for j in [-1,0,1,2]:\\\\n        s=1 if j%2 else -1\\\\n        for a,b,c in product(H,repeat=3):\\\\n            u,v,w=guard(a,j),guard(b,0),guard(c,1)\\\\n            add(K,mul(u,v,w),s)\\\\n            add(K,mul(u,w,v),-s)\\\\n            add(K,mul(v,w,u),-s)\\\\n            add(K,mul(w,v,u),s)\\\\n    return H,P,K\\\\ndef basis(r):\\\\n    return [x for l in range(1,r+1) for x in product([-1,1,2,3],repeat=l)\\\\n            if x[0]\"'!=-1 and x[-1]!=-1 and all(u<0 or v<0 or not (u&v) for u,v in zip(x,x[1:]))]'\"\\\\ndef comm(a,h):\\\\n    out={}\\\\n    x=guard(a,0)\\\\n    for b,v in h.items():\\\\n        for j in range(-len(b),len(a)+1):\\\\n            y=guard(b,j)\\\\n            add(out,mul(x,y),v)\\\\n            add(out,mul(y,x),-v)\\\\n    return out\\\\ndef matrix(B,H):\\\\n    rows=defaultdict(dict)\\\\n    for j,b in enumerate(B):\\\\n        for k,h in enumerate(H):\\\\n            for m,v in comm(b,h).items():rows[m][3*j+k]=v\\\\n    return list(rows.values())\\\\ndef pivots(rows):\\\\n    P={}\\\\n    for r in sorted(rows,key=len):\\\\n        r=r.copy()\\\\n        while r:\\\\n            i=max(r)\\\\n            if i not in P:\\\\n                P[i]={j:F(v,r[i]) for j,v in r.items()}\\\\n                break\\\\n            add(r,P[i],-r[i])\\\\n    return P\\\\ndef run(r):\\\\n    B=basis(r)\\\\n    H=Hams()\\\\n    print(H)\\\\n    rows=matrix(B,H)\\\\n    P=pivots(rows)\\\\n    print(r,len(B),len(rows),len(P),3*len(B)-len(P))\\\\n    print('free',[(B[i//3],i%3) for i in range(3*len(B)) if i not in P][:20])\\\\nrun(5)\\\")\nPY",
    "exitCode": 0,
    "durationMs": 431,
    "output": {
      "text": "1380 ({(1,): 1, (2,): 1}, {(1,): 2, (3, -1, 1): -2, (1, -1, 3): -2, (2,): 2, (3, -1, 2): -2, (2, -1, 3): -2}, {(1, 2, 1): -2, (2, 1, 2): -2, (1,): -2, (3, -1, 1): 1, (2,): -2, (3, -1, 2): 1, (1, -1, 3): 1, (2, -1, 3): 1})\n5 105 862 299 16\nfree [((1,), 0), ((1,), 1), ((1,), 2), ((2,), 0), ((3,), 0), ((3,), 1), ((3,), 2), ((1, 2), 0), ((1, 2), 1), ((1, 2), 2), ((2, 1), 0), ((2, 1), 1), ((1, -1, 1), 0), ((1, -1, 3), 0), ((1, -1, 3), 1), ((1, 2, 1), 0)]\n \n",
      "truncated": false
    }
  },
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-1380\nnote(1380,\\\"Use vanishing of any active component to eliminate all three components at that word until saturation.\\\")\ntest(1380,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom collections import defaultdict\\\\nfrom fractions import Fraction as F\\\\nfrom itertools import product\\\\nfrom functools import lru_cache\\\\n\\\\n# Letters 0,1,2,3 are |a><b| indexed by 2*a+b, -1 is identity.\\\\ndef guard(s,t):\\\\n    u={t+i:v for i,v in enumerate(s) if v\"'!=-1}'\"\\\\n    for i in list(u):\\\\n        for j in [i-1,i+1]:\\\\n            if j not in u:u[j]=0\\\\n    return u\\\\ndef mul(*args):\\\\n    z={}\\\\n    for a in args:\\\\n        for i,f in a.items():\\\\n            if i in z:\\\\n                if (z[i]&1)\"'!=f//2:return {}'\"\\\\n                z[i]=(z[i]&2)|(f&1)\\\\n            else:z[i]=f\\\\n    for i,x in z.items():\\\\n        if x&z.get(i+1,0):return {}\\\\n    zeros=[i for i,f in z.items() if f==0 and not z.get(i+1,0) and not z.get(i-1,0)]\\\\n    nz={i:f for i,f in z.items() if f}\\\\n    out={}\\\\n    for s in product([0,1],repeat=len(zeros)):\\\\n        e=nz.copy()\\\\n        for j,a in zip(zeros,s):\\\\n            if a:e[j]=3\\\\n        if any(i+1 in e and e[i+1]&a for i,a in e.items()):continue\\\\n        w=tuple(e.get(i,-1) for i in range(min(e),max(e)+1)) if e else ()\\\\n        out[w]=out.get(w,0)+(-1)**sum(s)\\\\n    return out\\\\ndef add(a,b,s=1):\\\\n    for i,j in b.items():\\\\n        v=a.get(i,0)+s*j\\\\n        if v:a[i]=v\\\\n        elif i in a:del a[i]\\\\ndef Hams():\\\\n    H={(1,):1,(2,):1}\\\\n    P={}\\\\n    for q in H:\\\\n        P[q]=2\\\\n        P[(3,-1)+q]=-2\\\\n        P[q+(-1,3)]=-2\\\\n    K={}\\\\n    for j in [-1,0,1,2]:\\\\n        s=1 if j%2 else -1\\\\n        for a,b,c in product(H,repeat=3):\\\\n            u,v,w=guard(a,j),guard(b,0),guard(c,1)\\\\n            add(K,mul(u,v,w),s)\\\\n            add(K,mul(u,w,v),-s)\\\\n            add(K,mul(v,w,u),-s)\\\\n            add(K,mul(w,v,u),s)\\\\n    return H,P,K\\\\ndef basis(r):\\\\n    return [x for l in range(1,r+1) for x in product([-1,1,2,3],repeat=l)\\\\n            if x[0]\"'!=-1 and x[-1]!=-1 and all(u<0 or v<0 or not (u&v) for u,v in zip(x,x[1:]))]'\"\\\\ndef comm(a,h):\\\\n    out={}\\\\n    x=guard(a,0)\\\\n    for b,v in h.items():\\\\n        for j in range(-len(b),len(a)+1):\\\\n            y=guard(b,j)\\\\n            add(out,mul(x,y),v)\\\\n            add(out,mul(y,x),-v)\\\\n    return out\\\\ndef matrix(B,H):\\\\n    rows=defaultdict(dict)\\\\n    for j,b in enumerate(B):\\\\n        for k,h in enumerate(H):\\\\n            for m,v in comm(b,h).items():rows[m][3*j+k]=v\\\\n    return list(rows.values())\\\\ndef pivots(rows):\\\\n    P={}\\\\n    for r in sorted(rows,key=len):\\\\n        r=r.copy()\\\\n        while r:\\\\n            i=max(r)\\\\n            if i not in P:\\\\n                P[i]={j:F(v,r[i]) for j,v in r.items()}\\\\n                break\\\\n            add(r,P[i],-r[i])\\\\n    return P\\\\ndef test_r(r):\\\\n    B=basis(r)\\\\n    H=Hams()\\\\n    rows=matrix(B,H)\\\\n    P=pivots(rows)\\\\n    supp=[]\\\\n    Y=[]\\\\n    for i in range(3*len(B)):\\\\n        if i not in P: Y.append({i:F(1)})\\\\n        else:\\\\n            y={}\\\\n            for j,v in P[i].items():\\\\n                if i\"'!=j:add(y,Y[j],-v)'\"\\\\n            Y.append(y)\\\\n    for k in range(3):\\\\n        supp.append(set(b for i,b in enumerate(B) if Y[3*i+k]))\\\\n    print('initial',r,len(B),len(rows),len(P),3*len(B)-len(P),list(map(len,supp)),[max(map(len,s)) for s in supp])\\\\n    for mask in ([0,1,2],[0,2],[0,1],[0]):\\\\n        subset=set.intersection(*(supp[k] for k in mask))\\\\n        while True:\\\\n            no=[Y[3*i+k] for i,b in enumerate(B) for k in range(3) if k not in mask or b not in subset]\\\\n            q=pivots(no)\\\\n            def red(v):\\\\n                v=v.copy()\\\\n                for k in sorted(q,reverse=True):\\\\n                    if k in v:add(v,q[k],-v[k])\\\\n                return v\\\\n            cut=set(b for i,b in enumerate(B) if all(red(Y[3*i+k]) for k in mask))\\\\n            if cut==subset:break\\\\n            subset=cut\\\\n        print(mask,len(cut),3*len(B)-len(P)-len(q),max(map(len,cut)),[''.join('.abn'[i%4] if i\"'!=-1 else '\"'_' for i in v) for v in sorted(cut)][:45])\\\\ntest_r(5)\\\\ntest_r(6)\\\")\nPY",
    "exitCode": 0,
    "durationMs": 2915,
    "output": {
      "text": "1380 initial 5 105 862 299 16 [53, 21, 23] [5, 4, 4]\n[0, 1, 2] 8 7 3 ['a', 'a_n', 'aba', 'b', 'b_n', 'bab', 'n_a', 'n_b']\n[0, 2] 8 4 3 ['a', 'a_n', 'aba', 'b', 'b_n', 'bab', 'n_a', 'n_b']\n[0, 1] 6 3 3 ['a', 'a_n', 'b', 'b_n', 'n_a', 'n_b']\n[0] 2 1 1 ['a', 'b']\ninitial 6 272 2244 793 23 [116, 43, 33] [6, 6, 5]\n[0, 1, 2] 8 7 3 ['a', 'a_n', 'aba', 'b', 'b_n', 'bab', 'n_a', 'n_b']\n[0, 2] 8 4 3 ['a', 'a_n', 'aba', 'b', 'b_n', 'bab', 'n_a', 'n_b']\n[0, 1] 6 3 3 ['a', 'a_n', 'b', 'b_n', 'n_a', 'n_b']\n[0] 2 1 1 ['a', 'b']\n \n",
      "truncated": false
    }
  },
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-1380\nnote(1380,\\\"Change to X, density-assisted flip, and triple-flip coordinates. Test the open chart with nonzero bare flip.\\\")\ntest(1380,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom collections import defaultdict\\\\nfrom fractions import Fraction as F\\\\nfrom itertools import product\\\\nfrom functools import lru_cache\\\\n\\\\n# Letters 0,1,2,3 are |a><b| indexed by 2*a+b, -1 is identity.\\\\ndef guard(s,t):\\\\n    u={t+i:v for i,v in enumerate(s) if v\"'!=-1}'\"\\\\n    for i in list(u):\\\\n        for j in [i-1,i+1]:\\\\n            if j not in u:u[j]=0\\\\n    return u\\\\ndef mul(*args):\\\\n    z={}\\\\n    for a in args:\\\\n        for i,f in a.items():\\\\n            if i in z:\\\\n                if (z[i]&1)\"'!=f//2:return {}'\"\\\\n                z[i]=(z[i]&2)|(f&1)\\\\n            else:z[i]=f\\\\n    for i,x in z.items():\\\\n        if x&z.get(i+1,0):return {}\\\\n    zeros=[i for i,f in z.items() if f==0 and not z.get(i+1,0) and not z.get(i-1,0)]\\\\n    nz={i:f for i,f in z.items() if f}\\\\n    out={}\\\\n    for s in product([0,1],repeat=len(zeros)):\\\\n        e=nz.copy()\\\\n        for j,a in zip(zeros,s):\\\\n            if a:e[j]=3\\\\n        if any(i+1 in e and e[i+1]&a for i,a in e.items()):continue\\\\n        w=tuple(e.get(i,-1) for i in range(min(e),max(e)+1)) if e else ()\\\\n        out[w]=out.get(w,0)+(-1)**sum(s)\\\\n    return out\\\\ndef add(a,b,s=1):\\\\n    for i,j in b.items():\\\\n        v=a.get(i,0)+s*j\\\\n        if v:a[i]=v\\\\n        elif i in a:del a[i]\\\\ndef Hams():\\\\n    H={(1,):1,(2,):1}\\\\n    P={}\\\\n    for q in H:\\\\n        P[q]=2\\\\n        P[(3,-1)+q]=-2\\\\n        P[q+(-1,3)]=-2\\\\n    K={}\\\\n    for j in [-1,0,1,2]:\\\\n        s=1 if j%2 else -1\\\\n        for a,b,c in product(H,repeat=3):\\\\n            u,v,w=guard(a,j),guard(b,0),guard(c,1)\\\\n            add(K,mul(u,v,w),s)\\\\n            add(K,mul(u,w,v),-s)\\\\n            add(K,mul(v,w,u),-s)\\\\n            add(K,mul(w,v,u),s)\\\\n    return H,{i:1 for i in P if len(i)>1},{(1,2,1):1,(2,1,2):1}\\\\ndef basis(r):\\\\n    return [x for l in range(1,r+1) for x in product([-1,1,2,3],repeat=l)\\\\n            if x[0]\"'!=-1 and x[-1]!=-1 and all(u<0 or v<0 or not (u&v) for u,v in zip(x,x[1:]))]'\"\\\\ndef comm(a,h):\\\\n    out={}\\\\n    x=guard(a,0)\\\\n    for b,v in h.items():\\\\n        for j in range(-len(b),len(a)+1):\\\\n            y=guard(b,j)\\\\n            add(out,mul(x,y),v)\\\\n            add(out,mul(y,x),-v)\\\\n    return out\\\\ndef matrix(B,H):\\\\n    rows=defaultdict(dict)\\\\n    for j,b in enumerate(B):\\\\n        for k,h in enumerate(H):\\\\n            for m,v in comm(b,h).items():rows[m][3*j+k]=v\\\\n    return list(rows.values())\\\\ndef pivots(rows):\\\\n    P={}\\\\n    for r in sorted(rows,key=len):\\\\n        r=r.copy()\\\\n        while r:\\\\n            i=max(r)\\\\n            if i not in P:\\\\n                P[i]={j:F(v,r[i]) for j,v in r.items()}\\\\n                break\\\\n            add(r,P[i],-r[i])\\\\n    return P\\\\ndef test_r(r):\\\\n    B=basis(r)\\\\n    H=Hams()\\\\n    rows=matrix(B,H)\\\\n    P=pivots(rows)\\\\n    supp=[]\\\\n    Y=[]\\\\n    for i in range(3*len(B)):\\\\n        if i not in P: Y.append({i:F(1)})\\\\n        else:\\\\n            y={}\\\\n            for j,v in P[i].items():\\\\n                if i\"'!=j:add(y,Y[j],-v)'\"\\\\n            Y.append(y)\\\\n    for k in range(3):\\\\n        supp.append(set(b for i,b in enumerate(B) if Y[3*i+k]))\\\\n    print('initial',r,len(B),len(rows),len(P),3*len(B)-len(P),list(map(len,supp)),[max(map(len,s)) for s in supp])\\\\n    for mask in ([0,1,2],[0,2],[0,1],[0]):\\\\n        subset=set.intersection(*(supp[k] for k in mask))\\\\n        while True:\\\\n            no=[Y[3*i+k] for i,b in enumerate(B) for k in range(3) if k not in mask or b not in subset]\\\\n            q=pivots(no)\\\\n            def red(v):\\\\n                v=v.copy()\\\\n                for k in sorted(q,reverse=True):\\\\n                    if k in v:add(v,q[k],-v[k])\\\\n                return v\\\\n            cut=set(b for i,b in enumerate(B) if all(red(Y[3*i+k]) for k in mask))\\\\n            if cut==subset:break\\\\n            subset=cut\\\\n        print(mask,len(cut),3*len(B)-len(P)-len(q),max(map(len,cut)),[''.join('.abn'[i%4] if i\"'!=-1 else '\"'_' for i in v) for v in sorted(cut)][:45])\\\\ntest_r(6)\\\")\nPY",
    "exitCode": 0,
    "durationMs": 1380,
    "output": {
      "text": "1380 initial 6 272 2244 793 23 [112, 43, 33] [6, 6, 5]\n[0, 1, 2] 8 7 3 ['a', 'a_n', 'aba', 'b', 'b_n', 'bab', 'n_a', 'n_b']\n[0, 2] 4 3 3 ['a', 'aba', 'b', 'bab']\n[0, 1] 6 3 3 ['a', 'a_n', 'b', 'b_n', 'n_a', 'n_b']\n[0] 2 1 1 ['a', 'b']\n \n",
      "truncated": false
    }
  },
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-1380\nnote(1380,\\\"Inspect the remaining one-dimensional quotient modulo the six symmetric tensors at range seven.\\\")\ntest(1380,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom collections import defaultdict\\\\nfrom fractions import Fraction as F\\\\nfrom itertools import product\\\\nfrom functools import lru_cache\\\\n\\\\n# Letters 0,1,2,3 are |a><b| indexed by 2*a+b, -1 is identity.\\\\ndef guard(s,t):\\\\n    u={t+i:v for i,v in enumerate(s) if v\"'!=-1}'\"\\\\n    for i in list(u):\\\\n        for j in [i-1,i+1]:\\\\n            if j not in u:u[j]=0\\\\n    return u\\\\ndef mul(*args):\\\\n    z={}\\\\n    for a in args:\\\\n        for i,f in a.items():\\\\n            if i in z:\\\\n                if (z[i]&1)\"'!=f//2:return {}'\"\\\\n                z[i]=(z[i]&2)|(f&1)\\\\n            else:z[i]=f\\\\n    for i,x in z.items():\\\\n        if x&z.get(i+1,0):return {}\\\\n    zeros=[i for i,f in z.items() if f==0 and not z.get(i+1,0) and not z.get(i-1,0)]\\\\n    nz={i:f for i,f in z.items() if f}\\\\n    out={}\\\\n    for s in product([0,1],repeat=len(zeros)):\\\\n        e=nz.copy()\\\\n        for j,a in zip(zeros,s):\\\\n            if a:e[j]=3\\\\n        if any(i+1 in e and e[i+1]&a for i,a in e.items()):continue\\\\n        w=tuple(e.get(i,-1) for i in range(min(e),max(e)+1)) if e else ()\\\\n        out[w]=out.get(w,0)+(-1)**sum(s)\\\\n    return out\\\\ndef add(a,b,s=1):\\\\n    for i,j in b.items():\\\\n        v=a.get(i,0)+s*j\\\\n        if v:a[i]=v\\\\n        elif i in a:del a[i]\\\\ndef Hams():\\\\n    H={(1,):1,(2,):1}\\\\n    P={}\\\\n    for q in H:\\\\n        P[q]=2\\\\n        P[(3,-1)+q]=-2\\\\n        P[q+(-1,3)]=-2\\\\n    K={}\\\\n    for j in [-1,0,1,2]:\\\\n        s=1 if j%2 else -1\\\\n        for a,b,c in product(H,repeat=3):\\\\n            u,v,w=guard(a,j),guard(b,0),guard(c,1)\\\\n            add(K,mul(u,v,w),s)\\\\n            add(K,mul(u,w,v),-s)\\\\n            add(K,mul(v,w,u),-s)\\\\n            add(K,mul(w,v,u),s)\\\\n    return H,{i:1 for i in P if len(i)>1},{(1,2,1):1,(2,1,2):1}\\\\ndef basis(r):\\\\n    return [x for l in range(1,r+1) for x in product([-1,1,2,3],repeat=l)\\\\n            if x[0]\"'!=-1 and x[-1]!=-1 and all(u<0 or v<0 or not (u&v) for u,v in zip(x,x[1:]))]'\"\\\\ndef comm(a,h):\\\\n    out={}\\\\n    x=guard(a,0)\\\\n    for b,v in h.items():\\\\n        for j in range(-len(b),len(a)+1):\\\\n            y=guard(b,j)\\\\n            add(out,mul(x,y),v)\\\\n            add(out,mul(y,x),-v)\\\\n    return out\\\\ndef matrix(B,H):\\\\n    rows=defaultdict(dict)\\\\n    for j,b in enumerate(B):\\\\n        for k,h in enumerate(H):\\\\n            for m,v in comm(b,h).items():rows[m][3*j+k]=v\\\\n    return list(rows.values())\\\\ndef pivots(rows):\\\\n    P={}\\\\n    for r in sorted(rows,key=len):\\\\n        r=r.copy()\\\\n        while r:\\\\n            i=max(r)\\\\n            if i not in P:\\\\n                P[i]={j:F(v,r[i]) for j,v in r.items()}\\\\n                break\\\\n            add(r,P[i],-r[i])\\\\n    return P\\\\ndef test_r(r):\\\\n    B=basis(r)\\\\n    H=Hams()\\\\n    rows=matrix(B,H)\\\\n    P=pivots(rows)\\\\n    supp=[]\\\\n    Y=[]\\\\n    for i in range(3*len(B)):\\\\n        if i not in P: Y.append({i:F(1)})\\\\n        else:\\\\n            y={}\\\\n            for j,v in P[i].items():\\\\n                if i\"'!=j:add(y,Y[j],-v)'\"\\\\n            Y.append(y)\\\\n    for k in range(3):\\\\n        supp.append(set(b for i,b in enumerate(B) if Y[3*i+k]))\\\\n    print('initial',r,len(B),len(rows),len(P),3*len(B)-len(P),list(map(len,supp)),[max(map(len,s)) for s in supp])\\\\n    for mask in ([0,1,2],[0,2],[0,1],[0]):\\\\n        subset=set.intersection(*(supp[k] for k in mask))\\\\n        while True:\\\\n            no=[Y[3*i+k] for i,b in enumerate(B) for k in range(3) if k not in mask or b not in subset]\\\\n            q=pivots(no)\\\\n            def red(v):\\\\n                v=v.copy()\\\\n                for k in sorted(q,reverse=True):\\\\n                    if k in v:add(v,q[k],-v[k])\\\\n                return v\\\\n            cut=set(b for i,b in enumerate(B) if all(red(Y[3*i+k]) for k in mask))\\\\n            if cut==subset:break\\\\n            subset=cut\\\\n        print(mask,len(cut),3*len(B)-len(P)-len(q),max(map(len,cut)),[''.join('.abn'[i%4] if i\"'!=-1 else '\"'_' for i in v) for v in sorted(cut)][:45])\\\\n        if len(mask)==3:\\\\n            for i,b in enumerate(B):\\\\n                if b in cut:print(b,[{j:str(v) for j,v in red(Y[3*i+k]).items()} for k in mask])\\\\ntest_r(7)\\\")\nPY",
    "exitCode": 0,
    "durationMs": 8215,
    "output": {
      "text": "1380 initial 7 715 5895 2118 27 [240, 75, 77] [7, 6, 6]\n[0, 1, 2] 8 7 3 ['a', 'a_n', 'aba', 'b', 'b_n', 'bab', 'n_a', 'n_b']\n(1,) [{0: '1'}, {1: '1'}, {2: '1'}]\n(2,) [{0: '1'}, {4: '1'}, {4: '-2', 1: '2', 2: '1'}]\n(1, -1, 3) [{4: '1'}, {22: '1'}, {23: '1'}]\n(1, 2, 1) [{1: '2', 2: '1', 4: '-2'}, {23: '1'}, {26: '1'}]\n(2, -1, 3) [{1: '1'}, {22: '1'}, {23: '1'}]\n(2, 1, 2) [{2: '1'}, {23: '1'}, {26: '1'}]\n(3, -1, 1) [{4: '1'}, {22: '1'}, {23: '1'}]\n(3, -1, 2) [{1: '1'}, {22: '1'}, {23: '1'}]\n[0, 2] 4 3 3 ['a', 'aba', 'b', 'bab']\n[0, 1] 6 3 3 ['a', 'a_n', 'b', 'b_n', 'n_a', 'n_b']\n[0] 2 1 1 ['a', 'b']\n \n",
      "truncated": false
    }
  },
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-1380\nnote(1380,\\\"After saturation, check equality of coefficients in the first copy and independence of the three exterior brackets directly by rational elimination.\\\")\ntest(1380,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom collections import defaultdict\\\\nfrom fractions import Fraction as F\\\\nfrom itertools import product\\\\n\\\\n# Letters 0,1,2,3 are |a><b| indexed by 2*a+b, -1 is identity.\\\\ndef guard(s,t):\\\\n    u={t+i:v for i,v in enumerate(s) if v\"'!=-1}'\"\\\\n    for i in list(u):\\\\n        for j in [i-1,i+1]:\\\\n            if j not in u:u[j]=0\\\\n    return u\\\\ndef mul(*args):\\\\n    z={}\\\\n    for a in args:\\\\n        for i,f in a.items():\\\\n            if i in z:\\\\n                if (z[i]&1)\"'!=f//2:return {}'\"\\\\n                z[i]=(z[i]&2)|(f&1)\\\\n            else:z[i]=f\\\\n    for i,x in z.items():\\\\n        if x&z.get(i+1,0):return {}\\\\n    zeros=[i for i,f in z.items() if f==0 and not z.get(i+1,0) and not z.get(i-1,0)]\\\\n    nz={i:f for i,f in z.items() if f}\\\\n    out={}\\\\n    for s in product([0,1],repeat=len(zeros)):\\\\n        e=nz.copy()\\\\n        for j,a in zip(zeros,s):\\\\n            if a:e[j]=3\\\\n        if any(i+1 in e and e[i+1]&a for i,a in e.items()):continue\\\\n        w=tuple(e.get(i,-1) for i in range(min(e),max(e)+1)) if e else ()\\\\n        out[w]=out.get(w,0)+(-1)**sum(s)\\\\n    return out\\\\ndef add(a,b,s=1):\\\\n    for i,j in b.items():\\\\n        v=a.get(i,0)+s*j\\\\n        if v:a[i]=v\\\\n        elif i in a:del a[i]\\\\ndef Hams():\\\\n    H={(1,):1,(2,):1}\\\\n    P={}\\\\n    for q in H:\\\\n        P[q]=2\\\\n        P[(3,-1)+q]=-2\\\\n        P[q+(-1,3)]=-2\\\\n    K={}\\\\n    for j in [-1,0,1,2]:\\\\n        s=1 if j%2 else -1\\\\n        for a,b,c in product(H,repeat=3):\\\\n            u,v,w=guard(a,j),guard(b,0),guard(c,1)\\\\n            add(K,mul(u,v,w),s)\\\\n            add(K,mul(u,w,v),-s)\\\\n            add(K,mul(v,w,u),-s)\\\\n            add(K,mul(w,v,u),s)\\\\n    return H,P,K\\\\ndef basis(r):\\\\n    return [x for l in range(1,r+1) for x in product([-1,1,2,3],repeat=l)\\\\n            if x[0]\"'!=-1 and x[-1]!=-1 and all(u<0 or v<0 or not (u&v) for u,v in zip(x,x[1:]))]'\"\\\\ndef comm(a,h):\\\\n    out={}\\\\n    x=guard(a,0)\\\\n    for b,v in h.items():\\\\n        for j in range(-len(b),len(a)+1):\\\\n            y=guard(b,j)\\\\n            add(out,mul(x,y),v)\\\\n            add(out,mul(y,x),-v)\\\\n    return out\\\\ndef matrix(B,H):\\\\n    rows=defaultdict(dict)\\\\n    for j,b in enumerate(B):\\\\n        for k,h in enumerate(H):\\\\n            for m,v in comm(b,h).items():rows[m][3*j+k]=v\\\\n    return list(rows.values())\\\\ndef pivots(rows):\\\\n    P={}\\\\n    for r in sorted(rows,key=len):\\\\n        r=r.copy()\\\\n        while r:\\\\n            i=max(r)\\\\n            if i not in P:\\\\n                P[i]={j:F(v,r[i]) for j,v in r.items()}\\\\n                break\\\\n            add(r,P[i],-r[i])\\\\n    return P\\\\ndef test_r(r):\\\\n    B=basis(r)\\\\n    orig,P,K=Hams()\\\\n    H=[orig,{i:1 for i in P if len(i)>1},{(1,2,1):1,(2,1,2):1}]\\\\n    a={}; add(a,H[0],2);add(a,H[1],-2);check(a==P)\\\\n    a={};add(a,H[0],-2);add(a,H[1]);add(a,H[2],-2);check(a==K)\\\\n    rows=matrix(B,H)\\\\n    P=pivots(rows)\\\\n    supp=[]\\\\n    Y=[]\\\\n    for i in range(3*len(B)):\\\\n        if i not in P: Y.append({i:F(1)})\\\\n        else:\\\\n            y={}\\\\n            for j,v in P[i].items():\\\\n                if i\"'!=j:add(y,Y[j],-v)'\"\\\\n            Y.append(y)\\\\n    for k in range(3):\\\\n        supp.append(set(b for i,b in enumerate(B) if Y[3*i+k]))\\\\n    print('r, words, equations, rank, kernel',r,len(B),len(rows),len(P),3*len(B)-len(P))\\\\n    check(len(B)==715 and len(rows)==5895 and len(P)==2118)\\\\n    for mask in ([0,1,2],[0,2],[0,1],[0]):\\\\n        subset=set.intersection(*(supp[k] for k in mask))\\\\n        while True:\\\\n            no=[Y[3*i+k] for i,b in enumerate(B) for k in range(3) if k not in mask or b not in subset]\\\\n            q=pivots(no)\\\\n            def red(v):\\\\n                v=v.copy()\\\\n                for k in sorted(q,reverse=True):\\\\n                    if k in v:add(v,q[k],-v[k])\\\\n                return v\\\\n            cut=set(b for i,b in enumerate(B) if all(red(Y[3*i+k]) for k in mask))\\\\n            if cut==subset:break\\\\n            subset=cut\\\\n        # All first-copy words agree within each active Hamiltonian group.\\\\n        check(cut==set().union(*(set(H[k]) for k in mask)))\\\\n        first=[red(y) for y in Y[::3]]\\\\n        for k in mask:\\\\n            check(all(first[B.index(t)]==first[B.index(next(iter(H[k])))] for t in H[k]))\\\\n        print('active',mask,'saturated support',len(cut),'projected to span of active forces')\\\\n    # Ordinary exterior square has zero kernel.\\\\n    check(len(pivots([bracket(H[i],H[j]) for i,j in [(0,1),(0,2),(1,2)]]))==3)\\\\n    print('independent pairwise brackets')\\\\ndef bracket(a,b):\\\\n    z={}\\\\n    for t,v in a.items():add(z,comm(t,b),v)\\\\n    return z\\\\ntest_r(7)\\\")\nPY",
    "exitCode": 0,
    "durationMs": 4706,
    "output": {
      "text": "1380 r, words, equations, rank, kernel 7 715 5895 2118 27\n Traceback (most recent call last):\n  File \"<string>\", line 133, in <module>\n  File \"<string>\", line 124, in test_r\n  File \"<string>\", line 2, in check\nArithmeticError: test failed\n\n",
      "truncated": false
    }
  },
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-1380\nnote(1380,\\\"The unspecialized seven-dimensional lift can distinguish the two assisted-flip orientations. Transfer one equality on bare flips to all copies before testing membership in the Hamiltonian span.\\\")\ntest(1380,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom collections import defaultdict\\\\nfrom fractions import Fraction as F\\\\nfrom itertools import product\\\\n\\\\n# Letters 0,1,2,3 are |a><b| indexed by 2*a+b, -1 is identity.\\\\ndef guard(s,t):\\\\n    u={t+i:v for i,v in enumerate(s) if v\"'!=-1}'\"\\\\n    for i in list(u):\\\\n        for j in [i-1,i+1]:\\\\n            if j not in u:u[j]=0\\\\n    return u\\\\ndef mul(*args):\\\\n    z={}\\\\n    for a in args:\\\\n        for i,f in a.items():\\\\n            if i in z:\\\\n                if (z[i]&1)\"'!=f//2:return {}'\"\\\\n                z[i]=(z[i]&2)|(f&1)\\\\n            else:z[i]=f\\\\n    for i,x in z.items():\\\\n        if x&z.get(i+1,0):return {}\\\\n    zeros=[i for i,f in z.items() if f==0 and not z.get(i+1,0) and not z.get(i-1,0)]\\\\n    nz={i:f for i,f in z.items() if f}\\\\n    out={}\\\\n    for s in product([0,1],repeat=len(zeros)):\\\\n        e=nz.copy()\\\\n        for j,a in zip(zeros,s):\\\\n            if a:e[j]=3\\\\n        if any(i+1 in e and e[i+1]&a for i,a in e.items()):continue\\\\n        w=tuple(e.get(i,-1) for i in range(min(e),max(e)+1)) if e else ()\\\\n        out[w]=out.get(w,0)+(-1)**sum(s)\\\\n    return out\\\\ndef add(a,b,s=1):\\\\n    for i,j in b.items():\\\\n        v=a.get(i,0)+s*j\\\\n        if v:a[i]=v\\\\n        elif i in a:del a[i]\\\\ndef Hams():\\\\n    H={(1,):1,(2,):1}\\\\n    P={}\\\\n    for q in H:\\\\n        P[q]=2\\\\n        P[(3,-1)+q]=-2\\\\n        P[q+(-1,3)]=-2\\\\n    K={}\\\\n    for j in [-1,0,1,2]:\\\\n        s=1 if j%2 else -1\\\\n        for a,b,c in product(H,repeat=3):\\\\n            u,v,w=guard(a,j),guard(b,0),guard(c,1)\\\\n            add(K,mul(u,v,w),s)\\\\n            add(K,mul(u,w,v),-s)\\\\n            add(K,mul(v,w,u),-s)\\\\n            add(K,mul(w,v,u),s)\\\\n    return H,P,K\\\\ndef basis(r):\\\\n    return [x for l in range(1,r+1) for x in product([-1,1,2,3],repeat=l)\\\\n            if x[0]\"'!=-1 and x[-1]!=-1 and all(u<0 or v<0 or not (u&v) for u,v in zip(x,x[1:]))]'\"\\\\ndef comm(a,h):\\\\n    out={}\\\\n    x=guard(a,0)\\\\n    for b,v in h.items():\\\\n        for j in range(-len(b),len(a)+1):\\\\n            y=guard(b,j)\\\\n            add(out,mul(x,y),v)\\\\n            add(out,mul(y,x),-v)\\\\n    return out\\\\ndef matrix(B,H):\\\\n    rows=defaultdict(dict)\\\\n    for j,b in enumerate(B):\\\\n        for k,h in enumerate(H):\\\\n            for m,v in comm(b,h).items():rows[m][3*j+k]=v\\\\n    return list(rows.values())\\\\ndef pivots(rows):\\\\n    P={}\\\\n    for r in sorted(rows,key=len):\\\\n        r=r.copy()\\\\n        while r:\\\\n            i=max(r)\\\\n            if i not in P:\\\\n                P[i]={j:F(v,r[i]) for j,v in r.items()}\\\\n                break\\\\n            add(r,P[i],-r[i])\\\\n    return P\\\\ndef test_r(r):\\\\n    B=basis(r)\\\\n    orig,P,K=Hams()\\\\n    H=[orig,{i:1 for i in P if len(i)>1},{(1,2,1):1,(2,1,2):1}]\\\\n    a={}; add(a,H[0],2);add(a,H[1],-2);check(a==P)\\\\n    a={};add(a,H[0],-2);add(a,H[1]);add(a,H[2],-2);check(a==K)\\\\n    rows=matrix(B,H)\\\\n    P=pivots(rows)\\\\n    supp=[]\\\\n    Y=[]\\\\n    for i in range(3*len(B)):\\\\n        if i not in P: Y.append({i:F(1)})\\\\n        else:\\\\n            y={}\\\\n            for j,v in P[i].items():\\\\n                if i\"'!=j:add(y,Y[j],-v)'\"\\\\n            Y.append(y)\\\\n    for k in range(3):\\\\n        supp.append(set(b for i,b in enumerate(B) if Y[3*i+k]))\\\\n    print('r, words, equations, rank, kernel',r,len(B),len(rows),len(P),3*len(B)-len(P))\\\\n    check(len(B)==715 and len(rows)==5895 and len(P)==2118)\\\\n    for mask in ([0,1,2],[0,2],[0,1],[0]):\\\\n        subset=set.intersection(*(supp[k] for k in mask))\\\\n        while True:\\\\n            no=[Y[3*i+k] for i,b in enumerate(B) for k in range(3) if k not in mask or b not in subset]\\\\n            q=pivots(no)\\\\n            def red(v):\\\\n                v=v.copy()\\\\n                for k in sorted(q,reverse=True):\\\\n                    if k in v:add(v,q[k],-v[k])\\\\n                return v\\\\n            cut=set(b for i,b in enumerate(B) if all(red(Y[3*i+k]) for k in mask))\\\\n            if cut==subset:break\\\\n            subset=cut\\\\n        # All first-copy words agree within each active Hamiltonian group.\\\\n        check(cut==set().union(*(set(H[k]) for k in mask)))\\\\n        # Bare raising and lowering agree in the first copy.\\\\n        u,v=B.index((1,)),B.index((2,))\\\\n        check(red(Y[3*u])==red(Y[3*v]))\\\\n        # Therefore they agree in every copy since the bare coefficient is nonzero.\\\\n        for k in range(3):\\\\n            a=Y[3*u+k].copy()\\\\n            add(a,Y[3*v+k],-1)\\\\n            no.append(a)\\\\n        q=pivots(no)\\\\n        first=[red(y) for y in Y[::3]]\\\\n        for k in mask:\\\\n            check(all(first[B.index(t)]==first[B.index(next(iter(H[k])))] for t in H[k]))\\\\n        print('active',mask,'saturated support',len(cut),'projected to span of active forces')\\\\n    # Ordinary exterior square has zero kernel.\\\\n    check(len(pivots([bracket(H[i],H[j]) for i,j in [(0,1),(0,2),(1,2)]]))==3)\\\\n    print('independent pairwise brackets')\\\\ndef bracket(a,b):\\\\n    z={}\\\\n    for t,v in a.items():add(z,comm(t,b),v)\\\\n    return z\\\\ntest_r(7)\\\")\nPY",
    "exitCode": 0,
    "durationMs": 4407,
    "output": {
      "text": "1380 r, words, equations, rank, kernel 7 715 5895 2118 27\nactive [0, 1, 2] saturated support 8 projected to span of active forces\nactive [0, 2] saturated support 4 projected to span of active forces\nactive [0, 1] saturated support 6 projected to span of active forces\nactive [0] saturated support 2 projected to span of active forces\nindependent pairwise brackets\n \n",
      "truncated": false
    }
  },
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-1380\nnote(1380,\\\"Independently compare K on all allowed 12-site configurations and short commutators on a fixed subsample using direct projected matrix units.\\\")\ntest(1380,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom collections import defaultdict\\\\nfrom fractions import Fraction as F\\\\nfrom itertools import product\\\\n\\\\n# Letters 0,1,2,3 are |a><b| indexed by 2*a+b, -1 is identity.\\\\ndef guard(s,t):\\\\n    u={t+i:v for i,v in enumerate(s) if v\"'!=-1}'\"\\\\n    for i in list(u):\\\\n        for j in [i-1,i+1]:\\\\n            if j not in u:u[j]=0\\\\n    return u\\\\ndef mul(*args):\\\\n    z={}\\\\n    for a in args:\\\\n        for i,f in a.items():\\\\n            if i in z:\\\\n                if (z[i]&1)\"'!=f//2:return {}'\"\\\\n                z[i]=(z[i]&2)|(f&1)\\\\n            else:z[i]=f\\\\n    for i,x in z.items():\\\\n        if x&z.get(i+1,0):return {}\\\\n    zeros=[i for i,f in z.items() if f==0 and not z.get(i+1,0) and not z.get(i-1,0)]\\\\n    nz={i:f for i,f in z.items() if f}\\\\n    out={}\\\\n    for s in product([0,1],repeat=len(zeros)):\\\\n        e=nz.copy()\\\\n        for j,a in zip(zeros,s):\\\\n            if a:e[j]=3\\\\n        if any(i+1 in e and e[i+1]&a for i,a in e.items()):continue\\\\n        w=tuple(e.get(i,-1) for i in range(min(e),max(e)+1)) if e else ()\\\\n        out[w]=out.get(w,0)+(-1)**sum(s)\\\\n    return out\\\\ndef add(a,b,s=1):\\\\n    for i,j in b.items():\\\\n        v=a.get(i,0)+s*j\\\\n        if v:a[i]=v\\\\n        elif i in a:del a[i]\\\\ndef Hams():\\\\n    H={(1,):1,(2,):1}\\\\n    P={}\\\\n    for q in H:\\\\n        P[q]=2\\\\n        P[(3,-1)+q]=-2\\\\n        P[q+(-1,3)]=-2\\\\n    K={}\\\\n    for j in [-1,0,1,2]:\\\\n        s=1 if j%2 else -1\\\\n        for a,b,c in product(H,repeat=3):\\\\n            u,v,w=guard(a,j),guard(b,0),guard(c,1)\\\\n            add(K,mul(u,v,w),s)\\\\n            add(K,mul(u,w,v),-s)\\\\n            add(K,mul(v,w,u),-s)\\\\n            add(K,mul(w,v,u),s)\\\\n    return H,P,K\\\\ndef basis(r):\\\\n    return [x for l in range(1,r+1) for x in product([-1,1,2,3],repeat=l)\\\\n            if x[0]\"'!=-1 and x[-1]!=-1 and all(u<0 or v<0 or not (u&v) for u,v in zip(x,x[1:]))]'\"\\\\ndef comm(a,h):\\\\n    out={}\\\\n    x=guard(a,0)\\\\n    for b,v in h.items():\\\\n        for j in range(-len(b),len(a)+1):\\\\n            y=guard(b,j)\\\\n            add(out,mul(x,y),v)\\\\n            add(out,mul(y,x),-v)\\\\n    return out\\\\ndef matrix(B,H):\\\\n    rows=defaultdict(dict)\\\\n    for j,b in enumerate(B):\\\\n        for k,h in enumerate(H):\\\\n            for m,v in comm(b,h).items():rows[m][3*j+k]=v\\\\n    return list(rows.values())\\\\ndef pivots(rows):\\\\n    P={}\\\\n    for r in sorted(rows,key=len):\\\\n        r=r.copy()\\\\n        while r:\\\\n            i=max(r)\\\\n            if i not in P:\\\\n                P[i]={j:F(v,r[i]) for j,v in r.items()}\\\\n                break\\\\n            add(r,P[i],-r[i])\\\\n    return P\\\\ndef test_r(r):\\\\n    B=basis(r)\\\\n    orig,P,K=Hams()\\\\n    H=[orig,{i:1 for i in P if len(i)>1},{(1,2,1):1,(2,1,2):1}]\\\\n    a={}; add(a,H[0],2);add(a,H[1],-2);check(a==P)\\\\n    a={};add(a,H[0],-2);add(a,H[1]);add(a,H[2],-2);check(a==K)\\\\n    rows=matrix(B,H)\\\\n    P=pivots(rows)\\\\n    supp=[]\\\\n    Y=[]\\\\n    for i in range(3*len(B)):\\\\n        if i not in P: Y.append({i:F(1)})\\\\n        else:\\\\n            y={}\\\\n            for j,v in P[i].items():\\\\n                if i\"'!=j:add(y,Y[j],-v)'\"\\\\n            Y.append(y)\\\\n    for k in range(3):\\\\n        supp.append(set(b for i,b in enumerate(B) if Y[3*i+k]))\\\\n    print('r, words, equations, rank, kernel',r,len(B),len(rows),len(P),3*len(B)-len(P))\\\\n    check(len(B)==715 and len(rows)==5895 and len(P)==2118)\\\\n    for mask in ([0,1,2],[0,2],[0,1],[0]):\\\\n        subset=set.intersection(*(supp[k] for k in mask))\\\\n        while True:\\\\n            no=[Y[3*i+k] for i,b in enumerate(B) for k in range(3) if k not in mask or b not in subset]\\\\n            q=pivots(no)\\\\n            def red(v):\\\\n                v=v.copy()\\\\n                for k in sorted(q,reverse=True):\\\\n                    if k in v:add(v,q[k],-v[k])\\\\n                return v\\\\n            cut=set(b for i,b in enumerate(B) if all(red(Y[3*i+k]) for k in mask))\\\\n            if cut==subset:break\\\\n            subset=cut\\\\n        # All first-copy words agree within each active Hamiltonian group.\\\\n        check(cut==set().union(*(set(H[k]) for k in mask)))\\\\n        # Bare raising and lowering agree in the first copy.\\\\n        u,v=B.index((1,)),B.index((2,))\\\\n        check(red(Y[3*u])==red(Y[3*v]))\\\\n        # Therefore they agree in every copy since the bare coefficient is nonzero.\\\\n        for k in range(3):\\\\n            a=Y[3*u+k].copy()\\\\n            add(a,Y[3*v+k],-1)\\\\n            no.append(a)\\\\n        q=pivots(no)\\\\n        first=[red(y) for y in Y[::3]]\\\\n        for k in mask:\\\\n            check(all(first[B.index(t)]==first[B.index(next(iter(H[k])))] for t in H[k]))\\\\n        print('active',mask,'saturated support',len(cut),'projected to span of active forces')\\\\n    # Ordinary exterior square has zero kernel.\\\\n    check(len(pivots([bracket(H[i],H[j]) for i,j in [(0,1),(0,2),(1,2)]]))==3)\\\\n    print('independent pairwise brackets')\\\\ndef bracket(a,b):\\\\n    z={}\\\\n    for t,v in a.items():add(z,comm(t,b),v)\\\\n    return z\\\\n\\\\n# Independent direct projected actions on a small ring.\\\\ndef direct(n):\\\\n    S={i for i in range(1<<n) if not i&(2*i | (i>>(n-1)))}\\\\n    H,P,K=Hams()\\\\n    def act(z,x):\\\\n        r={}\\\\n        for w,a in z.items():\\\\n            for t in range(n):\\\\n                y=x\\\\n                for j,k in enumerate(w):\\\\n                    site=(j+t)%n\\\\n                    if k\"'!=-1:'\"\\\\n                        if x>>site&1\"'!=k%2:break'\"\\\\n                        if k\"'!=3:y''^=1<<site'\"\\\\n                else:\\\\n                    if y in S:add(r,{y:a})\\\\n        return r\\\\n    def half(x,b):\\\\n        return {x\"'^(1<<j):1 for j in range(b,n,2) if x''^(1<<j) in S}'\"\\\\n    def after(op,z):\\\\n        w={}\\\\n        for y,a in z.items():add(w,op(y),a)\\\\n        return w\\\\n    def dif(x,y):\\\\n        add(x,y,-1)\\\\n        return x\\\\n    def bracket0(f,g):\\\\n        return lambda x:dif(after(f,g(x)),after(g,f(x)))\\\\n    even,odd=lambda x:half(x,0),lambda x:half(x,1)\\\\n    kk=bracket0(lambda x:dif(odd(x),even(x)),bracket0(even,odd))\\\\n    for x in sorted(S):check(act(K,x)==kk(x))\\\\n    for w in basis(4):\\\\n        f=lambda x:act({w:1},x)\\\\n        z=comm(w,K)\\\\n        for x in sorted(S)[::23]:\\\\n            check(bracket0(f,kk)(x)==act(z,x))\\\\n    print('direct ring check',n,len(S))\\\\ndirect(12)\\\\ntest_r(7)\\\")\nPY",
    "exitCode": 0,
    "durationMs": 5418,
    "output": {
      "text": "1380 direct ring check 12 322\nr, words, equations, rank, kernel 7 715 5895 2118 27\nactive [0, 1, 2] saturated support 8 projected to span of active forces\nactive [0, 2] saturated support 4 projected to span of active forces\nactive [0, 1] saturated support 6 projected to span of active forces\nactive [0] saturated support 2 projected to span of active forces\nindependent pairwise brackets\n \n",
      "truncated": false
    }
  }
]
```

### 2026-12-25T09:19:20.742888+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T09:19:27.198785+00:00 · python3 -IB check.py

```text
direct ring check 12 322
r, words, equations, rank, kernel 7 715 5895 2118 27
active [0, 1, 2] saturated support 8 projected to span of active forces
active [0, 2] saturated support 4 projected to span of active forces
active [0, 1] saturated support 6 projected to span of active forces
active [0] saturated support 2 projected to span of active forces
independent pairwise brackets

```

### 2026-12-25T09:19:32.245989+00:00 · python3 -IOB check.py

```text
direct ring check 12 322
r, words, equations, rank, kernel 7 715 5895 2118 27
active [0, 1, 2] saturated support 8 projected to span of active forces
active [0, 2] saturated support 4 projected to span of active forces
active [0, 1] saturated support 6 projected to span of active forces
active [0] saturated support 2 projected to span of active forces
independent pairwise brackets

```
