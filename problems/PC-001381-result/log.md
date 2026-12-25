# PC-1381 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T09:00:17.232174+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Origin of the approximate period halving of period-three PXP revivals",
  "number": 1381,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-1381",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T09:00:17.232244+00:00 · Write exploratory program

```text
for s in ['001001','010101']:
 for i in range(5):
    print(i,s)
    for j in [1,0]:
        s=''.join(str(1-int(c))if k%2==j and s[k-1]==s[(k+1)%6]=='0' else c for k,c in enumerate(s))
        print('  ',s)
```

### 2026-12-25T09:00:17.288628+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "0 001001\n   001000\n   100010\n1 100010\n   100010\n   001000\n2 001000\n   001001\n   000001\n3 000001\n   010100\n   010100\n4 010100\n   000001\n   001001\n0 010101\n   000000\n   101010\n1 101010\n   101010\n   000000\n2 000000\n   010101\n   010101\n3 010101\n   000000\n   101010\n4 101010\n   101010\n   000000\n",
  "stderr": ""
}
```

### 2026-12-25T09:00:36.481653+00:00 · Research note

The two sublayer involutions form a path on the five classical strings. Translation by three reflects that path, and interchanges the two updates. Folding is legitimate for continuous time where their sum commutes with the translation. The central vertex is the initial state. Distances from the center in the Hamming graph give a translation-invariant collective coordinate, with available fan-out on removing a minority excitation.

### 2026-12-25T09:01:31.392492+00:00 · Research note

Use the finer clock G = translation by 3 followed or preceded by one sublattice update. On period-six sectors G squared is U. Translation by three fixes Z3 but exchanges the Z2 pair. The first Z3 return occurs after five half-steps, while the first physical Z2 return takes six. The lifted clock winds twice when squared. Check a sequence of return maxima with odd and even numbers of pulses, rather than labelling individual levels at dense crossings.

### 2026-12-25T09:02:07.297458+00:00 · Research note

Resolve half-step counts between the exact orbit and the continuous limit. The basis-phase transform makes the sublattice rotations real.

### 2026-12-25T09:02:07.297786+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from math import sin,cos,pi
def chain(n):
    states=[0]
    for j in range(n):
        states += [x+(1<<j) for x in states if not ((x<<1)&(1<<j)) and (j!=n-1 or not x&1)]
    ids={v:i for i,v in enumerate(states)}
    moves=[[(i,ids[x|1<<j])for i,x in enumerate(states) if not x>>j&1 and x|1<<j in ids] for j in range(n)]
    at=ids[sum(1<<j for j in range(2,n,3))]
    def F(t,m):
        c,s=cos(2*t/m),sin(2*t/m)
        a=[0.]*len(ids)
        a[at]=1.
        for u in range(m):
            for j in range(1-u%2,n,2):
                for x,y in moves[j]:
                    a[x],a[y]=c*a[x]-s*a[y],s*a[x]+c*a[y]
        return a[at]**2
    return F
for n in (12,18):
    F=chain(n)
    for m in (5,6,7,8,9,11,14,19,31,48):
        ts=[3.20+i*.04 for i in range(21) if 3.2+i*.04<=m*pi/4]
        v,t=max((F(t,m),t) for t in ts)
        print(n,m,round(t,3),round(v,6))
```

### 2026-12-25T09:02:22.957184+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "12 5 3.92 0.999843\n12 6 3.6 0.071666\n12 7 3.68 0.686814\n12 8 3.6 0.267467\n12 9 3.6 0.629673\n12 11 3.6 0.614972\n12 14 3.56 0.475831\n12 19 3.56 0.604845\n12 31 3.56 0.603783\n12 48 3.56 0.592022\n18 5 3.92 0.999765\n18 6 3.6 0.018763\n18 7 3.68 0.568082\n18 8 3.6 0.136414\n18 9 3.6 0.497226\n18 11 3.6 0.478891\n18 14 3.56 0.324247\n18 19 3.56 0.465884\n18 31 3.56 0.464112\n18 48 3.56 0.450252\n",
  "stderr": ""
}
```

### 2026-12-25T09:02:53.691916+00:00 · Research note

Use an integer row quotient under three-site shifts for H moments. Evaluate a Taylor enclosure of the return amplitude and its derivatives near the peak. Bound the curvature change using the second and fourth spectral moments.

### 2026-12-25T09:02:53.692369+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from fractions import Fraction as Q
from math import factorial
def moments(n,D):
    mask=(1<<n)-1
    A=mask//7*4
    S=[0]
    for j in range(n):
        S += [x+2**j for x in S if not ((x<<1)&(1<<j)) and (j!=n-1 or not x&1)]
    ind={}
    reps=[]
    for x in S:
        if x in ind:continue
        k=len(reps)
        reps.append(x)
        for h in range(0,n,3):ind[((x<<h)&mask)|(x>>(n-h))]=k
    N=[[ind[x^(1<<j)] for j in range(n) if (x^(1<<j)) in ind] for x in reps]
    v=[int(x==A) for x in reps]
    out=[]
    for l in range(D+1):
        out.append((-1)**(l//2)*v[ind[A]] if l%2==0 else 0)
        v=[sum(v[j] for j in row) for row in N]
    return out

def bracket(n):
    D=340
    z=moments(n,D)
    lo,hi=Q(7,2),Q(18,5)
    def val(t,j):
        a=0
        for l in range(D,j-1,-1):
            a=z[l]+a*t/(l-j+1)
        return a
    for j in range(3):
        check(n**j*(hi*n)**(D+1-j)/factorial(D+1-j)<Q(1,10**20))
    mid=(lo+hi)/2
    sign=1 if val(mid,0)>0 else -1
    def g(t,j):return sign*val(t,j)
    # Control curvature variation by the absolute third spectral moment
    M=Q(n,3)
    M4=z[4]
    print('bounds',n,sign,float(g(mid,0)),float(g(lo,1)),float(g(hi,1)),float(g(mid,2)),float(M*M4)**.5/20)
    for _ in range(13):
        a=(lo+hi)/2
        if g(a,1)>0:lo=a
        else:hi=a
    print(n,float(lo),float(hi),float(g(lo,0)**2))
for n in [6,12,18,24]:bracket(n)
```

### 2026-12-25T09:05:00.869756+00:00 · Research note

After the longer exploratory run hit a time limit, allow more runtime for the same exact-moment method, using shorter brackets for the three system sizes in the question.

### 2026-12-25T09:05:00.870139+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
from fractions import Fraction as Q
from math import factorial
def moments(n,D):
    mask=(1<<n)-1
    A=mask//7*4
    S=[0]
    for j in range(n):
        S += [x+2**j for x in S if not ((x<<1)&(1<<j)) and (j!=n-1 or not x&1)]
    ind={}
    reps=[]
    for x in S:
        if x in ind:continue
        k=len(reps)
        reps.append(x)
        for h in range(0,n,3):ind[((x<<h)&mask)|(x>>(n-h))]=k
    N=[[ind[x^(1<<j)] for j in range(n) if (x^(1<<j)) in ind] for x in reps]
    v=[int(x==A) for x in reps]
    out=[]
    for l in range(D+1):
        out.append((-1)**(l//2)*v[ind[A]] if l%2==0 else 0)
        v=[sum(v[j] for j in row) for row in N]
    return out

def bracket(n):
    D=340
    z=moments(n,D)
    lo,hi=Q(7,2),Q(18,5)
    def val(t,j):
        a=0
        for l in range(D,j-1,-1):
            a=z[l]+a*t/(l-j+1)
        return a
    for j in range(3):
        check(n**j*(hi*n)**(D+1-j)/factorial(D+1-j)<Q(1,10**20))
    mid=(lo+hi)/2
    sign=1 if val(mid,0)>0 else -1
    def g(t,j):return sign*val(t,j)
    # Control curvature variation by the absolute third spectral moment
    M=Q(n,3)
    M4=z[4]
    print('bounds',n,sign,float(g(mid,0)),float(g(lo,1)),float(g(hi,1)),float(g(mid,2)),float(M*M4)**.5/20)
    for _ in range(8):
        a=(lo+hi)/2
        if g(a,1)>0:lo=a
        else:hi=a
    print(n,float(lo),float(hi),float(g(lo,0)**2))
for n in [12,18,24]:bracket(n)
```

### 2026-12-25T09:05:38.421624+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "bounds 12 1 0.7769311303821257 0.17295688508733997 -0.16321075311913508 -3.379505701575723 0.6928203230275509\n12 3.551171875 3.5515625 0.6036256361792447\nbounds 18 1 0.6809658125418367 0.21860972147591576 -0.22520096398471987 -4.473821727091774 1.2727922061357855\n18 3.548828125 3.54921875 0.4637174400637012\nbounds 24 1 0.5989683871007703 0.25530936814422195 -0.2639899941318348 -5.249124118926385 1.9595917942265424\n24 3.548828125 3.54921875 0.35876694474786447\n",
  "stderr": ""
}
```

### 2026-12-25T09:12:56.903684+00:00 · Literature search and source review

```text
{
  "query": "period-three revival PXP automaton half time, time step",
  "opened": [
    "https://arxiv.org/pdf/2312.16288"
  ],
  "finding": "The authors give the period comparison in the supplement. I compare half pulses by translation and certify the continuous-time critical point separately."
}
```

### 2026-12-25T09:13:22.503218+00:00 · Research note

Compute even moments by orbit-weighted norms. Bound the variation of the curvature by Cauchy-Schwarz on the spectral measure. The rotation sweep is only illustrative.

### 2026-12-25T09:13:22.503565+00:00 · Write exploratory program

```text
def check(value):
    if not value: raise ArithmeticError("test failed")
def pulses(s):
    h=[s]
    for r in range(12):
        s=''.join(str(1-int(c))if k%2==1-r%2 and s[k-1]==s[(k+1)%6]=='0' else c for k,c in enumerate(s))
        h.append(s)
    return h
z=pulses("001001")
check(z[:6]==['001001','001000','100010','100010','001000','001001'])
check(all(z[i+5]==s[3:]+s[:3] for i,s in enumerate(z[:8])))
check([i for i,s in enumerate(pulses("010101")[:7]) if s=="010101"]==[0,5,6])
from fractions import Fraction as Q
from math import factorial
def moments(n,D):
    mask=(1<<n)-1
    A=mask//7*4
    S=[0]
    for j in range(n):
        S += [x+2**j for x in S if not ((x<<1)&(1<<j)) and (j!=n-1 or not x&1)]
    ind={}
    reps=[]
    for x in S:
        if x in ind:continue
        k=len(reps)
        reps.append(x)
        for h in range(0,n,3):ind[((x<<h)&mask)|(x>>(n-h))]=k
    N=[[ind[x^(1<<j)] for j in range(n) if (x^(1<<j)) in ind] for x in reps]
    v=[int(x==A) for x in reps]
    out=[]
    from collections import Counter
    weights=Counter(ind.values())
    out=[0]*(D+1)
    for l in range(D//2+1):
        out[2*l]=(-1)**l*sum(weights[i]*x*x for i,x in enumerate(v) if x)
        v=[sum(v[j] for j in row) if (l+1+n//3-reps[i].bit_count())%2==0 else 0 for i,row in enumerate(N)]
    return out

def bracket(n):
    D=340
    z=moments(n,D)
    lo,hi=Q(7,2),Q(18,5)
    def val(t,j):
        a=0
        for l in range(D,j-1,-1):
            a=z[l]+a*t/(l-j+1)
        return a
    for j in range(3):
        check(n**j*(hi*n)**(D+1-j)/factorial(D+1-j)<Q(1,10**20))
    mid=(lo+hi)/2
    sign=1 if val(mid,0)>0 else -1
    def g(t,j):return sign*val(t,j)
    # Control curvature variation by the absolute third spectral moment
    M=Q(n,3)
    M4=z[4]
    print('bounds',n,sign,float(g(mid,0)),float(g(lo,1)),float(g(hi,1)),float(g(mid,2)),float(M*M4)**.5/20)
    e=Q(1,10**20)
    check(-z[2]==M and sign==1)
    check(g(mid,0)>e and (g(mid,0)-e)**2>M/400)
    check(g(mid,2)<-e and (g(mid,2)+e)**2>M*M4/400)
    check(g(lo,1)>e and g(hi,1)<-e)
    for _ in range(13):
        a=(lo+hi)/2
        check(abs(g(a,1))>e)
        if g(a,1)>0:lo=a
        else:hi=a
    print(n,float(lo),float(hi),float(g(lo,0)**2))
for n in [12,18,24]:bracket(n)
from math import sin,cos,pi
def chain(n):
    states=[0]
    for j in range(n):
        states += [x+(1<<j) for x in states if not ((x<<1)&(1<<j)) and (j!=n-1 or not x&1)]
    ids={v:i for i,v in enumerate(states)}
    moves=[[(i,ids[x|1<<j])for i,x in enumerate(states) if not x>>j&1 and x|1<<j in ids] for j in range(n)]
    at=ids[sum(1<<j for j in range(2,n,3))]
    def F(t,m):
        c,s=cos(2*t/m),sin(2*t/m)
        a=[0.]*len(ids)
        a[at]=1.
        for u in range(m):
            for j in range(1-u%2,n,2):
                for x,y in moves[j]:
                    a[x],a[y]=c*a[x]-s*a[y],s*a[x]+c*a[y]
        return a[at]**2
    return F
for n in (18,):
    F=chain(n)
    for m in (5,6,7,8,9,19,48):
        ts=[3.20+i*.04 for i in range(21) if 3.2+i*.04<=m*pi/4]
        v,t=max((F(t,m),t) for t in ts)
        print(n,m,round(t,3),round(v,6))
```

### 2026-12-25T09:13:34.052871+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "bounds 12 1 0.7769311303821257 0.17295688508733997 -0.16321075311913508 -3.379505701575723 0.6928203230275509\n12 3.551171875 3.55118408203125 0.6036256361792447\nbounds 18 1 0.6809658125418367 0.21860972147591576 -0.22520096398471987 -4.473821727091774 1.2727922061357855\n18 3.54898681640625 3.5489990234375 0.463717523420273\nbounds 24 1 0.5989683871007703 0.25530936814422195 -0.2639899941318348 -5.249124118926385 1.9595917942265424\n24 3.54888916015625 3.5489013671875 0.3587669592012345\n18 5 3.92 0.999765\n18 6 3.6 0.018763\n18 7 3.68 0.568082\n18 8 3.6 0.136414\n18 9 3.6 0.497226\n18 19 3.56 0.465884\n18 48 3.56 0.450252\n",
  "stderr": ""
}
```

### 2026-12-25T09:14:32.867592+00:00 · Import redacted Codex command export for this research task

```text
[
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-1381\nnote(1381,\\\"Resolve half-step counts between the exact orbit and the continuous limit. The basis-phase transform makes the sublattice rotations real.\\\")\ntest(1381,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom math import sin,cos,pi\\\\ndef chain(n):\\\\n    states=[0]\\\\n    for j in range(n):\\\\n        states += [x+(1<<j) for x in states if not ((x<<1)&(1<<j)) and (j\"'!=n-1 or not x&1)]'\"\\\\n    ids={v:i for i,v in enumerate(states)}\\\\n    moves=[[(i,ids[x|1<<j])for i,x in enumerate(states) if not x>>j&1 and x|1<<j in ids] for j in range(n)]\\\\n    at=ids[sum(1<<j for j in range(2,n,3))]\\\\n    def F(t,m):\\\\n        c,s=cos(2*t/m),sin(2*t/m)\\\\n        a=[0.]*len(ids)\\\\n        a[at]=1.\\\\n        for u in range(m):\\\\n            for j in range(1-u%2,n,2):\\\\n                for x,y in moves[j]:\\\\n                    a[x],a[y]=c*a[x]-s*a[y],s*a[x]+c*a[y]\\\\n        return a[at]**2\\\\n    return F\\\\nfor n in (12,18):\\\\n    F=chain(n)\\\\n    for m in (5,6,7,8,9,11,14,19,31,48):\\\\n        ts=[3.20+i*.04 for i in range(21) if 3.2+i*.04<=m*pi/4]\\\\n        v,t=max((F(t,m),t) for t in ts)\\\\n        print(n,m,round(t,3),round(v,6))\\\")\nPY",
    "exitCode": 0,
    "durationMs": 16382,
    "output": {
      "text": "1381 12 5 3.92 0.999843\n12 6 3.6 0.071666\n12 7 3.68 0.686814\n12 8 3.6 0.267467\n12 9 3.6 0.629673\n12 11 3.6 0.614972\n12 14 3.56 0.475831\n12 19 3.56 0.604845\n12 31 3.56 0.603783\n12 48 3.56 0.592022\n18 5 3.92 0.999765\n18 6 3.6 0.018763\n18 7 3.68 0.568082\n18 8 3.6 0.136414\n18 9 3.6 0.497226\n18 11 3.6 0.478891\n18 14 3.56 0.324247\n18 19 3.56 0.465884\n18 31 3.56 0.464112\n18 48 3.56 0.450252\n \n",
      "truncated": false
    }
  },
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-1381\nnote(1381,\\\"After the longer exploratory run hit a time limit, allow more runtime for the same exact-moment method, using shorter brackets for the three system sizes in the question.\\\")\ntest(1381,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\nfrom fractions import Fraction as Q\\\\nfrom math import factorial\\\\ndef moments(n,D):\\\\n    mask=(1<<n)-1\\\\n    A=mask//7*4\\\\n    S=[0]\\\\n    for j in range(n):\\\\n        S += [x+2**j for x in S if not ((x<<1)&(1<<j)) and (j\"'!=n-1 or not x&1)]'\"\\\\n    ind={}\\\\n    reps=[]\\\\n    for x in S:\\\\n        if x in ind:continue\\\\n        k=len(reps)\\\\n        reps.append(x)\\\\n        for h in range(0,n,3):ind[((x<<h)&mask)|(x>>(n-h))]=k\\\\n    N=[[ind[x\"'^(1<<j)] for j in range(n) if (x''^(1<<j)) in ind] for x in reps]'\"\\\\n    v=[int(x==A) for x in reps]\\\\n    out=[]\\\\n    for l in range(D+1):\\\\n        out.append((-1)**(l//2)*v[ind[A]] if l%2==0 else 0)\\\\n        v=[sum(v[j] for j in row) for row in N]\\\\n    return out\\\\n\\\\ndef bracket(n):\\\\n    D=340\\\\n    z=moments(n,D)\\\\n    lo,hi=Q(7,2),Q(18,5)\\\\n    def val(t,j):\\\\n        a=0\\\\n        for l in range(D,j-1,-1):\\\\n            a=z[l]+a*t/(l-j+1)\\\\n        return a\\\\n    for j in range(3):\\\\n        check(n**j*(hi*n)**(D+1-j)/factorial(D+1-j)<Q(1,10**20))\\\\n    mid=(lo+hi)/2\\\\n    sign=1 if val(mid,0)>0 else -1\\\\n    def g(t,j):return sign*val(t,j)\\\\n    # Control curvature variation by the absolute third spectral moment\\\\n    M=Q(n,3)\\\\n    M4=z[4]\\\\n    print('bounds',n,sign,float(g(mid,0)),float(g(lo,1)),float(g(hi,1)),float(g(mid,2)),float(M*M4)**.5/20)\\\\n    for _ in range(8):\\\\n        a=(lo+hi)/2\\\\n        if g(a,1)>0:lo=a\\\\n        else:hi=a\\\\n    print(n,float(lo),float(hi),float(g(lo,0)**2))\\\\nfor n in [12,18,24]:bracket(n)\\\")\nPY",
    "exitCode": 0,
    "durationMs": 37955,
    "output": {
      "text": "1381 bounds 12 1 0.7769311303821257 0.17295688508733997 -0.16321075311913508 -3.379505701575723 0.6928203230275509\n12 3.551171875 3.5515625 0.6036256361792447\nbounds 18 1 0.6809658125418367 0.21860972147591576 -0.22520096398471987 -4.473821727091774 1.2727922061357855\n18 3.548828125 3.54921875 0.4637174400637012\nbounds 24 1 0.5989683871007703 0.25530936814422195 -0.2639899941318348 -5.249124118926385 1.9595917942265424\n24 3.548828125 3.54921875 0.35876694474786447\n \n",
      "truncated": false
    }
  },
  {
    "type": "commandExecution",
    "command": "python3 - <<'PY'\nfrom research import *\n# published experiment PC-1381\nnote(1381,\\\"Compute even moments by orbit-weighted norms. Bound the variation of the curvature by Cauchy-Schwarz on the spectral measure. The rotation sweep is only illustrative.\\\")\ntest(1381,\\\"def check(value):\\\\n    if not value: raise ArithmeticError(\\\\\\\"test failed\\\\\\\")\\\\ndef pulses(s):\\\\n    h=[s]\\\\n    for r in range(12):\\\\n        s=''.join(str(1-int(c))if k%2==1-r%2 and s[k-1]==s[(k+1)%6]=='0' else c for k,c in enumerate(s))\\\\n        h.append(s)\\\\n    return h\\\\nz=pulses(\\\\\\\"001001\\\\\\\")\\\\ncheck(z[:6]==['001001','001000','100010','100010','001000','001001'])\\\\ncheck(all(z[i+5]==s[3:]+s[:3] for i,s in enumerate(z[:8])))\\\\ncheck([i for i,s in enumerate(pulses(\\\\\\\"010101\\\\\\\")[:7]) if s==\\\\\\\"010101\\\\\\\"]==[0,5,6])\\\\nfrom fractions import Fraction as Q\\\\nfrom math import factorial\\\\ndef moments(n,D):\\\\n    mask=(1<<n)-1\\\\n    A=mask//7*4\\\\n    S=[0]\\\\n    for j in range(n):\\\\n        S += [x+2**j for x in S if not ((x<<1)&(1<<j)) and (j\"'!=n-1 or not x&1)]'\"\\\\n    ind={}\\\\n    reps=[]\\\\n    for x in S:\\\\n        if x in ind:continue\\\\n        k=len(reps)\\\\n        reps.append(x)\\\\n        for h in range(0,n,3):ind[((x<<h)&mask)|(x>>(n-h))]=k\\\\n    N=[[ind[x\"'^(1<<j)] for j in range(n) if (x''^(1<<j)) in ind] for x in reps]'\"\\\\n    v=[int(x==A) for x in reps]\\\\n    out=[]\\\\n    from collections import Counter\\\\n    weights=Counter(ind.values())\\\\n    out=[0]*(D+1)\\\\n    for l in range(D//2+1):\\\\n        out[2*l]=(-1)**l*sum(weights[i]*x*x for i,x in enumerate(v) if x)\\\\n        v=[sum(v[j] for j in row) if (l+1+n//3-reps[i].bit_count())%2==0 else 0 for i,row in enumerate(N)]\\\\n    return out\\\\n\\\\ndef bracket(n):\\\\n    D=340\\\\n    z=moments(n,D)\\\\n    lo,hi=Q(7,2),Q(18,5)\\\\n    def val(t,j):\\\\n        a=0\\\\n        for l in range(D,j-1,-1):\\\\n            a=z[l]+a*t/(l-j+1)\\\\n        return a\\\\n    for j in range(3):\\\\n        check(n**j*(hi*n)**(D+1-j)/factorial(D+1-j)<Q(1,10**20))\\\\n    mid=(lo+hi)/2\\\\n    sign=1 if val(mid,0)>0 else -1\\\\n    def g(t,j):return sign*val(t,j)\\\\n    # Control curvature variation by the absolute third spectral moment\\\\n    M=Q(n,3)\\\\n    M4=z[4]\\\\n    print('bounds',n,sign,float(g(mid,0)),float(g(lo,1)),float(g(hi,1)),float(g(mid,2)),float(M*M4)**.5/20)\\\\n    e=Q(1,10**20)\\\\n    check(-z[2]==M and sign==1)\\\\n    check(g(mid,0)>e and (g(mid,0)-e)**2>M/400)\\\\n    check(g(mid,2)<-e and (g(mid,2)+e)**2>M*M4/400)\\\\n    check(g(lo,1)>e and g(hi,1)<-e)\\\\n    for _ in range(13):\\\\n        a=(lo+hi)/2\\\\n        check(abs(g(a,1))>e)\\\\n        if g(a,1)>0:lo=a\\\\n        else:hi=a\\\\n    print(n,float(lo),float(hi),float(g(lo,0)**2))\\\\nfor n in [12,18,24]:bracket(n)\\\\nfrom math import sin,cos,pi\\\\ndef chain(n):\\\\n    states=[0]\\\\n    for j in range(n):\\\\n        states += [x+(1<<j) for x in states if not ((x<<1)&(1<<j)) and (j\"'!=n-1 or not x&1)]'\"\\\\n    ids={v:i for i,v in enumerate(states)}\\\\n    moves=[[(i,ids[x|1<<j])for i,x in enumerate(states) if not x>>j&1 and x|1<<j in ids] for j in range(n)]\\\\n    at=ids[sum(1<<j for j in range(2,n,3))]\\\\n    def F(t,m):\\\\n        c,s=cos(2*t/m),sin(2*t/m)\\\\n        a=[0.]*len(ids)\\\\n        a[at]=1.\\\\n        for u in range(m):\\\\n            for j in range(1-u%2,n,2):\\\\n                for x,y in moves[j]:\\\\n                    a[x],a[y]=c*a[x]-s*a[y],s*a[x]+c*a[y]\\\\n        return a[at]**2\\\\n    return F\\\\nfor n in (18,):\\\\n    F=chain(n)\\\\n    for m in (5,6,7,8,9,19,48):\\\\n        ts=[3.20+i*.04 for i in range(21) if 3.2+i*.04<=m*pi/4]\\\\n        v,t=max((F(t,m),t) for t in ts)\\\\n        print(n,m,round(t,3),round(v,6))\\\")\nPY",
    "exitCode": 0,
    "durationMs": 11612,
    "output": {
      "text": "1381 bounds 12 1 0.7769311303821257 0.17295688508733997 -0.16321075311913508 -3.379505701575723 0.6928203230275509\n12 3.551171875 3.55118408203125 0.6036256361792447\nbounds 18 1 0.6809658125418367 0.21860972147591576 -0.22520096398471987 -4.473821727091774 1.2727922061357855\n18 3.54898681640625 3.5489990234375 0.463717523420273\nbounds 24 1 0.5989683871007703 0.25530936814422195 -0.2639899941318348 -5.249124118926385 1.9595917942265424\n24 3.54888916015625 3.5489013671875 0.3587669592012345\n18 5 3.92 0.999765\n18 6 3.6 0.018763\n18 7 3.68 0.568082\n18 8 3.6 0.136414\n18 9 3.6 0.497226\n18 19 3.56 0.465884\n18 48 3.56 0.450252\n \n",
      "truncated": false
    }
  }
]
```

### 2026-12-25T09:14:32.868004+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T09:14:49.626526+00:00 · python3 -IB check.py

```text
bounds 12 1 0.7769311303821257 0.17295688508733997 -0.16321075311913508 -3.379505701575723 0.6928203230275509
12 3.551171875 3.55118408203125 0.6036256361792447
bounds 18 1 0.6809658125418367 0.21860972147591576 -0.22520096398471987 -4.473821727091774 1.2727922061357855
18 3.54898681640625 3.5489990234375 0.463717523420273
bounds 24 1 0.5989683871007703 0.25530936814422195 -0.2639899941318348 -5.249124118926385 1.9595917942265424
24 3.54888916015625 3.5489013671875 0.3587669592012345
18 5 3.92 0.999765
18 6 3.6 0.018763
18 7 3.68 0.568082
18 8 3.6 0.136414
18 9 3.6 0.497226
18 19 3.56 0.465884
18 48 3.56 0.450252

```

### 2026-12-25T09:15:16.838041+00:00 · python3 -IOB check.py

```text
bounds 12 1 0.7769311303821257 0.17295688508733997 -0.16321075311913508 -3.379505701575723 0.6928203230275509
12 3.551171875 3.55118408203125 0.6036256361792447
bounds 18 1 0.6809658125418367 0.21860972147591576 -0.22520096398471987 -4.473821727091774 1.2727922061357855
18 3.54898681640625 3.5489990234375 0.463717523420273
bounds 24 1 0.5989683871007703 0.25530936814422195 -0.2639899941318348 -5.249124118926385 1.9595917942265424
24 3.54888916015625 3.5489013671875 0.3587669592012345
18 5 3.92 0.999765
18 6 3.6 0.018763
18 7 3.68 0.568082
18 8 3.6 0.136414
18 9 3.6 0.497226
18 19 3.56 0.465884
18 48 3.56 0.450252

```
