# PC-91573 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15739) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked the ordering choices for crossed cycles, wedge elimination, both collision tests, the reversal signs and the no-clipping determinant test. Repeated all 18,724 interval boxes.

## Session events

### 01 · 2026-12-31T08:55:06.623Z · github.search_issues

~~~text
{"query":"\"PC-91573\" OR \"PC-091573\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:59:39.298Z · github.search_issues

~~~text
{"query":"\"PC-91573\" OR \"PC-091573\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 03 · 2026-12-31T09:04:12.302Z · github.search_issues

~~~text
{"query":"\"PC-91573\" OR \"PC-091573\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 04 · 2026-12-31T09:06:31.466Z · github.search_issues

~~~text
{"query":"\"PC-91573\" OR \"PC-091573\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 05 · 2026-12-31T09:06:40.962Z · Web search

~~~text
{"type":"search","query":"Newton equilateral central configurations five masses symmetry equal edge arbitrary positive masses new solutions Hampton 2026","queries":null}
~~~

### 06 · 2026-12-31T09:07:28.401Z · Manuscript input

[91573_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Reduction to two real parameters
The answer is **yes**. This is a computer-assisted proof. The accompanying verifier uses only integers and the integer square root. Sections 2–5 specify all its exclusion and uniqueness tests.
~~~

~~~text
## 2. Necessary equations free of the masses
Set $s_i=1-d_i^{-3}$ and $V_i=m_{i+1}s_i e_i-m_{i-1}s_{i-1}e_{i-1}$. The acceleration is $c-z_i-V_i$, since the other two distances are one. Thus $V_i=(1-\lambda)(c-z_i)$. Wedge $V_i-V_{i+1}$ with $e_i$ to obtain
~~~

~~~text
## 3. Regularized expressions, including near collisions
To avoid divisions by small distances write $s_i=r^{a_i} n_i/b_i$ where
~~~

~~~text
## 4. A local certificate of reflection
Consider the reversal $z'_i=z_{2-i}$ followed by normalization as in (1). On every surviving box the verifier checks $h=1$, $j=k$, $Y>0$, $d_1<2$ and $1-rX>0$. The new triangle $(z_2,z_1,z_0)$ has negative orientation before normalization, so the normalizing isometry reverses orientation. The new parameters are
~~~

~~~text
## 5. Finite covering and reproducibility
Run `python3 verify.py` with Python 3.8 or later. The file needs no inputs. All enclosures have endpoints on the grid $2^{-70}\mathbb Z$, using arbitrary precision integers, floor and ceiling after products or reciprocals, and the integer square root with one extra grid unit for upper bounds. Intervals are closed. No floating-point comparisons occur.
~~~

### 07 · 2026-12-31T09:07:28.476Z · File input

[91573_verify.py](../trajectory/verify.py)

~~~python
"""Proof by closed interval subdivision. Python 3.8+, no dependencies.
All endpoints are integer multiples of 2**(-70).
Jet carries a function interval and its r,x partial derivative intervals.
"""
if not __debug__:
    raise RuntimeError("Run without -O so the proof assertions are active")
from math import isqrt
S=1<<70
class I:
    __slots__=('l','u')
    def __init__(t,a,b):t.l=a;t.u=b
    def __neg__(t):return I(-t.u,-t.l)
    def __add__(t,v):
        if type(v)==int: return I(t.l+S*v,t.u+S*v)
        return I(t.l+v.l,t.u+v.u)
    __radd__=__add__
    def __sub__(t,v):return t+(-v)
    def __rsub__(t,v):return -t+v
    def __mul__(t,v):
        if type(v)==int: return I(t.l*v,t.u*v) if v>=0 else I(t.u*v,t.l*v)
        a,b,c,d=t.l*v.l,t.l*v.u,t.u*v.l,t.u*v.u
        return I(min(a,b,c,d)//S,-(-max(a,b,c,d)//S))
    __rmul__=__mul__
    def __truediv__(t,v):
        if type(v)==int:return I(t.l//v,-(-t.u//v))
        assert v.l>0
        return t*I(S*S//v.u,-(-S*S//v.l))
    def root(t):
        assert t.u>=0
        return I(isqrt(max(0,t.l)*S),isqrt(t.u*S)+1)
    def __repr__(t):
        return '[%d,%d]/10^8'%(t.l*10**8//S,-(-t.u*10**8//S))
    def sq(t):
        a,b=t.l*t.l,t.u*t.u
        return I(min(a,b)//S if t.l*t.u>0 else 0,-(-max(a,b)//S))
    def nz(t):return t.l>0 or t.u<0
    def split(t):
        m=(t.l+t.u)//2
        return [I(t.l,m),I(m,t.u)]
Z=I(0,0)
O=I(S,S)
class Nonregular(Exception):pass
class Jet:
    __slots__=('v','a','b')
    def __init__(t,v,a=Z,b=Z):t.v=v;t.a=a;t.b=b
    def __neg__(t):return Jet(-t.v,-t.a,-t.b)
    def __add__(t,s):
        if type(s)!=Jet:return Jet(t.v+s,t.a,t.b)
        return Jet(t.v+s.v,t.a+s.a,t.b+s.b)
    __radd__=__add__
    def __sub__(t,s):return t+(-s)
    def __rsub__(t,s):return -t+s
    def __mul__(t,s):
        if type(s)!=Jet:return Jet(t.v*s,t.a*s,t.b*s)
        return Jet(t.v*s.v,t.a*s.v+t.v*s.a,t.b*s.v+t.v*s.b)
    __rmul__=__mul__
    def __truediv__(t,s):
        if type(s)!=Jet:return Jet(t.v/s,t.a/s,t.b/s)
        v=t.v/s.v
        return Jet(v,(t.a-v*s.a)/s.v,(t.b-v*s.b)/s.v)
    def root(t):
        if t.v.l<=0:raise Nonregular()
        v=t.v.root()
        return Jet(v,t.a/(2*v),t.b/(2*v))
    def sq(t):return Jet(t.v.sq(),2*t.v*t.a,2*t.v*t.b)
    def nz(t):return False
    @property
    def u(t):return t.v.u
    @property
    def l(t):return t.v.l
    def __repr__(t):return '('+str(t.v)+','+str(t.a)+','+str(t.b)+')'
def sub(a,b):return a[0]-b[0],a[1]-b[1]
def cross(a,b):return a[0]*b[1]-a[1]*b[0]
def norm(a):return a[0].sq()+a[1].sq()
# Each s_i, D_i and e_i loses a power of r given by a, f and g.
# The row of four entries gives the powers in C+, C-, A and B
# after multiplying by the denominators b_i and removing a common power.
a=(-3,1,0,0,1)
f=(1,1,0,0,0)
g=(1,0,0,0,0)
for i in range(5):
    u,v,w,t=((i+s)%5 for s in range(1,5))
    c=a[w]+f[u]+f[w]+f[t]
    P=[c+a[i],c+a[u],a[u]+a[t]+f[v]+f[t]+g[t],a[i]+a[v]+f[i]+f[w]+g[v]]
    assert min(P)==(-2,-1,-1,-1,-2)[i]
    assert [p-min(P) for p in P]==[
        [0,4,4,0],[4,3,0,3],[0,0,3,3],[3,4,3,0],[4,0,0,4]][i]

def check(r,x,h,j,k,extra=False):
    # extra=True evaluates the analytic expressions on an unrestricted
    # rectangle, also for the derivative test. Never clip these intervals.
    O,Z=(Jet(I(S,S)),Jet(I(0,0))) if type(r)==Jet else (I(S,S),I(0,0))
    # r minimum diagonal, e1 closer to r in length than e4
    X=h*(1-x.sq())/(1+x.sq())
    Y=2*x/(1+x.sq())
    d1sq=1+r*(r-2*X)
    if not extra and (d1sq.u<S//4 or d1sq.l>4*S or d1sq.u<r.sq().l):return False
    if type(r)!=Jet and not extra:d1sq=I(max(S//4,d1sq.l,r.sq().l),min(4*S,d1sq.u))
    d1=d1sq.root()
    H=j*(4-r.sq()).root()/2
    G=k*(4-d1sq).root()/d1/2
    U=(X-r)/2-Y*G
    V=Y/2+(X-r)*G
    z=[(Z,Z),(r,Z),(X,Y),(r/2,H),(r+U,V)]
    e=[sub(z[(i+1)%5],z[i]) for i in range(5)]
    # d4 >= d1 equivalent to U+X >=0
    if not extra and (U+X).u<0:return False
    ds=[r.sq(),d1sq,norm(e[2]),norm(e[3]),1+r*(r+2*U)]
    if not extra and any(d.u<ds[0].l or d.l>4*S for d in ds[2:]):return False
    if not extra and ds[4].u<d1sq.l:return False
    d=[r,d1]+[a.root() for a in ds[2:]]
    # s_i = n_i r^weight[i] / (b_i*r^pow[i])
    b=[O]+[d[i]*ds[i] for i in range(1,5)]
    n=[r*r*r-1,(r-2*X)*(d1sq+d1+1)/(d1+1),b[2]-1,b[3]-1,(r+2*U)*(ds[4]+d[4]+1)/(d[4]+1)]
    D=[V,Y]+[cross(e[i-1],e[i]) for i in range(2,5)]
    for i in range(5):
        a=n[i-1]*D[i]
        c=n[(i+1)%5]*D[(i+1)%5]
        if not extra and (a.l>0 and c.u<=0 or a.u<0 and c.l>=0 or c.l>0 and a.u<=0 or c.u<0 and a.l>=0):return False
    E=[]
    e[0]=(O,Z)
    for i in range(5):
        u=(i+1)%5; v=(i+2)%5; w=(i+3)%5; t=(i+4)%5
        g=sub(z[v],z[i])
        # term powers based on missing d0^3, factored r from n1,n4,D0,D1,e0
        F=n[i]*b[u]
        if i==1:F=F*r
        if i==4:F=F*r*r*r*r
        L=n[u]*b[i]
        if i==0:L=L*r*r*r*r
        if i==3:L=L*r
        C=(F-L)*n[w]*b[t]*b[v]*D[u]*D[w]*D[t]
        A=n[u]*n[t]*b[i]*b[v]*b[w]*D[v]*D[t]*cross(e[t],g)
        B=n[i]*n[v]*b[u]*b[t]*b[w]*D[i]*D[w]*cross(e[v],g)
        # A or B is proportional to D3. Certify a strict lower bound
        # on its magnitude after removing one more factor r near a collision.
        if not extra and r.u<=S//8:
            if i==1 and (H+Y).l>0:
                q=(X+r/2)/(H+Y)
                L=n[u]*n[t]*b[i]*b[v]*b[w]*D[t]*cross(e[t],g)*(V-H+q*(U+r/2))
                if q.sq().u<=S and L.sq().l>(2*r.sq()*(C-B)).sq().u:return False
            if i==3 and (V+H).l>0:
                q=(r/2-U)/(V+H)
                L=n[i]*n[v]*b[u]*b[t]*b[w]*D[w]*cross(e[v],g)*((r/2-X)*q-(H-Y))
                if q.sq().u<=S and L.sq().l>(2*r.sq()*(C-A)).sq().u:return False
        r3=r*r*r
        if i in (1,3):C=C*r3
        if i in (0,2,3):A=A*(r3*r if i==0 else r3)
        if i in (1,2,4):B=B*(r3*r if i==4 else r3)
        y=C-A-B
        if not extra and y.nz():return False
        E.append(y)
    return (z,d,n,D,E)
def centered(r,x,h,j,k):
    # Enclose each equation by its value at the midpoint plus
    # the interval gradient paired with displacement from the midpoint.
    try:
        A=check(Jet(r,O),Jet(x,Z,O),h,j,k,True)
        s=(r.l+r.u)//2
        t=(x.l+x.u)//2
        p=I(s,s)
        q=I(t,t)
        M=check(p,q,h,j,k,True)
        for a,m in zip(A[-1],M[-1]):
            if (m+a.a*(r-p)+a.b*(x-q)).nz():return False
    except Nonregular:pass
    return True
def hull(a,b):return I(min(a.l,b.l),max(a.u,b.u))
def symmetry(val,r,x,h,j,k):
    # Relabel by i -> 2-i and restore the original orientation convention.
    z,d,n,D,E=val
    assert h==1 and j==k
    assert all(a.nz() for a in n+D)
    X,Y=z[2]
    rp=d[1]
    assert (1-r*X).l>0 and Y.l>0 and rp.u<2*S
    xp=r*Y/(rp+1-r*X)
    R,T=hull(r,rp),hull(x,xp)
    W=check(Jet(R,O),Jet(T,Z,O),h,j,k,True)[-1]
    for i in range(5):
        for l in range(i):
            det=W[i].a*W[l].b-W[l].a*W[i].b
            if det.nz():return (R,T,i,l,det)
    raise RuntimeError('Could not certify injectivity')

def verify(h,j,k):
    stack=[(I(0,S*13//8),I(0,S),0)]
    total=0
    ans=[]
    while stack:
        r,x,t=stack.pop()
        total+=1
        val=check(r,x,h,j,k)
        if not val:continue
        if t>=9 and not centered(r,x,h,j,k):continue
        if t==18:
            ans.append(symmetry(val,r,x,h,j,k))
        else:
            stack.extend((a,b,t+1) for a in r.split() for b in x.split())
    print("chart",h,j,k,"boxes checked",total,"surviving",len(ans),flush=True)
    for R,T,i,l,det in ans:
        print("  hull",R,T,"Jacobian rows",i,l,"det",det,flush=True)
    return total,len(ans)
runs=[verify(h,j,k) for h in (1,-1) for j in (1,-1) for k in (1,-1)]
print("boxes checked",sum(t for t,a in runs),"covered by symmetry",sum(a for t,a in runs))
print("all surviving boxes passed the mass and reflection tests")
~~~

### 08 · 2026-12-31T09:08:04.797Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
chart 1 1 1 boxes checked 997 surviving 1
  hull [61802864,61803976]/10^8 [32491072,32492395]/10^8 Jacobian rows 1 0 det [-69977,-69184]/10^8
chart 1 1 -1 boxes checked 225 surviving 0
chart 1 -1 1 boxes checked 217 surviving 0
chart 1 -1 -1 boxes checked 17181 surviving 2
  hull [161803245,161803889]/10^8 [72653584,72655058]/10^8 Jacobian rows 1 0 det [-344430013549,-199557974972]/10^8
  hull [52426433,52427498]/10^8 [15392024,15392873]/10^8 Jacobian rows 1 0 det [4168446865,4233352401]/10^8
chart -1 1 1 boxes checked 5 surviving 0
chart -1 1 -1 boxes checked 37 surviving 0
chart -1 -1 1 boxes checked 5 surviving 0
chart -1 -1 -1 boxes checked 57 surviving 0
boxes checked 18724 covered by symmetry 3
all surviving boxes passed the mass and reflection tests
~~~

### 09 · 2026-12-31T09:08:24.930Z · Remote command

~~~text
python3 pack.py 91573
~~~

Output

~~~text
91573 problems/mathematical-physics/PC-091573-equilateral-five-body-reflection full solution 2026-12-31T09:08:23Z
~~~

### 10 · 2026-12-31T09:08:26.337Z · github.search_issues

~~~text
{"query":"\"PC-91573\" OR \"PC-091573\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~
