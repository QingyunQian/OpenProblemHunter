# PC-6228 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006228/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

The orbit script tests the null specialization. The first generic kinematic solve failed a momentum check. Its source and output are archived under the name draft, with the local path removed. The corrected solve and the Risager and branch witnesses are in the other two scripts. Higher-point tests check slopes only.

## Session events

### 01 · 2026-12-31T06:16:23.092Z · Web search

~~~text
{"type":"search","query":"uniqueness non-MHV gravity tree asymptotic shifts gauge invariance four dimensions all helicity Rodina proof 2026","queries":null}
~~~

### 02 · 2026-12-31T06:16:28.208Z · github.search_issues

~~~text
{"query":"\"PC-6228\" OR \"PC-006228\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 03 · 2026-12-31T06:17:07.511Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/1909.02003","pattern":"uniqueness"}
~~~

### 04 · 2026-12-31T06:21:58.554Z · Web search

~~~text
{"type":"search","query":"gauge invariance alone local graviton amplitudes fixed helicities Ward identities leading soft theorem proof loophole Rodina four dimensions Weinberg","queries":null}
~~~

### 05 · 2026-12-31T06:22:57.471Z · Web search

~~~text
{"type":"search","query":null,"queries":["six-point graviton amplitude NMHV conjecture uniqueness BCFW falloff no input factorization gravity gauge completion 2026 n=6 shifts","proof Einstein gravity tree amplitudes same-helicity good BCFW multiline shift large z falloff hard shift Risager 6 point z power"]}
~~~

### 06 · 2026-12-31T06:22:57.863Z · Web search

~~~text
{"type":"search","query":null,"queries":["gravity amplitudes uniqueness six point NMHV BCFW shifts large z simple poles graviton six point unique 2026 bootstrapping four dimensional","Rodina Caron-Huot UV scaling n=6 gravity NMHV uniqueness anti MHV multi chiral shifts binary shifts Cauchy P^2 gauge invariance six gravitons benchmark"]}
~~~

### 07 · 2026-12-31T06:23:34.129Z · File input

[6228_orbit.py](../trajectory/orbit.py)

~~~python
"""Cut-orbit checks at fixed null total momentum."""
import sympy as S
x,y,z,a,b,c,d,e,t=S.symbols("x y z a b c d e t")
u=S.Matrix([1,0]);v=S.Matrix([0,1]);w=x*u+y*v
r=S.Matrix([[a,b]]);s=S.Matrix([[c,d]])
L=u.row_join(v).row_join(w)
B=(r-x*s).col_join(e*r-y*s).col_join(s)
P=L*B
assert P.expand()==S.Matrix([1,e])*r
# Rescale along the transverse holomorphic direction with fixed square data.
M=S.Matrix([[-e,1,0]]);q=S.Matrix([0,1,0])
# M must annihilate B, include third component.
M[0,2]=y-e*x
assert (M*B).expand()==S.zeros(1,2)
g=S.eye(3)+(t-1)*q*M
assert g.det()==t and (g*B-B).expand()==S.zeros(3,2)
assert (L*g).subs(t,0).rank()==1
print("rank-one transverse specialization at fixed P", (L*g).subs(t,0))
for i in range(3):
 for j in range(3):
  if j==i:continue
  T=S.eye(3);T[i,j]=t
  assert (L*T*T.inv()*B-P).expand()==S.zeros(2,2)
  if i<2:
   U=L*T;V=T.inv()*B
   assert (U[:,:2].det()-1).expand()==0 and V[2,:]==s
print("four good (--+) side shifts and all equal-helicity moves OK")
print("residual polynomial has weights four in c,d and four in the opposite free angle spinor")
~~~

### 08 · 2026-12-31T06:23:42.857Z · Remote command

~~~text
python orbit.py 2>&1 | tee orbit.txt
~~~

Output

~~~text
rank-one transverse specialization at fixed P Matrix([[1, 0, x], [e, 0, e*x]])
four good (--+) side shifts and all equal-helicity moves OK
residual polynomial has weights four in c,d and four in the opposite free angle spinor
~~~

### 09 · 2026-12-31T06:24:18.028Z · File input

[6228_draft.py](../trajectory/draft.py)

~~~python
"""Exact on-shell witnesses for non-degeneration of all shifted channels.
Run with python verify.py, Python 3.10+ standard library only.
"""
from itertools import combinations, permutations,product
from random import Random
from fractions import Fraction as Q
rng=Random(6228)
def vec():
    return tuple(Q(rng.randint(1,60)) for _ in range(2))
def add(*vs):
    return tuple(map(sum,zip(*vs)))
def scale(c,v):
    return tuple(c*x for x in v)
def det(a,b):
    return a[0]*b[1]-a[1]*b[0]
def momentum(k):
    a,b=k
    return tuple(i*j for i in a for j in b)
def split3(P):
    u,v,w,b=vec(),vec(),vec(),vec()
    l,r=P
    C=lambda a,d:scale(d/det(u,v),a)
    return [(u,add(C(r,det(l,v)),C(b,-det(w,v)))),
            (v,add(C(r,det(u,l)),C(b,-det(u,w)))),(w,b)]
def generic(n):
    base=[(vec(),vec()) for _ in range(n-3)]
    U,V,W=vec(),vec(),vec()
    base.append((W,vec()))
    m=add(*map(momentum,base))
    a,b=m[:2],m[2:]
    return base+[(U,scale(1/det(U,V),add(scale(-V[1],a),scale(V[0],b)))),
                 (V,scale(1/det(U,V),add(scale(U[1],b),scale(-U[0],a))))]
def col(P,kind):
    u,v=P
    h=vec()
    if kind==0:return [(u,h),(u,add(v,scale(-1,h)))]
    return [(h,v),(add(u,scale(-1,h)),v)]
def channels(n):
    for k in range(2,n//2+1):
        for S in combinations(range(n),k):
            if k*2<n or 0 in S: yield S
def check(X,groups):
    n=len(X); count=0
    assert not any(add(*map(momentum,X)))
    for S in channels(n):
        m=add(*(momentum(X[i]) for i in S))
        assert (m[0]*m[3]==m[1]*m[2])==(S in groups),("cut",S)
        for G in groups.values():
            for i,j in permutations(G,2):
                if (i in S)==(j in S):continue
                a,b=X[i][0],X[j][1]
                t=sum(det(a,X[k][0])*det(b,X[k][1]) for k in S)
                assert t,("collapsed moving channel",i,j,S)
                count+=1
    return count
P=(vec(),vec())
X=split3(P)+split3((P[0],scale(-1,P[1])))
print("triple nonzero slopes",check(X,{(0,1,2):range(3),(9,):range(3,6)}))
for n in [6,8,10]:
    for d in range(1,n//2):
        count=0
        for kinds in product((0,1),repeat=d):
            B=generic(n-d)
            X=[y for i,k in enumerate(kinds) for y in col(B[i],k)]+B[d:]
            G={tuple([2*i,2*i+1]):range(2*d,n) if not i else [] for i in range(d)}
            count+=check(X,G)
        print("n",n,"pair cuts",d,"nonzero slopes",count)
from math import comb
assert comb(6,3)//2==10
assert comb(3,2)*comb(3,1)==9
print("Six-point splits: 9 mixed in one permutation orbit, 1 unmixed")
print("PASS")
~~~

### 10 · 2026-12-31T06:24:23.647Z · Remote command

~~~text
python draft.py 2>&1 | tee draft.txt
~~~

Output

~~~text
triple nonzero slopes 168
Traceback (most recent call last):
  File "verify.py", line 66, in <module>
    count+=check(X,G)
           ^^^^^^^^^^
  File "verify.py", line 44, in check
    assert not any(add(*map(momentum,X)))
           ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
AssertionError
~~~

### 11 · 2026-12-31T06:24:43.735Z · Web search

~~~text
{"type":"search","query":null,"queries":["Rodina Trnka gravity amplitude large z uniqueness NMHV 6 point homogeneous conjecture multiline n-graviton cut UV scaling n point using constraints uniqueness","large complex shift pure Einstein gravity all tree NMHV six graviton using large momentum scaling no factorization uniqueness Laurent pole cubic graphs 2026"]}
~~~

### 12 · 2026-12-31T06:24:45.624Z · github.search_issues

~~~text
{"query":"\"PC-6228\" OR \"PC-006228\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 13 · 2026-12-31T06:25:13.535Z · File input

[6228_verify.py](../trajectory/verify.py)

~~~python
"""Exact on-shell witnesses for non-degeneration of all shifted channels.
Run with python verify.py, Python 3.10+ standard library only.
"""
from itertools import combinations, permutations,product
from random import Random
from fractions import Fraction as Q
rng=Random(6228)
def vec():
    return tuple(Q(rng.randint(1,1000000)) for _ in range(2))
def add(*vs):
    return tuple(map(sum,zip(*vs)))
def scale(c,v):
    return tuple(c*x for x in v)
def det(a,b):
    return a[0]*b[1]-a[1]*b[0]
def momentum(k):
    a,b=k
    return tuple(i*j for i in a for j in b)
def split3(P):
    u,v,w,b=vec(),vec(),vec(),vec()
    l,r=P
    C=lambda a,d:scale(d/det(u,v),a)
    return [(u,add(C(r,det(l,v)),C(b,-det(w,v)))),
            (v,add(C(r,det(u,l)),C(b,-det(u,w)))),(w,b)]
def generic(n):
    base=[(vec(),vec()) for _ in range(n-3)]
    U,V,W=vec(),vec(),vec()
    base.append((W,vec()))
    m=add(*map(momentum,base))
    a,b=m[:2],m[2:]
    return base+[(U,scale(1/det(U,V),add(scale(-V[1],a),scale(V[0],b)))),
                 (V,scale(1/det(U,V),add(scale(U[1],a),scale(-U[0],b))))]
def col(P,kind):
    u,v=P
    h=vec()
    if kind==0:return [(u,h),(u,add(v,scale(-1,h)))]
    return [(h,v),(add(u,scale(-1,h)),v)]
def channels(n):
    for k in range(2,n//2+1):
        for S in combinations(range(n),k):
            if k*2<n or 0 in S: yield S
def check(X,groups):
    n=len(X); count=0
    assert not any(add(*map(momentum,X)))
    for S in channels(n):
        m=add(*(momentum(X[i]) for i in S))
        assert (m[0]*m[3]==m[1]*m[2])==(S in groups),("cut",S)
        for G in groups.values():
            for i,j in permutations(G,2):
                if (i in S)==(j in S):continue
                a,b=X[i][0],X[j][1]
                t=sum(det(a,X[k][0])*det(b,X[k][1]) for k in S)
                assert t,("collapsed moving channel",i,j,S)
                count+=1
    return count
P=(vec(),vec())
X=split3(P)+split3((P[0],scale(-1,P[1])))
print("triple nonzero slopes",check(X,{(0,1,2):range(3),(9,):range(3,6)}))
for n in [6,8,10]:
    for d in range(1,n//2):
        count=0
        for kinds in product((0,1),repeat=d):
            B=generic(n-d)
            X=[y for i,k in enumerate(kinds) for y in col(B[i],k)]+B[d:]
            G={tuple([2*i,2*i+1]):range(2*d,n) if not i else [] for i in range(d)}
            count+=check(X,G)
        print("n",n,"pair cuts",d,"nonzero slopes",count)
from math import comb
assert comb(6,3)//2==10
assert comb(3,2)*comb(3,1)==9
print("Six-point splits: 9 mixed in one permutation orbit, 1 unmixed")
print("PASS")
~~~

### 14 · 2026-12-31T06:25:30.644Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
triple nonzero slopes 168
n 6 pair cuts 1 nonzero slopes 336
n 6 pair cuts 2 nonzero slopes 112
n 8 pair cuts 1 nonzero slopes 3720
n 8 pair cuts 2 nonzero slopes 2976
n 8 pair cuts 3 nonzero slopes 992
n 10 pair cuts 1 nonzero slopes 28448
n 10 pair cuts 2 nonzero slopes 30480
n 10 pair cuts 3 nonzero slopes 24384
n 10 pair cuts 4 nonzero slopes 8128
Six-point splits: 9 mixed in one permutation orbit, 1 unmixed
PASS
~~~

### 15 · 2026-12-31T06:28:41.389Z · File input

[6228_risager.py](../trajectory/risager.py)

~~~python
"""Exact on-shell witnesses for non-degeneration of all shifted channels.
Run with python verify.py, Python 3.10+ standard library only.
"""
from itertools import combinations, permutations,product
from random import Random
from fractions import Fraction as Q
rng=Random(6228)
def vec():
    return tuple(Q(rng.randint(1,1000000)) for _ in range(2))
def add(*vs):
    return tuple(map(sum,zip(*vs)))
def scale(c,v):
    return tuple(c*x for x in v)
def det(a,b):
    return a[0]*b[1]-a[1]*b[0]
def momentum(k):
    a,b=k
    return tuple(i*j for i in a for j in b)
def split3(P):
    u,v,w,b=vec(),vec(),vec(),vec()
    l,r=P
    C=lambda a,d:scale(d/det(u,v),a)
    return [(u,add(C(r,det(l,v)),C(b,-det(w,v)))),
            (v,add(C(r,det(u,l)),C(b,-det(u,w)))),(w,b)]
def generic(n):
    base=[(vec(),vec()) for _ in range(n-3)]
    U,V,W=vec(),vec(),vec()
    base.append((W,vec()))
    m=add(*map(momentum,base))
    a,b=m[:2],m[2:]
    return base+[(U,scale(1/det(U,V),add(scale(-V[1],a),scale(V[0],b)))),
                 (V,scale(1/det(U,V),add(scale(U[1],a),scale(-U[0],b))))]
def col(P,kind):
    u,v=P
    h=vec()
    if kind==0:return [(u,h),(u,add(v,scale(-1,h)))]
    return [(h,v),(add(u,scale(-1,h)),v)]
def channels(n):
    for k in range(2,n//2+1):
        for S in combinations(range(n),k):
            if k*2<n or 0 in S: yield S
def check(X,groups):
    n=len(X); count=0
    assert not any(add(*map(momentum,X)))
    for S in channels(n):
        m=add(*(momentum(X[i]) for i in S))
        assert (m[0]*m[3]==m[1]*m[2])==(S in groups),("cut",S)
        for G in groups.values():
            for i,j in permutations(G,2):
                if (i in S)==(j in S):continue
                a,b=X[i][0],X[j][1]
                t=sum(det(a,X[k][0])*det(b,X[k][1]) for k in S)
                assert t,("collapsed moving channel",i,j,S)
                count+=1
    return count

# Legs 0,1 and 2,3 are two angle cuts; all cases up to permutation.
# In both cases a negative leg is square-shifted. The parity dual
# interchanges the bracket types. A triple channel that does not move
# in the ambient six-leg kinematics needs no slope test.
for neg in [(0,2,4),(0,4,5)]:
    B=generic(4)
    X=col(B[0],0)+col(B[1],0)+B[2:]
    assert not any(add(*map(momentum,X)))
    eta=vec()
    C={neg[k]:det(X[neg[(k+1)%3]][0],X[neg[(k+2)%3]][0]) for k in range(3)}
    assert all(C.values()) and not any(add(*(scale(C[i],X[i][0]) for i in neg)))
    for S in channels(6):
        m=add(*(momentum(X[i]) for i in S))
        v=sum(C[i]*det(X[i][0],X[j][0])*det(eta,X[j][1]) for i in S if i in neg for j in S)
        fixed=len(set(neg)&set(S)) in (0,3)
        cut=S in ((0,1),(2,3))
        assert (m[0]*m[3]==m[1]*m[2])==cut
        assert (v==0)==(fixed or cut),(neg,S)
    print('negative legs',neg, 'only expected slope losses')
# Triple-free specialization on the back branch.
# A and P have the same square spinor, B and Q the same angle spinor.
r,s,t,z,w,h,q= [vec() for _ in range(7)]
P=(r,t);A=(s,t)
Qm=(add(r,s),z);Bm=(add(r,s),add(scale(-1,t),scale(-1,z)))
X=col(P,0)+col(Qm,1)+[A,Bm]
assert not any(add(*map(momentum,X)))
null=[]
for S in channels(6):
    m=add(*(momentum(X[i]) for i in S))
    if m[0]*m[3]==m[1]*m[2]:null.append(S)
print('Back branch null list',null)
assert null==[(0,1),(2,3),(0,1,4)]
~~~

### 16 · 2026-12-31T06:28:46.192Z · Remote command

~~~text
python risager.py 2>&1 | tee risager.txt
~~~

Output

~~~text
negative legs (0, 2, 4) only expected slope losses
negative legs (0, 4, 5) only expected slope losses
Back branch null list [(0, 1), (2, 3), (0, 1, 4)]
~~~

### 17 · 2026-12-31T06:28:51.715Z · Web search

~~~text
{"type":"search","query":null,"queries":["Risager expansion NMHV gravity z n-12 proof Laurent twelve Belayneh Cachazo Leon six points z^-6 power 2024 all amplitudes","BCFW falloff all good helicity shifts gravity Einstein tree z^-2 same helicity proof Arkani Hamed Kaplan"]}
~~~

### 18 · 2026-12-31T06:29:11.129Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2401.06114","pattern":"12"}
~~~

### 19 · 2026-12-31T06:30:17.238Z · Manuscript input

[6228_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Statement and pole conventions
Take six complex null momenta in four dimensions, with helicities $---+++$. Write $p_i=\lambda_i\tilde\lambda_i$ and use $s_S=\det\sum_{i\in S}p_i$ up to a common sign. Work on generic kinematics, extending rational identities from dense open sets. A good shift $[i,j\rangle$ adds $z\lambda_i$ to $\lambda_j$ and subtracts $z\tilde\lambda_j$ from $\tilde\lambda_i$. Use both orders for equal helicities and $i^-,j^+$ for opposite helicities. The two bounds used here are $O(z^{-2})$ for good shifts and $O(z^{-6})$ for the negative triple square shift and positive triple angle shift. The latter power is exactly $6+3-(6-3)$.
~~~

~~~text
## 2. The only possible three-against-three data
On a cut separating two triples write $R$ for the cut coefficient. Multiply by the three internal pair invariants on each side,
~~~

~~~text
## 3. Kernel on two disjoint pairs of the same chirality
We now show that the map to $C$ is injective. Let $M$ be in its kernel, so all generic three-particle residues vanish. The following equal-chirality argument works even before this last assumption.
~~~

~~~text
## 4. Opposite chiralities and the exceptional branch
Keep the kernel assumption. Merge an angle pair into $P$ and a square pair into $Q$. The uncut legs are $a,b$. For a good shift $[a,b\rangle$ (interchange spectator names if necessary), the double coefficient has decay $O(z^{-2})$. Only the two four-point channels $(P+a)^2$ and $(P+b)^2$ can move, each with at most a simple pole. The first has **no pole at its moving root**.
~~~

~~~text
## 5. Descending to single cuts and the amplitude
On a single angle cut merge the pair into $P$ and shift two of the four spectators by a good $[a,b\rangle$ shift. Remaining propagators are the pairs of the effective five legs. All spectator-pair poles have zero residues by the double-cut result. At a generic moving spectator-pair root no other effective propagator vanishes, since the five merged momenta are generic. Of the channels joining a spectator to $P$, only $P+a$ and $P+b$ can move. At the moving root $[Pa]=0$ the free split of the $P$ squares prevents any extra collinear denominators. The other three spectators give a generic three-body decomposition of the opposite null momentum. Thus exactly the regularity argument of §4 removes this root. At most one simple pole remains, and the two-line bound kills the coefficient. For a square cut use the other moving root $\langle Pb\rangle=0$ instead. Thus all single cuts vanish.
~~~

### 20 · 2026-12-31T06:31:00.348Z · Remote command

~~~text
python3 pack.py 6228
~~~

Output

~~~text
6228 problems/high-energy/PC-006228-six-graviton-shift-uniqueness partial result 2026-12-31T06:30:58Z
~~~
