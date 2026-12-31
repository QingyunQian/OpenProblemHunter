# PC-91585 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15763) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked the size-biased coupling, mixed fourth moment, invariant variance bounds and the downward rounding of every positive mass. Repeated 500 integer steps and the rational bootstrap tests.

## Session events

### 01 · 2026-12-31T08:55:14.891Z · github.search_issues

~~~text
{"query":"\"PC-91585\" OR \"PC-091585\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:57:42.165Z · github.search_issues

~~~text
{"query":"\"PC-91585\" OR \"PC-091585\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 03 · 2026-12-31T08:57:50.064Z · Web search

~~~text
{"type":"search","query":"hierarchical Lorentz mirror model two-dimensional conductance one twelfth 2026","queries":null}
~~~

### 04 · 2026-12-31T08:59:39.996Z · Manuscript input

[91585_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Strategy
Let $m=\mathbb E C_n$, $v=\operatorname{Var}C_n$, and $W=\mathbb E(C_n-m)^4$. Use primes for the next step. The large-mean argument of Lefevere and Madrid needs $m\to\infty$. To establish this for the marginal recursion, I show that once $m>44$, the ratio $v/m$ enters the invariant interval $[0,0.85]$ in at most three steps and the mean then grows by a uniformly positive amount. An integer lower comparison proves entry even for $A=2$.
~~~

~~~text
## 2. Finite-generation bounds
Use the Lefevere–Madrid size-bias coupling $C_n\le C_n^s\le C_n+2$, where $\mathbb E C_n g(C_n)=m\mathbb E g(C_n^s)$. Here are details of why it applies. It holds initially and carries over to the independent two-copy pools by size biasing one uniform summand. The size-biased output can be sampled by reweighting the input pools by $LR/(S-1)$, marking a crossing and matching the remaining $L-1,R-1$ endpoints uniformly. The reweighted pools are a mixture over $0<t<1$ of independent size-biased pools tilted by the decreasing factor $t^{L-1}$ or $t^{R-1}$, since $\int_0^1 t^{S-2}dt=1/(S-1)$ on their positive support. By common quantiles each tilted pool is at most the corresponding original pool plus two. Add one endpoint on each side of an original matching, then delete same-side pairs until the two remaining sizes for the marked experiment are reached. A uniform insertion chooses the first new endpoint's partner uniformly. If that partner is old, its former partner is matched to the other new endpoint. This is uniform by the unique reverse deletion. Adding opposite colors gains at most one crossing. Deleting a same-color pair and reconnecting its former partners preserves uniformity and never increases crossings. The marked crossing gains one more. This proves the upper stochastic domination, and ordinary size bias gives the lower one. Common quantiles give the sandwich.
~~~

~~~text
## 3. An invariant region
Suppose $m\ge40$ and $v\le xm$, with $0.85\le x\le2$. Exact division gives
~~~

~~~text
## 4. Certified entry
The matching output is stochastically increasing under insertion of two endpoints of one color, by reversing the same-color deletion in §2. The recursion preserves stochastic order on even counts. Start a lower process at 2, storing the distribution of *half* the count on indices $0,\ldots,32$ in integer units of $1/U$, $U=2^{40}$. Given stored masses $p_i$ (summing to $U$), put $a_j=\sum_{i+l=j}p_i p_l$. For pool sizes $2i,2j$, the probability of $2k$ crossings is
~~~

~~~text
## 5. The limiting coefficient
As $m\to\infty$, the same estimates with $x=2$ and the actual $m$ in the denominators give $e=O(m^{-1/2})$, $\mathbb E T^2=O(1)$. Also $L/m,R/m\to2$ in probability by $v\le2m$. The conditional variance formula then gives $w/m\to1/2$ in probability and in mean by $w\le S/8+1/2$ and bounded second moments of $S/m$. Hence $m'=m+O(1)$ and
~~~

### 05 · 2026-12-31T08:59:40.055Z · File input

[91585_verify.py](../trajectory/verify.py)

~~~python
"""Integer lower comparison and rational invariant-region checks."""
from fractions import Fraction as F
from math import factorial as fac
U=2**40
H=32

def kernel(i,j):
    common=fac(2*i)*fac(2*j)*fac(i+j)
    bottom=fac(2*(i+j))
    row=[]
    total=F(0)
    for k in range(min(i,j)+1):
        p=F(common*4**k,bottom*fac(2*k)*fac(i-k)*fac(j-k))
        total+=p
        if 1<=k<=H:row.append((k,(U*p.numerator)//p.denominator))
    assert total==1
    return row

table=[(i,j,1+(i!=j),kernel(i,j)) for i in range(1,2*H+1) for j in range(1,i+1)]
p=[0]*(H+1)
p[1]=U
for g in range(1,501):
    a=[0]*(2*H+1)
    for i,x in enumerate(p):
        for j,y in enumerate(p):a[i+j]+=x*y
    assert sum(a)==U**2
    v=[0]*(H+1)
    for i,j,s,row in table:
        r=a[i]*a[j]*s
        if r:
            for k,z in row:v[k]+=r*z
    p=[u//U**4 for u in v]
    p[0]=U-sum(p)
    assert min(p)>=0 and sum(p)==U
    if g%100==0:
        m=F(sum(2*i*x for i,x in enumerate(p)),U)
        print("generation",g,"lower mean",m)
assert 44<m<45

t=sum(F(12**j,fac(j)) for j in range(41))
assert 81*F(160,159)**2/t<F(".001")
assert 81**2/t+F(1,79)**2<F(".05")
assert F(63,10)**2<40
for x,lo,y in [("2","-.32","1.25"),("1.25","-.11",".95"),(".95","-.02",".85"),(".85",".009",".85")]:
    x,lo,y=map(F,(x,lo,y))
    assert x*(6*x+F(".2"))<=(F("2.5")*x)**2
    a=10*x/(F("3.975")**2*F("6.3"))+(24*x+F(".8")+4*x*x)/(F("3.975")**2*79)+F(".001")
    b=(24*x+F(".8")+36*x*x)/F("1.975")**2+F(".05")
    d=(1-x-F(".007")-a)/4
    up=(F(1,2)+F(1,80)+x/4+a/2+b/640)/(1+min(0,d/40))
    assert d>lo and up<y
    print("x",x,"increment >",lo,"new ratio <",y)
~~~

### 06 · 2026-12-31T08:59:49.929Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
generation 100 lower mean 5939178916619/549755813888
generation 200 lower mean 10582867573423/549755813888
generation 300 lower mean 15203136898513/549755813888
generation 400 lower mean 9906435902157/274877906944
generation 500 lower mean 6085831630507/137438953472
x 2 increment > -8/25 new ratio < 5/4
x 5/4 increment > -11/100 new ratio < 19/20
x 19/20 increment > -1/50 new ratio < 17/20
x 17/20 increment > 9/1000 new ratio < 17/20
~~~

### 07 · 2026-12-31T09:00:28.467Z · Remote command

~~~text
python3 pack.py 91585
~~~

Output

~~~text
91585 problems/statistical/PC-091585-hierarchical-mirror-conductance full solution 2026-12-31T09:00:25Z
~~~
