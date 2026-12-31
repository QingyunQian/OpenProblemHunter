# PC-91554 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/14058) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

The proposers' review note contains the rank-twelve cut bound and exact exchange rigidity. The proof adds a trace deficit, a determinant estimate by integration by parts, and an incompatible middle interval. Verified rational slack independently of any switching-rate constraint.

## Session events

### 01 · 2026-12-31T08:40:46.414Z · github.search_issues

~~~text
{"query":"\"PC-91554\" OR \"PC-091554\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:41:01.576Z · Web search

~~~text
{"type":"search","query":"opposite shifts speed limit three coherent quantum walk time lower bound nearest neighbor DelicateNorman translation optimal","queries":null}
~~~

### 03 · 2026-12-31T08:44:40.785Z · File input

[91554_verify.py](../trajectory/verify.py)

~~~python
"""Exact slack certificate for the analytic speed bound. No simulation."""
from fractions import Fraction as Q
import sympy as S
a,b,c,d,u,v,w=S.symbols('a b c d u v w')
x,y=S.Matrix([a,b]),S.Matrix([c,d])
H=S.Matrix([[u,v],[w,-u]])
def det(x,y): return x[0]*y[1]-x[1]*y[0]
assert S.expand(det(x,H*y)+det(H*x,y))==0
print("Traceless determinant identity OK")
pi=Q(22,7)   # strict upper bound
gap=Q(1,10**11)
eps=Q(3163,10**9)
rt2,rt10=Q(1415,1000),Q(3163,1000)
assert eps**2>gap and rt2**2>2 and rt10**2>10
assert 3*pi/2+gap < 5
h=Q(1,48)
assert h-h**3/6 > Q(1,50)
q=7*rt2+rt10
e=14+3*rt2
duh=rt10+2*rt2*50*(3*rt2+19)
assert q<14 and e<19 and duh<3300
print("Ratio, remainder, Duhamel constants <",14,19,3300)
theta=Q(11,1000)
assert (3300*eps)**2 < 2*(theta**2/2-theta**4/24)
eta=2*(h+theta)+gap
L=pi/2+2*h+gap
assert eta < Q(64,1000) and L < Q(162,100)
assert Q(253,1000)**2 > Q(64,1000)
upper=theta+(1+Q(64,1000))/2+Q(253,1000)*Q(162,100)
lower=1-theta**2/2
print("Incompatible amplitude bounds",upper,lower)
assert upper < Q(954,1000) < Q(999,1000) < lower
print("PASS for gap",gap)
~~~

### 04 · 2026-12-31T08:44:50.385Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
Traceless determinant identity OK
Ratio, remainder, Duhamel constants < 14 19 3300
Incompatible amplitude bounds 47643/50000 1999879/2000000
PASS for gap 1/100000000000
~~~

### 05 · 2026-12-31T08:46:07.936Z · Manuscript input

[91554_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## Result and strategy
In the normalization in the question I obtain
~~~

~~~text
## 1. The budget away from equality
Use the eight-cell ring with two orbitals at each site. Its Hamiltonian $\mathcal H$ has operator norm at most one by Fourier sampling. Let $J$ have sign $+$ on sites 0 through 3 and $-$ on the other four, and let
~~~

~~~text
## 2. A quantitative one-sided exchange estimate
Let $h=1/48$ and $t_*=\pi/2-h$. Up to $t_*$ put $a=(x_0)_A$, $q=(x_0)_B/a$. The real unit sphere speed bound gives $\operatorname{Re}a\ge\cos t$, and all cell derivatives have norm at most one almost everywhere. In particular $a$ never vanishes in this interval. I claim
~~~

~~~text
## 3. The incompatible middle arc
Write $\psi(t)$ for the state on the middle interval, resetting its start to zero. Its length in time is $L=T-2t_*<1.62$. Put $\eta=L+2\theta-\pi/2<0.064$. Here $x,y$ are orthogonal, and
~~~

### 06 · 2026-12-31T08:46:21.737Z · Remote command

~~~text
python3 pack.py 91554
~~~

Output

~~~text
91554 problems/quantum-physics/PC-091554-opposite-shift-explicit-gap partial result 2026-12-31T08:46:20Z
~~~

### 07 · 2026-12-31T08:47:44.890Z · github.search_issues

~~~text
{"query":"\"PC-91554\" OR \"PC-091554\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~
