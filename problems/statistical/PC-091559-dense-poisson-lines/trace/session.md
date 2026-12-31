# PC-91559 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15706) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked the polynomial starting scale, both perturbations, tangent strips and dyadic crossings. Repeated all exponent tests and specified the half-open square convention in the final text.

## Session events

### 01 · 2026-12-31T08:55:13.761Z · github.search_issues

~~~text
{"query":"\"PC-91559\" OR \"PC-091559\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T09:03:59.792Z · github.search_issues

~~~text
{"query":"\"PC-91559\" OR \"PC-091559\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 03 · 2026-12-31T09:04:08.267Z · Web search

~~~text
{"type":"search","query":"Poisson lines Cox boolean model threshold disk dense lines critical density percolation convergence 2026","queries":null}
~~~

### 04 · 2026-12-31T09:05:45.497Z · File input

[91559_verify.py](../trajectory/verify.py)

~~~python
"""Rational checks for the continuum annulus induction."""
from fractions import Fraction as F
def g(k):return F(6)-F(k,200) if k<=1173 else F(0)
drop=max(g(i)-g(i+1) for i in range(1175))
assert drop==F(27,200)
cost=-3+21*drop
assert cost==F(-33,200) and 1+8*cost<0
assert 21*(4-6)<-5*6
assert 2*F(1,10)<F(5,20)
gap=[]
for s in range(1174):
    u=g(s)
    def f(k):return max(-2,-4+F(k,200),-u)
    bound=20*f(0)+f(s)
    assert bound==-20*min(2,u)-min(2,u-2)
    gap.append(-5*u-bound)
assert min(gap)==F(4,25)
print('max one-line drop',drop)
print('shared-line exponent in R',cost,'in mu at base',1+8*cost)
print('prescribed-line counts verified',len(gap),'minimum spare exponent',min(gap))
print('vacant induction exponent',21*(4-6),'dyadic boundary exponent',4-6)
~~~

### 05 · 2026-12-31T09:05:54.889Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
max one-line drop 27/200
shared-line exponent in R -33/200 in mu at base -8/25
prescribed-line counts verified 1174 minimum spare exponent 4/25
vacant induction exponent -42 dyadic boundary exponent -2
~~~

### 06 · 2026-12-31T09:06:47.372Z · github.search_issues

~~~text
{"query":"\"PC-91559\" OR \"PC-091559\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 07 · 2026-12-31T09:06:53.401Z · Manuscript input

[91559_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. A growing-window comparison
Fix $\rho>0$ different from $\rho_c$, and put $\lambda=\rho/\mu$. The two cases use the same scale sequence
~~~

~~~text
## 2. Crossing geometry and the supercritical side
I give the induction explicitly, adapting the two methods of Hirsch and Jahnel. Write $R=R_n$, $M=R^4$. Around a proposed large crossing center put 21 concentric circles at equally spaced radii from $2MR$ to $7MR$. On each circle place a uniform net with arc spacing between $R/4$ and $R/2$. A large crossing forces a small crossing at a net point on each circle. Indeed it comes within $R/2$ of the net point and subsequently gets farther than $8R$. Pick any such tuple. The 21 observation disks of radius $9R$ have pairwise separation of order at least $MR$, and each circle has $O(M)$ candidates.
~~~

~~~text
## 3. The subcritical side
Here deletion would go in the wrong direction. Let $F_n(s)$ be the supremum of the occupied crossing probability over centers and at most $s$ prescribed extra lines. Set
~~~

~~~text
## 4. From annuli to the threshold
In the subcritical case, an unbounded occupied component meeting a fixed bounded ball would force crossings at every sufficiently large scale about the origin. Their probabilities tend to zero. Exhaustion rules out percolation.
~~~

### 08 · 2026-12-31T09:07:06.070Z · Remote command

~~~text
python3 pack.py 91559
~~~

Output

~~~text
91559 problems/statistical/PC-091559-dense-poisson-lines full solution 2026-12-31T09:07:04Z
~~~
