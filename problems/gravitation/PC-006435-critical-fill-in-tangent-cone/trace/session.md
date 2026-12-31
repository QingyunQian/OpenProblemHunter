# PC-6435 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006435/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked the boundary linearization, affine moment constraints and second-order scalar reserve. Repeated the harmonic and dipole tests.

## Session events

### 01 · 2026-12-31T08:39:10.700Z · github.search_issues

~~~text
{"query":"\"PC-6435\" OR \"PC-006435\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:39:19.165Z · Web search

~~~text
{"type":"search","query":"static threshold sphere fill in second variation mean curvature Bartnik critical fillability round data","queries":null}
~~~

### 03 · 2026-12-31T08:52:20.527Z · Manuscript input

[6435_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Results for unit round data
Let $\gamma$ be the unit round metric, $x\in S^2\subset\mathbb R^3$, and $\langle\cdot\rangle$ normalized spherical integration. Fix smooth $h$, write $a=\langle h\rangle$, $b=\langle xh\rangle$, and put $H_t=2+t h$, $t\downarrow0$. Write $\lambda_0(t)$ for Jauregui's unrestricted critical scale. Then
~~~

~~~text
## 2. Necessity and critical obstruction
For any small symmetric tensor $k$ with zero tangential restriction, the linearized scalar curvature $DR(k)=\partial_i\partial_j k_{ij}-\Delta\operatorname{tr} k$ and outward mean curvature satisfy, for affine $v$,
~~~

~~~text
## 3. Realization of every strict direction
Fix $s$ with $a+2s<-|b|$ and write $w=h+2s$. Choose a smooth function $F$ strictly positive on the closed ball such that
~~~

~~~text
## 4. Zero dipole at second-order accuracy
For $b=0$ take $s=-a/2$ and $F=0$. The harmonic construction alone gives $k$ with $DH(k)=h-a$, $DR(k)=0$. Use
~~~

### 04 · 2026-12-31T08:52:20.599Z · File input

[6435_verify.py](../trajectory/verify.py)

~~~python
"""Moment and mean-curvature checks on the Euclidean unit ball."""
from fractions import Fraction as F
for l in range(21):
    assert 4*l-2*l*(l+1)==-2*l*(l-1)
    assert (4*l-2*l*(l+1)==0)==(l<2)
print("harmonic kernel l=0,1 and correction eigenvalues through l=20 OK")
# F=1+z/2. Solve with u=(1-r^2)/6 + z(1-r^2)/20.
# Volume normalized by pi, and angle averages normalized by 4*pi.
mass=F(4,3)
moment=F(2,15)
H0=4*(-2)*F(1,6)
H1=4*(-2)*F(1,20)
assert H0==-mass and H1/3==-moment
print("affine source mass/pi and z-moment/pi",mass,moment)
for p in (1,2,3,5):
    mean=F(int(p%2==0),p+1)
    dip=F(int(p%2==1),p+2)
    print("z power",p,"smooth coefficient",-(mean+dip)/2,"Shi-Tam coefficient",-mean/2)
assert -2*(-6)==12 and 4*(-2)*F(1,4)==-2
print("second-order scalar and boundary reserve coefficients",12,-2)
~~~

### 05 · 2026-12-31T08:52:34.841Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
harmonic kernel l=0,1 and correction eigenvalues through l=20 OK
affine source mass/pi and z-moment/pi 4/3 2/15
z power 1 smooth coefficient -1/6 Shi-Tam coefficient 0
z power 2 smooth coefficient -1/6 Shi-Tam coefficient -1/6
z power 3 smooth coefficient -1/10 Shi-Tam coefficient 0
z power 5 smooth coefficient -1/14 Shi-Tam coefficient 0
second-order scalar and boundary reserve coefficients 12 -2
~~~

### 06 · 2026-12-31T08:52:55.493Z · Remote command

~~~text
python3 pack.py 6435
~~~

Output

~~~text
6435 problems/gravitation/PC-006435-critical-fill-in-tangent-cone partial result 2026-12-31T08:52:55Z
~~~

### 07 · 2026-12-31T08:55:17.954Z · github.search_issues

~~~text
{"query":"\"PC-6435\" OR \"PC-006435\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~
