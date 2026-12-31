# PC-14927 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014927/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

The two-copy and neutral-sector paths, the controller gap and the scope of the precision-oracle result were checked. The classification of prescribed interacting actions remains open.

## Session events

### 01 · 2026-12-31T06:09:22.268Z · Web search

~~~text
{"type":"search","query":"anyon proliferation transitions anyon condensation SymTFT universality classes first order doubled Fibonacci 2026 Chern-Simons matter critical endpoints","queries":null}
~~~

### 02 · 2026-12-31T06:09:29.262Z · github.search_issues

~~~text
{"query":"\"PC-14927\" OR \"PC-014927\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 03 · 2026-12-31T06:15:51.412Z · Manuscript input

[14927_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. A negative answer with the input specified
A pair $(\mathcal T,A)$ plus the symmetry-boundary construction does **not** assign a transition order, a critical theory or exponents. In fact fixing the matter representations, both microscopic endpoint Hamiltonians, the number of tuning parameters and the polynomial degree of the interpolation still leaves a choice between one continuous transition and a split transition. I give the example and its entire decision diagram. I then give a separate exact first-order construction, including a nontannakian example. Finally I consider specifying the action by numerical access to the couplings.
~~~

~~~text
## 2. Same fields, same endpoints, different number of transitions
Take two toric codes, with electric charges $e_1,e_2$. Put
~~~

~~~text
## 3. Even the direct continuous fixed point is not selected
One can keep a neutral boundary scalar in the field list in both versions. For a precise example use a decoupled ordinary transverse-field Ising copy, with parameter $u$ increasing towards order. Let $s_c$ be the charged simultaneous crossing and $v_c$ the critical parameter for the neutral copy. Take an interval in the disordered side near $v_c$. In one action choose
~~~

~~~text
## 4. Exact first-order paths
The following local construction works whenever the two boundary endpoints admit positive frustration-free local terms after matching the microscopic Hilbert spaces by trivial ancillas. Keep any common positive constraints in $H_{\rm com}$. Write the remaining endpoint terms as $h_{j,0}, h_{j,1}$, padding by zeros. Group terms on bounded supports and choose a nearby controller site $j$ per group on a connected lattice. At the symmetry boundary put neutral two-state variables $z_j=\pm1$ commuting with the matter. Define
~~~

~~~text
## 5. What if the boundary action is supplied numerically?
There is a further distinction between a symbolic criterion and a uniform algorithm. Suppose every real coefficient of the polynomial boundary path is supplied by an algorithm returning rational approximations within $2^{-m}$ on input $m$. No algorithm can always decide the requested dichotomy, even on the charged family of §2. For a machine $P$ on a fixed input take
~~~

### 04 · 2026-12-31T06:15:51.534Z · File input

[14927_verify.py](../trajectory/verify.py)

~~~python
"""Finite exact checks, no estimation of a critical point."""
from fractions import Fraction as F
from itertools import product


def f(x,d):
    return x + d*x*(1-x)


def paths():
    count = 0
    for den in range(2,30):
        for num in range(1,den):
            s = F(num,den)
            for k in range(11):
                d = F(k,20)
                assert f(0,d)==0 and f(1,d)==1
                assert 1+d*(1-2*s)>=F(1,2)
                # Parametrize a crossing by its earlier time s.
                c = f(s,d)
                assert c-s == d*s*(1-s) and c<1
                assert (c>s) == (k>0)
                count+=1
    print('Exact path checks',count)


def controller():
    n = 3
    edges = [(n*i+j,n*((i+1)%n)+j) for i,j in product(range(n),repeat=2)]
    edges += [(n*i+j,n*i+(j+1)%n) for i,j in product(range(n),repeat=2)]
    for t in (F(-2,3),F(0),F(1,5)):
        sat = 0
        for spins in product([-1,1],repeat=n*n):
            walls = sum(spins[i]!=spins[j] for i,j in edges)
            energy = F(3,7)*walls - t*sum(spins)
            assert energy >= -n*n*abs(t)
            if len(set(spins))>1:
                assert energy >= -n*n*abs(t)+F(3,7)
            sat += energy == -n*n*abs(t)
        assert sat==1+(t==0)
        print('Bias',t,'saturating controllers',sat)


def rank(rows):
    basis={}
    for a in rows:
        while a:
            k=a.bit_length()
            if k not in basis:
                basis[k]=a
                break
            a ^= basis[k]
    return len(basis)


def endpoints(L):
    def e(x,y,d):
        return 1<<(2*((x%L)*L+(y%L))+d)
    sites = list(product(range(L),repeat=2))
    star = [e(x,y,0)^e(x-1,y,0)^e(x,y,1)^e(x,y-1,1) for x,y in sites]
    face = [e(x,y,0)^e(x,y+1,0)^e(x,y,1)^e(x+1,y,1) for x,y in sites]
    assert all(bin(a&b).count("1")%2==0 for a in star for b in face)
    zfix = [1<<j for j in range(2*L*L)]
    r0=rank(star)+rank(face)
    r1=rank(face+zfix)
    assert 2*L*L-r0==2 and r1==2*L*L
    print('L',L,'two-layer torus ground dimensions',2**(2*r1-2*r0),2**(r1-r0),1)


paths()
controller()
for L in (3,4,7): endpoints(L)
print('PASS')
~~~

### 05 · 2026-12-31T06:15:58.652Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
Exact path checks 4466
Bias -2/3 saturating controllers 1
Bias 0 saturating controllers 2
Bias 1/5 saturating controllers 1
L 3 two-layer torus ground dimensions 16 4 1
L 4 two-layer torus ground dimensions 16 4 1
L 7 two-layer torus ground dimensions 16 4 1
PASS
~~~

### 06 · 2026-12-31T06:16:24.023Z · Remote command

~~~text
python3 pack.py 14927
~~~

Output

~~~text
14927 problems/condensed-matter/PC-014927-boundary-path-nonuniqueness partial result 2026-12-31T06:16:22Z
~~~
