# PC-870 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-000870/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Compared the deterministic battery convention, the existing Werner–Holevo bounds and the separately priced resource model. Reviewed the thermal block allocation and the endpoint distinction, then repeated the slot and error checks.

## Session events

### 01 · 2026-12-31T07:10:18.489Z · github.search_issues

~~~text
{"query":"\"PC-870\" OR \"PC-000870\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T07:12:28.825Z · Web search

~~~text
{"type":"search","query":null,"queries":["thermodynamics cost exact battery covariant channels dilation diamond simulation theorem energy thermal baths","site:arxiv.org 'Gibbs-preserving' cost Alexander channel Kraus free energy"]}
~~~

### 03 · 2026-12-31T07:18:18.649Z · Manuscript input

[870_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Model and the two formulas
Let $S$ be the input and $D$ the output. Write $Z_U=\operatorname{tr}e^{-\beta H_U}$ and $\tau_U=e^{-\beta H_U}/Z_U$. Use finite thermal operations, with no fixed upper bound on bath dimension. A degenerate battery starts uniformly mixed on a rank $r$ subspace and ends uniformly mixed on a rank $s$ subspace, exactly decoupled from the channel output and reference. Work invested is $\beta^{-1}\log(s/r)$. Discarding systems is free. Use full diamond distance for the channel, and use time-covariant targets for nontrivial Hamiltonians. This follows the exact battery option in [2]. In particular a flat information battery cannot supply arbitrary energy to the lowest-energy state of a finite Gibbs bath. Separately priced resource states as in [1] are a different convention at zero error.
~~~

~~~text
## 2. Proof at arbitrary error
The minimal environment of a covariant Stinespring isometry for $\Xi$ has exactly $r_t(J)$ levels at energy $t$. Indeed diagonalize positive blocks to obtain Kraus operators and attach an orthogonal record at energy $t$ for each. This intertwines total energy. Conversely expanding any intertwining isometry in an environment energy basis gives such Kraus operators and hence the rank lower bound.
~~~

~~~text
## 3. Turning an average load into a deterministic battery
The lower bound in (3) follows from (2) by using a weighted average of the loads. The difficult direction is that no extra work is needed to meet every energy constraint at positive tolerance.
~~~

~~~text
## 4. A closed small-error estimate for extreme channels
Suppose $\Phi$ has minimal covariant Kraus operators $K_i$ of system energy gains $\omega_i$, so $H_DK_i-K_iH_S=\omega_i K_i$. Assume the products $K_i^\dagger K_j$ are linearly independent, the usual extremality condition. Choose the $K_i$ orthogonal in Hilbert–Schmidt norm by diagonalizing Choi blocks. Define
~~~

~~~text
## 5. Exact endpoints and the question of constant overhead
For equal systems with an extreme covariant target, zero error forces $Y=0$ and the stacked $L$ to be isometric. Every input auxiliary energy $a$ needs an output slot at $a-\omega_i$ for every $i$. In a finite physical bath with a degenerate battery the input and output auxiliary energy supports coincide. Taking the minimum or maximum input energy rules out any nonzero gain. Thus exact work in this model is infinite if any $\omega_i\ne0$. If all are zero, the same rank argument and a degenerate Stinespring battery give exactly $\beta^{-1}\log(\operatorname{Kraus\,rank}\Phi)$.
~~~

### 04 · 2026-12-31T07:18:18.717Z · File input

[870_verify.py](../trajectory/verify.py)

~~~python
"""Finite deterministic battery packing. Set beta E = log 2."""
from fractions import Fraction as F

# Reset Kraus gains 0,-E, environment energies 0,+E.
# A bath slot t can receive a same-energy output and a shifted excitation.
K=[[[1,0],[0,0]],[[0,1],[0,0]]]
def gram(a,b):
    return [[sum(a[k][i]*b[k][j] for k in range(2))
             for j in range(2)] for i in range(2)]
assert [gram(a,b) for a in K for b in K]==[
    [[int(i==x and j==y) for j in range(2)] for i in range(2)]
    for x in range(2) for y in range(2)]
assert all(K[j][0][j]==1 for j in range(2))
print("4 independent Kraus products, Choi block ranks 1,1 PASS")

# Equal systems, omit the idle Gibbs spectator.
# Ancilla energies 0,...,N with n_t=2^t. Taper fraction down from 1
# to zero at the top. Check every output load, including the edge.
for b in (2,4,8,16,32):
    N=b*b*4
    r=2*b
    s=3*b+1
    k=[r*(1<<t)*min(b,N-t)//b for t in range(N+1)]
    fallback=F(0)
    for t in range(N+1):
        n=1<<t
        rem=r*n-k[t]
        assert rem>=0
        shift=k[t-1] if t else 0
        needed=rem+k[t]+shift
        assert needed<=s*n
        fallback+=F(rem,r*n*(N+1))
    assert k[-1]==0
    assert fallback==F(b+1,2*(N+1))
    assert F(s,r)==F(3,2)+F(1,2*b)
    print("slots",N+1,"hard ratio",F(s,r),"full diamond error at most",2*fallback)
print("finite energy constraints and fallback probabilities PASS")
~~~

### 05 · 2026-12-31T07:18:32.023Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
4 independent Kraus products, Choi block ranks 1,1 PASS
slots 17 hard ratio 7/4 full diamond error at most 3/17
slots 65 hard ratio 13/8 full diamond error at most 1/13
slots 257 hard ratio 25/16 full diamond error at most 9/257
slots 1025 hard ratio 49/32 full diamond error at most 17/1025
slots 4097 hard ratio 97/64 full diamond error at most 33/4097
finite energy constraints and fallback probabilities PASS
~~~

### 06 · 2026-12-31T07:19:25.333Z · Remote command

~~~text
python3 pack.py 870
~~~

Output

~~~text
870 problems/quantum-information/PC-000870-thermal-choi-rank full solution 2026-12-31T07:19:04Z
~~~
