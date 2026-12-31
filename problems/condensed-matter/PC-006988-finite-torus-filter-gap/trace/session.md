# PC-6988 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006988/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked exactly where the reference all-sector bound enters and the torus-periodic Gaussian tail estimate. Repeated the auxiliary fermion algebra and rational lower bounds. The verification does not certify the external uniform gap theorem.

## Session events

### 01 · 2026-12-31T08:30:40.441Z · github.search_issues

~~~text
{"query":"\"PC-6988\" OR \"PC-006988\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:30:46.570Z · Web search

~~~text
{"type":"search","query":"Bradlyn torus Laughlin gap screening arbitrary nonuniform magnetic field geometric length bound","queries":null}
~~~

### 03 · 2026-12-31T08:31:55.189Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://raw.githubusercontent.com/bbradlyn/hr-torus-proof/e163ab26976b204a88d4a016bae7fd61e828963a/papers/laughlin/main.pdf","pattern":"Theorem 1.2"}
~~~

### 04 · 2026-12-31T08:32:58.338Z · Manuscript input

[6988_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Reference and statement
Set the mean magnetic length to one and fix the interaction constant by unit planar two-particle energy. Use rectangular magnetic tori with zero twists as in [1], periods tending to infinity, flux $3N$, commensurate with the modulation. Write $f>0$ for the smooth periodic Aharonov–Casher envelope. In the convention $e^{-|z|^2/4}$ the field is $B=1-\Delta\log f$. This has mean one and need not be pointwise positive. Let $w=f^2$.
~~~

~~~text
## 2. The two finite-volume frames
Let $u_R,v_R$ be periodizations of magnetic translates of the normalized degree-zero and degree-one plane orbitals at $R$. Use measure $d\nu=d^2R/\pi$ over the torus. In the conventions of [1] the following are exact,
~~~

~~~text
## 3. Transfer of the all-sector gap
Adapt the loss construction [2] to these periodized frames. On the doubled fermionic Fock space set $E=(I-T^2)^{1/2}$ and $b(v)=a(Tv)+d(Ev)$, where $d$ acts on the auxiliary modes and all modes anticommute. The map $v\mapsto Tv\oplus Ev$ is an isometry. The reference operator $\widetilde H=H_0(b)$ satisfies the same squared inequality since the complementary modes are spectators. This is exactly where a gap just at filling one third would be inadequate.
~~~

~~~text
## 4. Field classes and the range of the test
For arbitrary periods take $g_-=\min w$, $g_+=\max w$, $\kappa=g_-^2$. Along $f=e^{s h}$, $s\ge0$, the asymptotic bound is positive at least for
~~~

### 05 · 2026-12-31T08:32:58.417Z · File input

[6988_verify.py](../trajectory/verify.py)

~~~python
"""Exact CAR dilation test and rational Fourier-tail budget."""
from fractions import Fraction as Q
from math import factorial


def add(target,key,value):
    target[key] = target.get(key,0) + value


def act(state,u,create):
    out = {}
    for word,a in state.items():
        for i,b in enumerate(u):
            if b and bool(word >> i & 1) != create:
                sign = (-1)**bin(word % (1<<i)).count("1")
                add(out,word^(1<<i),sign*a*b)
    return out


def H(state,pairs):
    out = {}
    for u,v in pairs:
        phi = act(act(state,u,False),v,False)
        for key,val in act(act(phi,v,True),u,True).items():
            add(out,key,val)
    return out


def test_dilation():
    # A complete graph of pair penalties in a rotated basis.
    t,r = [],[]
    for a in (10,13,22,41):
        t.append(Q(a*a-1,a*a+1))
        r.append(Q(2*a,a*a+1))
    assert all(x*x+y*y == 1 for x,y in zip(t,r))
    basis = [[Q((-1)**bin(i&j).count("1"),2) for j in range(4)] for i in range(4)]
    def pairs(weights):
        a = [[w*b[j%4] for j,w in enumerate(weights)] for b in basis]
        return [(a[i],a[j]) for i in range(4) for j in range(i)]
    count = 0
    for mask in range(1,17):
        psi = {k:Q((k+2*mask)**2 % 13 - 6) for k in range(16)}
        phi = H(psi,pairs(t+r))
        projected = H(psi,pairs(t))
        assert all(phi.get(i,0) == projected.get(i,0) for i in range(16))
        lhs = sum(a*a for i,a in phi.items() if i>=16)
        number = sum(a*a*bin(i>>4).count("1") for i,a in phi.items())
        derivative = 0
        for j in range(4):
            basis_j = [Q(i==4+j) for i in range(8)]
            derivative += sum(a*a for a in act(phi,basis_j,False).values())
        # Here sum of both marginal frame operators = 3I.
        energy = sum(psi[i]*a for i,a in projected.items())
        assert 0 < lhs <= number == derivative <= 6*max(r)**2*energy
        assert energy <= sum(a*a for a in phi.values())
        count += 1
    print("Exact system/environment CAR checks:",count)


def bounds():
    # e^8 > 2900. For |j| >=1 use j^2 >= |j| in each independent sum.
    assert sum(Q(8**k,factorial(k)) for k in range(24)) > 2900
    def tail(a):
        return (1+Q(2,a-1))**2-1
    u,v = tail(2900**2), tail(2900)
    d = 2*u/(1+u)
    lower = (1-v)/(1+u)**2*(Q(1,25)-8*d)
    assert lower > Q(39,1000)
    print("Square-cell bound exceeds 39/1000:",lower)
    # Multiplicative factor altering the primitive period.
    ep = Q(1,100000)
    upper = (1+u)*(1+ep)
    d = 1-(1-u)*(1-ep)/upper
    lower = (1-v)*(1-ep)**2/upper**2*(Q(1,25)-8*d)
    assert lower > Q(39,1000)
    print("Primitive-cell variant exceeds 39/1000:",lower)


if __name__ == "__main__":
    test_dilation()
    bounds()
    print("PASS")
~~~

### 06 · 2026-12-31T08:33:09.937Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
Exact system/environment CAR checks: 16
Square-cell bound exceeds 39/1000: 353259121834016398913375529840690403888401/8845375890747101452361015437023038761500025
Primitive-cell variant exceeds 39/1000: 351842313449617660712809606121576400079021324067400428001/8845641254677445478004607450295906444785218652238769000025
PASS
~~~

### 07 · 2026-12-31T08:33:31.522Z · Remote command

~~~text
python3 pack.py 6988
~~~

Output

~~~text
6988 problems/condensed-matter/PC-006988-finite-torus-filter-gap partial result 2026-12-31T08:33:30Z
~~~
