# PC-7234 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007234/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

The checks distinguish a quotient by operational readings from a formal homology pairing. The fixed-support and norm-closed conventions are both discussed.

## Session events

### 01 · 2026-12-31T05:48:43.910Z · github.search_issues

~~~text
{"query":"\"PC-7234\" OR \"PC-007234\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T05:49:33.289Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2506.21773","pattern":"Theorem 8.1"}
~~~

### 03 · 2026-12-31T05:49:33.742Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2610.40596","pattern":"detector"}
~~~

### 04 · 2026-12-31T05:49:36.379Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/1412.2970","pattern":"Arveson"}
~~~

### 05 · 2026-12-31T05:49:36.883Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2112.13315","pattern":"unitarily equivalent"}
~~~

### 06 · 2026-12-31T05:50:20.096Z · Manuscript input

[7234_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Locality and the answer
There are two mathematically distinct readings of “a local operator converts one into the other.” The distinction matters even for one particle of energy exactly one.
~~~

~~~text
## 2. Define detectors without using a list of sectors
For the operational statement, the lattice is countable with finite-dimensional local spins and norm-continuous dynamics on each observable. Use the microscopic spin algebra $\mathcal A$, the norm closure of the finite matrix algebras on finite subsets. For an actual boundary use the microscopic system with its bulk, in half-space geometry. Take balls intersected with that geometry. This permits dressing operators into the material. The exterior of any ball is still a tensor complement. In the boundary case the hypothesis of no bulk fractional excitations is what permits interpreting the fractional excitations of this system as boundary charges. The argument needs no stand-alone tensor factorization of an effective surface Hilbert space.
~~~

~~~text
## 3. Construct a charge test at infinity
Fix a pure probe $\omega$ with cyclic vector $\xi$. Its closed left ideal $N=\{a:\omega(a^*a)=0\}$ has separable unit ball. Choose a dense sequence $a_j$ there and set
~~~

~~~text
## 4. A nonconstant test must respond to a pure charge
Suppose that a detector has the vacuum reading $c$ on all pure excitations. Fix any probe $\rho$ satisfying (1). The state space is compact metrizable in its weak-star topology. By Choquet decomposition $\rho$ is a barycenter of pure states. For each operator in (1) the nonnegative integrand vanishes almost everywhere. Use a countable norm-dense subset of that transfer class, possible by separability, to impose all tests on the same full-measure set. Almost every pure component therefore satisfies (1) and belongs to a positive-energy representation by §2.
~~~

~~~text
## 5. Comparison with the geometric readings
The comparison is at the level of the detector **algebra**. Products, linear combinations and bounded limits of elementary readings implement classical postprocessing. This qualification is essential even in the toric code, since a projector on vacuum charge is a sum of loops.
~~~

~~~text
## 6. Exact finite support changes the answer
Take the product chain $H=\sum_{j\in\mathbb Z}|1\rangle\langle1|_j$ with unique zero vacuum and gap one. In its vacuum Hilbert space write $|j\rangle$ for the single flip at site $j$. Let
~~~

### 07 · 2026-12-31T05:50:20.162Z · File input

[7234_verify.py](../trajectory/verify.py)

~~~python
"""Exact finite tests for the projections, energy probes and loop algebras."""
from fractions import Fraction as F
from itertools import product


def twirl():
    # A one-site interior, a three-state exterior.
    # Schmidt weights 1/5 and 4/5 (unnormalized amplitudes 1, 2).
    pairs = list(product(range(2), range(3)))
    for i,a in pairs:
        for j,b in pairs:
            def amp(u, v):
                return int(u == v)*(1+u)
            z = sum(F((-1)**(q*(i+j))*amp(i^p, a)*amp(j^p, b), 20)
                    for p,q in product(range(2), repeat=2))
            assert z == F(int(i==j and a==b and a<=1)*(1+a)**2, 10)
            assert min(10*z, 1) == int(i==j and a==b and a<=1)
    print('Depolarization and range projection: 36 entries verified')


def energy():
    # Detect the forbidden columns by matrix units of transfer E_i-E_j.
    energies = (0, 1, 1, 4, 9, 10)
    for m in range(11):
        for v in energies:
            assert any(w-v < -m for w in energies) == (v > m)
    for r in range(21):
        assert sum(F(3, 4**j) for j in range(1, r+1))+F(1, 4**r) == 1
    print('Bounded-energy faces and 21 one-particle tail cutoffs verified')


def strings():
    for layers in range(1, 5):
        labels = list(product(range(2), repeat=2*layers))
        def braid(x,y):
            return (-1)**sum(a*y[j^1] for j,a in enumerate(x))
        for x in labels:
            assert sum(braid(x,y) for y in labels) == len(labels)*int(not any(x))
        # Difference of two labels is their XOR, hence this checks orthogonality.
        print('Stack height', layers, 'orthogonal loop characters', len(labels))
    print('PASS')


if __name__ == '__main__':
    twirl()
    energy()
    strings()
~~~

### 08 · 2026-12-31T05:50:31.893Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
Depolarization and range projection: 36 entries verified
Bounded-energy faces and 21 one-particle tail cutoffs verified
Stack height 1 orthogonal loop characters 4
Stack height 2 orthogonal loop characters 16
Stack height 3 orthogonal loop characters 64
Stack height 4 orthogonal loop characters 256
PASS
~~~

### 09 · 2026-12-31T05:51:00.994Z · Remote command

~~~text
python3 pack.py 7234
~~~

Output

~~~text
7234 problems/condensed-matter/PC-007234-spectral-probes-at-infinity full solution 2026-12-31T05:50:59Z
~~~
