# PC-5661 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005661/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

The cross-check focused on the exceptional invariant, the spin rule for an internal twist and the minority prefactor in the energy inequality. The final manuscript adds the circle-limit conventions and the action on scaling states.

## Session events

### 01 · 2026-12-31T05:42:35.339Z · github.search_issues

~~~text
{"query":"\"PC-5661\" OR \"PC-005661\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T05:42:47.887Z · Web search

~~~text
{"type":"search","query":"site:arxiv.org why emergibility hypothesis sufficient lattice symmetry action qubit Zou He Wang anomalies SPT-LSM 2510.06555","queries":null}
~~~

### 03 · 2026-12-31T05:42:48.678Z · Web search

~~~text
{"type":"search","query":"site:arxiv.org Ruelle Verhoeven E8 minimal model no symmetry anomalous spin 1/4 Lin Shao","queries":null}
~~~

### 04 · 2026-12-31T05:43:23.153Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/hep-th/9803129","pattern":"E8"}
~~~

### 05 · 2026-12-31T05:43:25.410Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2101.07805","pattern":"emergibility"}
~~~

### 06 · 2026-12-31T05:43:26.306Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/1904.04833","pattern":"selection rule"}
~~~

### 07 · 2026-12-31T05:43:26.827Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/1708.05186","pattern":"filling"}
~~~

### 08 · 2026-12-31T05:44:51.520Z · Manuscript input

[5661_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. The microscopic and continuum data
Fix a one-dimensional chain with one two-state site per primitive cell. The internal symmetry is $U(1)$ acting by $\operatorname{diag}(1,e^{i\theta})$, and the spatial symmetry is translation by one site. No antiunitary symmetry is imposed. This direct product acts faithfully on local operators, as can be seen on all translates of $|1\rangle\langle0|$. Write $n_j=|1\rangle\langle1|_j$. The microscopic symmetry action carries zero anomaly. In particular $\sum_j n_j$ has a unique symmetric trivial product ground state with a uniform gap. The representation is linear and we do not impose a fractional filling.
~~~

~~~text
## 2. Circle data required of a realization
We use the ordinary meaning of the full infrared limit with the stated symmetry action. In a periodic box of length $L$ the finite scaling-energy spectrum, including the symmetry action, has to give the target circle theory. Lengths can be restricted to compatible periodic sizes. One can take multiples of any finite period needed for a translation action. The claim uses the usual untwisted circle scaling limit, without discarding degenerate vacua, low lying charge sectors or momenta at the edge of the Brillouin zone. Only the following consequences are needed.
~~~

~~~text
## 3. A twist estimate uniform up to saturation
Consider any translation-invariant local Hamiltonian with the specified symmetry. Write it as a sum of terms $h_X$ on bounded intervals of the ring with uniformly bounded strength and bounded number per site. Group averaging permits each term to commute with the charge on its support. Let $\Omega$ be a unique ground state, an eigenstate of charge $Q$ and translation $T$ with $T n_jT^{-1}=n_{j+1}$. Introduce
~~~

~~~text
## 4. Contradiction for every possible sequence of fillings
For any sizes with $0<Q<L$, diagonalize in the momentum sector of $U\Omega$. By the variational principle there is an eigenstate in it with excess at most the right side of (1), hence at most $C/L$. Its relative momentum is $-2\pi Q/L$. Section 2 forces $\min(Q,L-Q)/L\to0$ along any infinite sequence of such sizes. Substituting back into (1) gives an **orthogonal** excitation at $o(1/L)$, violating the first gap bound. Thus for all sufficiently large compatible sizes the ground state must have $Q=0$ or $Q=L$.
~~~

### 09 · 2026-12-31T05:44:51.592Z · File input

[5661_verify.py](../trajectory/verify.py)

~~~python
"""Exact arithmetic for the exceptional invariant and twist identities."""
from fractions import Fraction as F
from itertools import product


def h(r, s):
    return F((30*r - 29*s)**2-1, 3480)


def spectrum():
    blocks = ((1, 11, 19, 29), (7, 13, 17, 23))
    weights = [(h(r, s), h(r, t)) for r in range(1, 29, 2)
               for block in blocks for s, t in product(block, repeat=2)]
    assert len(weights) == len(set(weights)) == 448
    assert weights.count((0, 0)) == 1
    assert all((a-b).denominator == 1 for a,b in weights)
    assert 1 - F(6, 29*30) == F(144, 145)
    residues = {((30*r-29*s)**2-1) % 1740
                for r in range(1, 29) for s in range(1, 30)}
    assert not any((x-870) % 1740 in residues for x in residues)
    print('Virasoro pairs:', len(weights), 'least positive dimension:',
          min(a+b for a,b in weights if a+b))
    print('Order-two anomalous spin possibilities: 0')


def twists():
    count = 0
    for L in range(3, 13):
        for bits in product(range(2), repeat=L):
            q = sum(bits)
            x = sum(i*b for i,b in enumerate(bits))
            y = sum(i*bits[(i+1) % L] for i in range(L))
            assert (y-x+q) % L == 0
            for k in range(2, min(L, 5)+1):
                local = [sum(bits[(j+i) % L] for i in range(k))
                         for j in range(L)]
                mixed = sum(0 < u < k for u in local)
                assert mixed <= k*min(q, L-q)
                # Check unwrapping even for interactions across the seam.
                for j in range(L):
                    dx = sum(((j+i) % L-i)*bits[(j+i) % L] for i in range(k))
                    assert (dx-j*local[j]) % L == 0
            count += 1
    print('Periodic words checked:', count)
    print('PASS')


if __name__ == '__main__':
    spectrum()
    twists()
~~~

### 10 · 2026-12-31T05:44:59.446Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
Virasoro pairs: 448 least positive dimension: 4/145
Order-two anomalous spin possibilities: 0
Periodic words checked: 8184
PASS
~~~

### 11 · 2026-12-31T05:45:25.028Z · Remote command

~~~text
python3 pack.py 5661
~~~

Output

~~~text
5661 problems/condensed-matter/PC-005661-unit-cell-charge-obstruction full solution 2026-12-31T05:45:23Z
~~~
