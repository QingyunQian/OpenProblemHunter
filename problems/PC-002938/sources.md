# Sources and verification for PC-2938

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Problem and scope

The [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2938) concerns phase equivalence at zero temperature with open boundaries and product padding. The proof addresses the original Section 3 embedding. It excludes comparisons satisfying the local constraint and periodic test in the proof under flows with the stated locality and transport properties. It gives no classification for the separate three-layer model or for all definitions of a bulk gap with unrestricted boundary dynamics.

## Public sources

* [Balasubramanian, Davydova and Lin, A passive self-correcting quantum memory in three dimensions](https://arxiv.org/pdf/2605.10943). Section 1, open question 5 poses the phase problem. Section 3.1, Figure 3, Eqs. (55)–(56), (59)–(72), Lemma 3.15, Theorem 3.16 and Section 3.4 provide the step geometry, incidence bounds, density and scale. The local covering estimate here uses those inputs.
* [Bachmann, Michalakis, Nachtergaele and Sims, Automorphic Equivalence within Gapped Phases of Quantum Lattice Systems](https://arxiv.org/abs/1102.0842) and [Nachtergaele, Sims and Young, Quasi-Locality Bounds for Quantum Lattice Systems I](https://arxiv.org/pdf/1810.02428), Sections 5–6, support the spectral flow and Lieb–Robinson estimates used for uniformly isolated finite-volume bands.
* [Moon and Ogata, Automorphic equivalence within gapped phases in the bulk](https://arxiv.org/abs/1906.05479) puts the distinction between finite-volume and bulk hypotheses in context. Its hypotheses are not asserted for an arbitrary path from the problem.
* [Haah, Commuting Pauli Hamiltonians as maps between free modules](https://arxiv.org/pdf/1204.1063), Definition 7 and Lemma 3.1 give the local topological order criterion and degree argument for the stabilizer examples. [Haah, An invariant of topologically ordered states under local unitary transformations](https://arxiv.org/abs/1407.2926) gives related local-unitary obstructions in two dimensions.

The specific increment is to exploit uniform porosity in the original BDL embedding, use a variational bound to find a clean test patch even with arbitrary comparison boundary terms, and transfer a bounded-time disentangler to a periodic system. A constant number of replacements of compressed observables then contradicts a nontrivial torus code. The argument needs neither translation symmetry of the path nor a comparison of the open-sample degeneracies.

## Public verification log

OpenAI Codex (GPT-6) assisted with the literature search, derivation, drafting and checks. The source geometry and the original branch of the construction were checked against the paper. The argument is analytic. Run `python3 verify.py` with Python 3.10 or newer for independent finite consistency checks.

The single-process remote CPU run used Python 3.12.3. The integer test at $\lambda=54\cdot 10^{23}$ passed $M^{25}<\lambda^{61}$, verifying the stated numerical exponent at that illustrative scale. For the cubic code the dimensions of the inner Pauli centralizer and of the span of locally generated checks supported inside agreed in each case.

| Inner side | Outer side | Centralizer dimension | Generated dimension |
|---:|---:|---:|---:|
| 1 | 3 | 0 | 0 |
| 2 | 4 | 2 | 2 |
| 3 | 5 | 16 | 16 |
| 4 | 6 | 54 | 54 |

A separate non-Abelian test enumerated the 1,296 patterns on four spokes meeting at an interior vertex for $S_3$. All 216 exterior boundary patterns had exactly one orbit of size six under the central vertex action. This tests the flat-connection argument on a small graph. The script does not construct a BDL sample or test an asymptotic spectral gap numerically.
