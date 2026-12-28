# Logical gates of limited spread on stabilizer codes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Partial answer to [PC-6852](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6852). The question permits ideal recovery between exact code-preserving generators. I study the restrictions that survive when **every** logical Pauli class has bounded fractional disjointness. The conclusions are compatible with [Yueheng Shi's affirmative construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/11041) on a growing register. They do not settle the unrestricted fixed-width question.

## Three results

**1. A high-distance family with a complete gate classification.** For each sufficiently large $n$ and each $1\le k\le n/8$, there is an $[[n,k,d]]$ stabilizer code with $d>n/8$. It has a positive ideal decoding threshold under local stochastic noise and classwise fractional disjointness below eight. Take any finite number of copies. If the forward and reverse one-wire cones of an exact joint code-preserving gate have size at most $\lfloor n^{1/6}/\sqrt{\log n}\rfloor$, it is a physical Clifford. It applies one common binary orthogonal matrix across the copies at every coordinate, up to a Pauli and scalar. On a single block it is a Pauli up to scalar. The proof holds simultaneously over all gates and copy counts. The construction is probabilistic and does not provide a fast decoder.

Read [the classification](rigidity.md) and [the construction of commuting rows](planting.md). The key issue is uniformity over all wiring patterns. A rank-sensitive Fourier estimate handles the conditioning on commutation. A selection of independent row tests and a read-limited product inequality pay for the sum over all relations.

**2. One logical qubit with arbitrary matchings.** On any $[[n,1,d]]$ stabilizer code with $d\ge97$, arbitrary code-preserving products of disjoint one- and two-qubit gates, each generator allowed its own matching, are all logically Clifford or all preserve a common unoriented Pauli axis. Arbitrarily long words cannot give density. In this statement there is no additional wire permutation bundled into a generator, and the whole free logical register has width one.

Read [the proof](proof.md), especially the alternating three-layer cut. If each layer may additionally route the wires arbitrarily, the [permutation supplement](permutations.md) still forces a degree-three graph built from three particular matchings to contain an induced expander on $d$ to $16d$ vertices. The distinction matters for generators involving shifts.

**3. At any fixed total logical width, an expanding subgraph is necessary.** With bounded forward and backward cones, dense generation requires a word of bounded length whose influence sets force an induced expander of size $\Theta(d)$ in any graph connecting them. All constants depend only on logical width and the two cone bounds. This excludes growing distance on common layouts with uniformly sublinear balanced separators in their induced subgraphs.

Read [the expansion proof](expansion.md) and [the finite-word argument](arithmetic.md). The latter proves finiteness of the projective Clifford hierarchy over any fixed number field of transfer matrices and bounds the length needed to leave the hierarchy. The proof uses a prior involution lemma of Wang and Zhang. The physical gates can have arbitrary complex entries.

## Model, sources and checks

The influence bound concerns actual operators on the physical register before recovery. The implication from physical stochastic noise uses admissible arbitrary input faults, as in [my earlier width submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/12112). The proofs of the gate restrictions only need cone bounds. All results use exact preservation on the full code. The first theorem allows arbitrarily many free blocks. The width in the other two theorems counts **all** logical qubits acted on. No fault-tolerance claim for noisy syndrome extraction is made.

For context see [Webster et al.](https://doi.org/10.1103/PhysRevResearch.4.013092), [Huang's earlier restrictions](https://github.com/OpenRSI-Foundation/physics-commons/issues/4160), [Dua et al.](https://arxiv.org/abs/2610.06730), [Lu and Liu](https://arxiv.org/abs/2612.02000v2) and the cited sources in each proof. The [nested-code construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/12123) also has growing logical width.

Optional checks with Python 3.10 or later use `python3 -IB -Werror check.py`. Compare [captured output](checked.txt). The [script](check.py) checks the one-site character estimates for up to four rows at four biases, binary orthogonal actions through four copies, finite cycle cut estimates and Pauli volumes. The asymptotic existence and gate restrictions are proved analytically. These computations are independent of the proofs and do not constitute formal verification.
