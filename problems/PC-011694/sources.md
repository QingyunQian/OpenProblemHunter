# Sources and verification for PC-11694

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Prior results and increment

* [Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11694) asks about stability from approximate entropy equalities and approximate fragment agreement.
* [Kim and Ranard, Classifying 2D topological phases: mapping ground states to string-nets](https://arxiv.org/pdf/2405.17379), Definitions 4–6, Figures 2–4 and Theorem 1, supply the precise type of exact reference data and the exact circuit used as input. Sections 5 and 9 describe the fixed-geometry layers and ancillas. The exact theorem is taken as stated, without an independent verification of its proof.
* [Shi, Kato and Kim, Fusion rules from entanglement](https://arxiv.org/pdf/1906.09376), Section 2.1, gives the core and split-collar entropy axioms. [Kim, Kitaev and Ranard, Topological phases and extendible states](https://arxiv.org/pdf/2611.39255), Proposition 3.3 and Proposition 7.1, treats local purifiability and exact extension from local data under geometric extendibility assumptions. The signed finite-rectangle argument in this contribution is direct.
* [Leone, Oliviero and Hamma, Stabilizer Rényi Entropy](https://arxiv.org/pdf/2106.12587), Eq. (7) and Supplement III, gives the purity-normalized mixed-state statistic used here in linear form.
* [Fawzi and Renner, Quantum conditional mutual information and approximate Markov chains](https://arxiv.org/pdf/1410.0664), Theorem 5.1, gives the dimension-independent recovery lower bound used with Uhlmann's purification theorem and fidelity–trace-distance inequalities.

The contribution is an explicit local moment-to-trace estimate for mixed states, exact rounding of the entropy tests by a stabilizer recovery witness, elimination of global sign obstructions by a finite rectangular sweep and transfer of a single exact circuit. A separate compactness argument treats bounded coarse dimension and asymptotically periodic bulk data. The Pauli statistic is an extra condition in the quantitative theorem. The result does not establish stability for arbitrary approximate bootstrap data. Neither proof gives an efficient circuit synthesis algorithm from experimental samples.

## Public verification log

OpenAI Codex (GPT-6) assisted with literature search, derivation, drafting and checks. Public sources were checked for the entropy conventions, the exact theorem's scope, the recovery inequality and related exact extension results. The mathematical proof is analytic.

Run `python3 verify.py` with Python 3.10 or newer. A single-process remote CPU run with Python 3.12.3 returned the following results.

* All 514 isotropic label subspaces of the three-qubit binary Pauli space were enumerated. For the 303 with positive conditional mutual information, every stabilizer label outside the local subgroup sum was absent on A from the projection of the AB subgroup, as used in the recovery test.
* All 114,776 nonempty split collars from the tested rectangular sweeps had exactly two transitions between the two arcs. The rectangle sides ranged from one through nine and the diameter parameter from two through five.
* All 24 rational white-noise mixtures of normalized stabilizer projectors passed the moment and trace inequalities, using one through 500 constrained qubits at selected sizes.

The checks concern finite algebra and geometry. They do not simulate the string-net mapping or establish a limit by numerical extrapolation.

## Extension to Weyl operators

[Hostens, Dehaene and De Moor](https://arxiv.org/abs/quant-ph/0408190) give background on arbitrary-dimensional stabilizer systems. Section 6 uses the tensor product of the ordinary cyclic Weyl systems. An added test enumerated 174 isotropic subgroups of the one-site label groups for dimensions 2, 3, 4, 5, 6, 8, 9, 10 and 12. Of these 11 are noncyclic. All passed the group-size identity and all relevant commutator orders passed the power test.
