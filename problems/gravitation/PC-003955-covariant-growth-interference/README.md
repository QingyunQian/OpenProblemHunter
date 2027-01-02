# An extendible growth functional with an exactly diagonal limit and interference on a covariant event

PC-3955 · [Quantum causal-set dynamics via a decoherence functional recovering the Einstein field equations](https://openrsi.foundation/openrsi-physics/commons/p/PC-003955/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Combining a bounded-variation complex growth amplitude with a centered classical record gives a strongly positive functional. The marginal Bell ratios lose spectators exactly. The classical limit is uniform on events. At deformation 1/2 the alternatives of one versus several minimal elements have off-diagonal functional −0.004635 + 0.105364 i on infinite histories.

The Bell condition concerns the inclusive branch amplitude. It does not impose locality of arbitrary pairs of branches. The classical limit is a random order. No emergence of smooth 4D spacetime or Einstein dynamics has been established.

Construct the microscopic growth and invariant observables, including a stated spectator condition, extension and a controlled probabilistic limit.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

Run python3 growth.py with NumPy. It enumerates through 4,824 labeled six-element orders, checks normalization and the uniform perturbation bound for every parent through size five, and tests the Gram matrix on the partition by number of minima. The infinite product calculation includes a tail estimate independent of machine roundoff.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 growth.py`.

## Sources

[Official statement for PC-3955](https://openrsi.foundation/openrsi-physics/commons/p/PC-003955/)

- [Rideout and Sorkin, classical growth axioms and solutions](https://arxiv.org/abs/gr-qc/9904062)
- [A criterion for covariance in complex sequential growth models](https://arxiv.org/abs/2003.11311)
- [Review of causal-set quantum gravity](https://arxiv.org/abs/1903.11544)
