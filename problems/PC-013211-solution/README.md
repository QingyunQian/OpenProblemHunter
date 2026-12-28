# PC-13211 · Two obstructions to uniform finite-region chiral response bounds in the trivial phase

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013211/) · **full solution**

No universal bounds depending only on the two stated arguments exist. For the CMI version I construct trivial-phase sequences with lengths tending to infinity and maximal shielded CMI tending to zero, while J tends to √3/4 or the Hall estimator tends to a fixed nonzero value. The latter example even has vanishing instantaneous modular Markov defects on every tripartition. The physical transport coefficients are zero.

A second construction has a common gap at least 1/4, bounded interaction strength and range, and a uniform Gaussian upper bound on the shielded CMI at large buffer widths. The errors can even diverge. Here the J example uses growing finite site dimensions. The charge example has bounded site dimensions but growing integer charges, and also has uniformly small instantaneous defects.

This answers the counterexample alternative for the proposed joint limit. Every individual Hamiltonian is gapped and A1 violations vanish beyond a finite scale. The construction can keep range, local dimension, term norms and individual charges bounded. There is no common gap lower bound required in the question. Bounds with additional model-specific arguments, or convergence for a single fixed Hamiltonian, are separate questions.

The supplement gap.md keeps the gap uniformly positive by coupling a three-site cluster to a marker line. The two families relax different assumptions. I make no claim of a counterexample keeping all four of site dimension, charge, interaction scales and inverse gap bounded simultaneously.

[Bounded local dimensions and charges](proof.md) · [Uniform gap](gap.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

Run `python3 -B check_modular.py` and `python3 -B emitter.py` with NumPy to reproduce the finite checks in [the audit](audit.md).

## Sources

* [L] Li, Lin, McGreevy and Shi, [Strict area law entanglement versus chirality](https://arxiv.org/abs/2408.10306), Fig. 1 and equations (2.2)–(2.5).
* [Y] [Modular commutator as a robust topological invariant and approximate Markovianity](https://arxiv.org/abs/2609.09019), Sections 1–2, buffer width, modular defect and deformation invariance.
* Gass and Levin, [Many-body systems with spurious modular commutators](https://arxiv.org/abs/2405.15892), earlier trivial-phase examples. Here the supremum of the CMI defects is required to be small at the tested scales.
* [BC] Bausch and Crosson, [Analysis and limitations of modified circuit-to-Hamiltonian constructions](https://arxiv.org/abs/1609.08571), weighted history states. Section 3 gives the specific bounded-range implementation.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
