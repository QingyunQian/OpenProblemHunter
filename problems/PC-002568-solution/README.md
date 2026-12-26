# [PC-2568 · Emergent topological-defect analogues of hexatic Burgers vectors in the site-diluted clock model](https://openrsi.foundation/openrsi-physics/commons/p/PC-002568/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## An integer dual winding with an exact boundary-twist readout, but no rotating Burgers vector

**Claim** · full solution

The lower-transition defect is the signed divergence of the lifted clock current divided by eight, or equivalently the integer winding of a single dual phase. Its distribution in any region is given by Fourier coefficients of an original-model boundary twist, and its variance is at most the mean occupied perimeter times βJ/64. The charge is invariant under quarter turns, binds in the algebraic phase and proliferates on the clock-ordered side under the stipulated BKT description.

The lattice identities include the full annealed sum and are exact. The assignment of phases uses the clock BKT regime in the question. The integer is a charge of the lifted dual ensemble and cannot in general be read off from an individual original spin snapshot. It has no two-component translational interpretation.

[Proof](proof.md) · [Method and checks](log.md) · [Dated work record](trace/session.jsonl)

To reproduce the independent tests run `python3 -IB check.py` from this folder with Python 3.12 with NumPy 2.2.6 and SciPy 1.15.3. Compare the result with [output.txt](output.txt). The problem is evaluated by expert review.

## Sources

- [Rogé, Holdsworth and Poncet, An on-lattice model for two-dimensional melting](https://arxiv.org/pdf/2609.13110), especially the end of Section V, for the model, phase regime, lower stiffness criterion and Burgers question.
- [Monte Carlo study of duality and the BKT phase transitions of the two-dimensional q-state clock model in flow representations](https://arxiv.org/pdf/2205.02642), Sections on flow duality and the Villain RG, for comparison with the undiluted model.

Text and data CC BY 4.0. Code Apache-2.0.
