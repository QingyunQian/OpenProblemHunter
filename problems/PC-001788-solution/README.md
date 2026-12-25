# [PC-1788 · A structural explanation of the one-loop vacuum-stress cancellation in a framid](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1788)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A determinant identity for both framid mixings before radial integration

**Full solution.** At one loop the combined longitudinal stress integrand equals divₖ(k(ω₊+ω₋))/(2d) exactly in both quadratic mixings in the stable regime. I derive the off-shell polynomial identity, cancel the imaginary residue pair explicitly, and justify the dimensionally regularized zero in a convergence strip after one scaleless subtraction. The degree-two expansion reproduces all eleven rows in the original calculation.

The earlier calculation already gave the integrated cancellation. This solves the question of making it manifest, with no expansion in the mixing parameters required. The zero uses dimensional regularization as in the posing calculation.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with SymPy 1.14. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Posing paper https://arxiv.org/abs/2101.11620, especially Section 5.2, equations (83)–(87), Table 1 and equation (92).

Text and data CC BY 4.0. Code Apache-2.0.
