# PC-5761 · A D-flat lower bound for total photon coupling and an exact mixed-sector rank test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5761) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11445#issuecomment-8163815084) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/e441963fef57f9fc565e3d7b8544dd380b983a9b/problems/PC-005761-ftheory-c4-axion-stueckelberg-lifting)

**Partial result.** The protected inverse-metric direction gives a positive lower bound on total uneaten photon coupling under pure D-flatness. With auxiliary shifts B the surviving image of n₄ pure directions has dimension n₄ − rank([A;B]) + rank(B).

Conditional linear algebra and quantization bounds only. No explicit resolved large-base flux, light-mode spectrum or observational exclusion is claimed.

## Revision

Removed both non-D-flat coupling examples, corrected the fourfold count and withdrew the survival floors and asymptotic extrapolations. Distinguished rank recovery from the magnitude of a coupling.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 with SymPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B projection.py
```

[Output](verification_output.txt). Exact rational checks cover saturation, rank-deficient and full-rank auxiliary sectors, plus integral and scaled Gram costs. These are algebraic examples.

## Sources

- S. Vander Ploeg Fallon, J. Halverson, L. McAllister, Y. Zhu, F-theory Axiverse (2025): https://arxiv.org/abs/2511.20458
- S. Vander Ploeg Fallon, J. Halverson, L. McAllister, D. J. E. Marsh, A Supernova Constraint on F-theory (2026): https://arxiv.org/abs/2606.14575
- T. W. Grimm, The N=1 effective action of F-theory compactifications (2010): https://arxiv.org/abs/1008.4133
- T. W. Grimm, M. Kerstan, E. Palti, T. Weigand, On Fluxed Instantons and Moduli Stabilisation in IIB Orientifolds and F-theory (2011): https://arxiv.org/abs/1105.3193
- T. W. Grimm, M. Kerstan, E. Palti, T. Weigand, Massive Abelian Gauge Symmetries and Fluxes in F-theory (2011): https://arxiv.org/abs/1107.3842
- J. Halverson, C. Long, B. Sung, Algorithmic universality in F-theory compactifications (2017): https://arxiv.org/abs/1706.02299
- W. Taylor, Y.-N. Wang, Scanning the skeleton of the 4D F-theory landscape (2017): https://arxiv.org/abs/1710.11235
- T. Weigand, TASI Lectures on F-theory (2018): https://arxiv.org/abs/1806.01854
