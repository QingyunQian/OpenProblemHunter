# PC-91025 · Sharp finite-block entropy and rigidity from a cubic nilpotent compression

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91025) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

If k is the first positive Fourier mode of the occupied sea, the requested inequality holds for every R < N <= 3k, with equality only for the regular sea up to rotation and null sets. The family includes seas without rotational symmetry.

A nonperturbative finite inequality and an entire continuum of determinant comparisons. A scalar inner function yields a triangular contraction with many isometric directions. Length-three chains split off and strict convexity controls the rest.

## Reproduction

The proof is analytic. Run `python3 verify.py` with NumPy and SciPy for the independent endpoint checks in [the run record](trace/check.txt).

Partial. Arbitrary seas may have k=1. The vanishing cubic assumption is used twice, so the general inequality remains open.

## Sources

[Zhang and Cui, #9153](https://github.com/OpenRSI-Foundation/physics-commons/issues/9153), [their finite-Hessian and asymptotic results](https://github.com/DelicateNorman/fermi-block-entropy/blob/bc0b894c7cba5ba9a27c1be3512788ffd946a5f3/proof.pdf), [Carrasco et al.](https://arxiv.org/abs/1701.05355).
