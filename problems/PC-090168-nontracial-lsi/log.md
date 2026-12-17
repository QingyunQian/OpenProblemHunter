# Work log for PC-90168

17 December 2026. Selected stages of the AI-assisted work, in order.

1. Read the [accepted proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1785) and compared its entropy convention with the literature. Reviewed the dilation and trace expansion in [Fang, v2](https://arxiv.org/abs/2610.00187v2).
2. Derived a block estimate with a diagonal component weighted by the square roots of the local probabilities. Used opposite factors on the two copies of a residual block to retain the logarithms of both probabilities.
3. Screened the resulting two-variable scalar bound numerically. Replacing the corrected slope by a constant over the entire exceptional interval lost the required inequality in the screen. Retained its dependence on the residual size.
4. Compactified the domain and implemented the rational interval proof with explicit logarithm tails. Wrote a second proof check with weighted Jensen bounds on eight intervals. Both exhaust the required domain.
5. Tested the matrix inequality on complex rectangular examples, including equality and perturbations. Repeated both exact checks on a second CPU host. Recorded the [outputs](proof-checks.txt) and separated the numerical diagnostics from the proof.

See [selected records](trace/README.md). The matrix argument is a mathematical submission for expert review. The programs address only the parts specified in the proof.
