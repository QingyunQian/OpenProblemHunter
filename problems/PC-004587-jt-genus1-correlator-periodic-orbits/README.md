# PC-4587 · Support and rank obstructions to the two-temperature JT genus-one coefficient

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4587) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12252#issuecomment-8178076457) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/ac2a3df25e5c23a1bf1c386d8b32a85a0d3539cf/problems/PC-004587-jt-genus1-correlator-periodic-orbits)

**Partial result.** For a temperature-independent limiting distribution of weighted orbit pairs with exponential damping in squared lengths, equality on any open temperature rectangle uniquely forces a full-support polynomial density. Even signed shrinking-band correlations fail under the stated convergence. A separate three-temperature determinant excludes any rank-two limit and any standalone positive semidefinite covariance. Two temperature pairs already give an error floor for diagonal measures.

Necessary conditions for the orientable two-boundary coefficient beyond the universal regime. Whether a single manifold can produce the required nonlocal signed correction remains open. Universal-regime agreement is credited to Sec. VII of the source paper.

## Revision

This replaces the general impossibility claim with two precisely delimited obstructions and removes the fixed-systole limit, low-momentum extrapolation, crossover and unproved encounter-weight claims.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify_all.py
```

[Output](verification_output.txt). The determinant is checked by exact polynomial interpolation, and the rescaled two-pair discrepancy is computed by separate squared-length moments.

## Sources

[Single-manifold proposal, Secs. V–VIII](https://arxiv.org/abs/2410.02270) and [Saad, Shenker and Stanford](https://arxiv.org/abs/1903.11115) for JT gluing and the volume conventions.
