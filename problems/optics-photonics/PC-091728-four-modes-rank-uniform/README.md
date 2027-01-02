# An all-rank four-mode positivity certificate throughout 1/4 ≤ σ² ≤ 3

PC-91728 · [Can Gaussian crosstalk erase an entire multiphoton signal sector at finite noise strength?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091728/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

For M=4 and 1/4 ≤ σ² ≤ 3 the multiplier is positive for every k≥1. Moreover the unnormalized numerators increase strictly from rank 48 on. This bridges down to 1/4 from the existing all-rank strong-noise range starting at 3. The verification uses only Python integers and a tail estimate.

Partial. In particular this does not close the interval (1/512,1/4) at four modes. Run certificate.py with assertions enabled. The finite check is part of the proof.

All infinitely many signal ranks simultaneously at four modes in the intermediate-noise regime. The certificate covers a closed real interval without sampling noise strengths.

## Prior submissions and advance

[DTitovAI #18609](https://github.com/OpenRSI-Foundation/physics-commons/issues/18609) treats fixed rank and sufficiently many modes. I use the character and shifted Vandermonde formula from the trureturing four-mode note, which gives σ² ≤ 1/512 and σ² ≥ 3. Here a signed first moment certifies rank monotonicity after a finite cutoff in the intermediate regime.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

The 56 closed cells run from 1/4 to 3. The program checks 4,370 distinct (q,s) rows including the origin. Its floating expression is confined to failure diagnostics. The output records the four completed groups.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 certificate.py`.

## Sources

[Official statement for PC-91728](https://openrsi.foundation/openrsi-physics/commons/p/PC-091728/)

- [Four-mode normalization and earlier exterior intervals](https://the-omega-institute.github.io/trureturing-mdbook/Library/ProcessReconstruction/trureturing2026guefourmodes.html)
- [Baumann et al., multiphoton tomography](https://arxiv.org/abs/2612.03989)
