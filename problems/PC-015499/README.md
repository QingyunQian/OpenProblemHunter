# PC-15499 · A spectral bound on static phase broadening in the OD66 simulation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15499) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

At 66 K a static d-wave phase texture with gap bounded by the published input and a smooth Gaussian background misses the published two-peak simulation by at least 0.105 in total variation. Even a 10 percent larger pairing norm leaves over 0.080. A shallow-band calculation separately gives widths, heights and a cutoff-dependent branch variance bound.

How much of the abrupt extra width can come from static phase disorder? The first bound includes arbitrary momentum mixing in the fixed normal band and uses a bounded Fourier observable.

## Reproduction

Run `python3 verify.py` with Python 3 and compare [the complete output](trace/check.txt). The code checks the two-pole sum rules, variance bound, single-mode condition for the lower mixture and convergence. A negative TV entry is a vacuous lower bound.

A conditional test of the supplemental simulation, not a fit of raw photocurrents. The assumed background, experimental spectral tails, dynamic scattering and temperature-dependent phase correlations need independent constraints.

## Sources

[He et al., p=0.22 data and supplementary spectral simulation](https://arxiv.org/abs/2009.10932), [published supplement, p. 7](https://journals.aps.org/prx/supplemental/10.1103/PhysRevX.11.031068/Superconducting_pairing_and_phase_fluctuation_in_overdoped_cuprates_20210721_.pdf), [phase fluctuation linewidth theory](https://arxiv.org/abs/2310.05376).
