# [PC-6539 · Analytical approximation beyond linear local-field screening for the small-wavevector static quadratic density response of the electron gas](https://openrsi.foundation/openrsi-physics/commons/p/PC-006539/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Testing local exchange in the quadratic DFT response of the warm electron gas

**Claim** · full solution

X is the established quadratic density-functional response with the third-derivative exchange-correlation kernel set to its zero-temperature local-density exchange value (arXiv:2512.07457, Eq. (44), for equal inputs). I evaluate this known approximation at r_s = 3.23 and T/T_F = 1 without fitting quadratic data. On the first four shells of the 14-electron reweighting set the MAE falls from 0.01018 to 0.00195, with the improvement also present on ITCF data, under permutation-balanced weighting and in a canonical finite-cell comparison.

The contribution is the benchmark, including measured linear local fields, explicit uncertainty boxes and finite-cell controls. Prior LDA work includes arXiv:2201.01623 and Nagao et al. and Porter et al. cited in Svensson et al. The canonical-input reweighting improvement and the larger-cell improvements are not established uniformly over the statistical boxes.

[Derivation](proof.md) · [Response to review](revision.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12.3 with NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

[Svensson et al., Eq. (24), Figs. 7–8](https://arxiv.org/abs/2604.15934) and [Svensson, Chuna, Vorberger, Moldabekov, Hamann, Schwalbe, Tolias and Dornheim, Rossendorf dataset v1](https://doi.org/10.14278/rodare.4756) ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), selected rows and grid indices converted in extract.py). Related [nonlinear DFT](https://arxiv.org/abs/2512.07457) and [finite-temperature ideal response](https://arxiv.org/abs/2609.29257).

## Sources

[Svensson et al., Eq. (24), Figs. 7–8](https://arxiv.org/abs/2604.15934) and [Svensson, Chuna, Vorberger, Moldabekov, Hamann, Schwalbe, Tolias and Dornheim, Rossendorf dataset v1](https://doi.org/10.14278/rodare.4756) ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), selected rows and grid indices converted in extract.py). Related [nonlinear DFT](https://arxiv.org/abs/2512.07457) and [finite-temperature ideal response](https://arxiv.org/abs/2609.29257). [Earlier LDA calculations](https://arxiv.org/pdf/2201.01623), [Nagao et al.](https://doi.org/10.1103/PhysRevLett.90.035501) and [Porter et al.](https://doi.org/10.1103/PhysRevB.81.224113) (Svensson et al., refs. 9 and 128).

Text and data CC BY 4.0. Code Apache-2.0.
