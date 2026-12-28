# [PC-5640 · Photonic counterpart of the topological image magnetic monopole effect](https://openrsi.foundation/openrsi-physics/commons/p/PC-005640/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A magnetic image from two coupled surface ports with quadrature coupling

**Partial result.** A pair of port-coupled modes with imposed quadrature coupling m produces a mass-odd magnetic image in the small-background-admittance limit. This effect does not require a topological cone.

Coupled-mode result only. Realizing the layers, phased ports and small evanescent cover admittance in a photonic structure remains open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9356#issuecomment-8107993465) finds an unchanged sign under velocity reversal and about 6.95% largest error without dispersion and momentum-dependent mass versus 6.75% with them. At Z₀Y_b = 0.01 and 0.1 the errors increase to about 18% and 75%.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12.3, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Chen et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12124350/) for the single-cone starting point and [Qi et al.](https://arxiv.org/abs/0811.1303) for the electronic image effect.
- [Owens et al.](https://arxiv.org/abs/1708.01651) for topological microwave resonator arrays and [Sievenpiper](https://my.ece.utah.edu/~dschurig/7/ECE_5350_and_6350_Fall_2014/Assignment_5_files/seivenpiper.pdf) for high-impedance surfaces.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9356#issuecomment-8107993465) · [Revised argument](proof.md)
