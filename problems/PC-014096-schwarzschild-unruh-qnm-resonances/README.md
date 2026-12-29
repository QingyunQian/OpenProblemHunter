# PC-14096 · Positive-frequency QNM features and near-horizon excitation rebounds

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14096) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11902#issuecomment-8172320503) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/d0a9b893b68350649fb6c88f17f4ba315f22a06a/problems/PC-014096-schwarzschild-unruh-qnm-resonances)

**Partial result.** Yes. The positive-frequency local partial waves at $r=2.5M$, $\ell=1,2$ have broad identifiable resonance maxima near $M\omega=0.32,0.51$. The signed pole-pair term supplies most of the value at the fundamental centers for $r/M=2.2,2.5,2.8,2.95,3$. The thermal excess contributes under 0.1% at the two sampled maxima at 2.5. At those five radii the negative-frequency excitation values decrease on the grid $M|\omega|=0.05:0.005:0.70$ for these two waves. At $2.0002M$ the $\ell=1$ excitation rebounds by over 500 times from 0.20 to 0.25. A near-horizon interference argument proves arbitrarily many extrema on compact frequency intervals with reflection bounded away from zero.

Stationary local spectra for a minimally coupled massless scalar in Schwarzschild, Fourier factor exp(+iω(t−t′)). Numerical statements use only the listed diagonal samples. Separated points, all multipoles, detector sums and continuum peak exclusions remain open.

## Revision

The positive features are explicitly identified, the earlier global negative conclusion is withdrawn, and the near-horizon rebound is reproduced with horizon initialization inside the innermost observation radius.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3, NumPy, SciPy and mpmath. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify_all.py
```

[Output](verification_output.txt). The log gives grid maxima, excitation fractions, signed pole ratios and discrete differences, plus a near-horizon check. Real-frequency and complex-contour evaluations are compared at both fundamental centers.

## Sources

[Hodgkinson, Louko and Ottewill](https://arxiv.org/abs/1401.2667) for mode normalization and the Unruh detector. [Berti and Cardoso](https://arxiv.org/abs/gr-qc/0605118) for quasinormal excitation factors.
