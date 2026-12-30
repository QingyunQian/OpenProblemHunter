# PC-12998 · Normalization and interpolation sensitivity in a nine-run horizon-shear model

**Partial result.** The gauge tone is a candidate only. I withdraw the nine-run agreement, unique attribution, 75–85% share and proof of the origin of the boosted signal.

The reviewer identified an inconsistent null normalization and an ordinary competing tone. I refit the amplitudes for three calibrations and compare both tones on three interpolants.

## Amplitude convention

For a null normal rescaled by h, both screen projections in the shear remove the term proportional to the normal in the product rule, so the shear scales by h. Under a constant common amplitude multiplication h the ratio \(B/A^2\) therefore scales by \(1/h\). A variable h can mix frequencies. No such transformation between numerical waveforms has been calibrated here.

Use the nine amplitude pairs from the historical extraction of [Khera et al., Fig. 3](https://arxiv.org/abs/2306.11142), kept explicitly in [audit.py](audit.py). For each fixed a minimize the mean squared relative residual of
\(B=|c A + a\exp(i\phi)A^2|\) over real c and phase with 24 phase starts. With the coefficient 2.2794 corresponding in the original calculation to \(\ell\cdot\nabla t=1\), c is 0.07449 and the RMS is 9.42%, including an error of −20.45% on the first boosted run. The 1.0419 unit-normal comparison yields 1.49%. An illustrative uniform rescaling by 1.49 yields 3.30% and has no independent justification. These are refits of extracted data, not validations of the perturbation calculation.

## Frequency discrimination

For S2 use the historical digitization and the interval from 15 to 38.4 M within the data range. The baseline spans real and imaginary parts of damped exponentials at 20, 21, 22 and twice 20 (angular index and overtone). Each alternative adds a fitted complex amplitude, either at the 20 frequency plus the proposed gauge frequency or at 20 plus 21. Fit with trapezoidal weights and use mismatch one minus the normalized inner product. Entries give baseline mismatch divided by extended mismatch and the inferred quadratic ratio.

|interpolation|gauge candidate|ordinary sum|
|---|---|---|
|cubic|591.1, 1.035|332.7, 1.075|
|Akima|35.84, 1.023|33.73, 1.045|
|PCHIP|5.60, 1.136|5.69, 1.159|

For a nested least-squares fit an additional column helps whenever its orthogonalized part overlaps the residual. The reduction alone does not identify its origin. Interpolation creates no independent observations. Raw waveforms and independent amplitudes would be needed to separate these mechanisms.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012998/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13532#issuecomment-8204730049) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/e2434c18f1b2580bc598d13a21b216cd39da3a83/problems/gravitation/PC-012998-headon-horizon-shear-nonlinearity) · [Sources and checks](README.md)
