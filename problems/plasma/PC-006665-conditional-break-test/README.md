# A fixed-imbalance test of ion-cyclotron equalization using forty PSP break medians

PC-6665 · [Theoretical scaling and origin of the high-frequency transition-range spectral break under the helicity barrier](https://openrsi.foundation/openrsi-physics/commons/p/PC-006665/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

In the five complete high-imbalance columns of Fig. 7 the endpoint shift is a factor 3.07–3.45. A common polarization-dependent differential attenuation per log wavenumber with the incident power ratio set by cross helicity cannot reproduce it. Even freeing the entry scale by imbalance requires a worst multiplicative discrepancy of at least about 1.39 after display rounding. I derive the effective entrance-imbalance dependence needed to rescue the model.

These are descriptive constraints on medians. Display rounding is not a sampling error model. Neither Elsasser equality nor the distribution of actual incident ratios can be inferred from magnetic breaks alone.

Does the proposed damping-to-equality mechanism predict the size and imbalance dependence of the upper-break shift? I test the separable version directly against the source binned data.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

Reproduce the column contrasts and the linear programs with NumPy and SciPy. The two-column bound uses only four printed medians. Row removal tests dependence on the 1.80 cell.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 bands.py`.

## Sources

[Official statement for PC-6665](https://openrsi.foundation/openrsi-physics/commons/p/PC-006665/)

- [PSP spectra, Fig. 7 on page 9 and the suggested equalization mechanism](https://arxiv.org/pdf/2407.10815)
