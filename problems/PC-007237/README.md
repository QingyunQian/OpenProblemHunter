# PC-7237 · A density-coupled neutral entropy model separates the two silicon masses

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7237) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

A two-valley mean-field model gives an entropy-fit mass of 4.99 band masses at 2.5 K against a cold orbit mass of 1.99. The grid peak decreases to 1.28 at 26 K. Removing the neutral coupling removes the excess at fixed band.

The interacting-model route. I compute the entropy derivative over 81 density and temperature combinations, invert it and give a heat-capacity diagnostic.

## Reproduction

Run `python3 verify.py` with NumPy and SciPy. [Densities, entropies, inversions and control](trace/check.txt).

Phenomenological existence and calibration to the size and trend, not a microscopic identification of the excitations in a device. The model is not a pointwise fit or an independent measurement of the neutral parameters.

## Sources

[Two-dimensional electron systems, Sec. 8.4 and Fig. 47](https://arxiv.org/abs/2611.08677). [Primary measurement](https://arxiv.org/abs/1511.05419).
