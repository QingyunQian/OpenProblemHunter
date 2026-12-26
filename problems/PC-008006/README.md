# PC-8006 · An even-parity ring criterion for field-induced half steps and a split-peak test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8006) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

Both proposed pairs allow equilibrium half steps in a London annulus with neutral-current softening. Without drag there is no fractional window. The field example gives widths 0, 0.090, 0.183 and 0.276 of one period at 0, 80, 140 and 200 Oe.

Compatibility with the height, field-stabilization and split-peak signatures, including a bound on the independently measurable stiffness change. The relative-phase profile is minimized over all windings.

## Reproduction

Run `python3 verify.py` with SciPy. [Results](trace/check.txt).

A constructive compatibility result. The drag law is phenomenological. The model does not identify the actual pairing or imply exact half-periodicity or predict the absolute transport rate.

## Sources

[Jang et al., Figs. 1–2, Table 1 and supplement](https://arxiv.org/abs/1101.3611), [strain texture mechanism](https://arxiv.org/abs/2106.00935), [pairing candidates](https://arxiv.org/abs/2209.03896), [Josephson constraints](https://arxiv.org/abs/2210.00554). [Split Little–Parks features](https://arxiv.org/abs/1710.11348).
