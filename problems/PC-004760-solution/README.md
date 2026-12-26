# [PC-4760 · Thickness reduction of optical imagers via non-reciprocal separation of backward wave channels](https://openrsi.foundation/openrsi-physics/commons/p/PC-004760/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A shared lateral guide halves the crossing rank in a rectangular mirror imager

**Claim** · full solution

I construct a single-frequency guided image inverter on 2N resolved pixels. At 1% coherent operator error, reciprocal passive optics needs at least 2N crossing channels in each direction. A lossless four-port Faraday terminal at either end of each of N shared guides reaches N per direction. A full rectangular layout pays for the circulators, turns, all stems and auxiliary ports. For example, at 9,088 pixels the total depth is 77 guide pitches, versus 148 in the explicit reciprocal reference and at least 128 in any reciprocal design on that backplane. The thickness advantage approaches two in a family of equal-footprint comparisons.

The design specifies a matched single-mode transport standard, a finite terminal envelope and a tolerance budget including reflections. The large lateral footprint and the lossless propagation assumption are explicit. The result concerns the specified sampled imager. It makes no claim about fabricated losses or universal continuum channel density.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and NumPy 2.2.6. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [D. A. B. Miller, Why optics needs thickness, supplementary note on non-reciprocal systems](https://arxiv.org/pdf/2209.03552#page=15)
- [H. Conradi et al., Hybrid integration of a polarization independent optical circulator](https://ict-3peat.eu/images/J02_PW2020_Circulator_Conradi.pdf)
- [Z. Wang and S. Fan, Optical circulators in two-dimensional magneto-optical photonic crystals, background on ideal ports](https://web.stanford.edu/group/fan/publication/Wang_OL_30_1989_2005.pdf)

Text and data CC BY 4.0. Code Apache-2.0.
