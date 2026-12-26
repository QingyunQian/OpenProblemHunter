# PC-1565 · Mixed high-harmonic current can change the sign of its interference effect with polarization

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1565) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

At harmonic two of a three-cycle pulse the mixed term changes the intensity by +46.0% or −36.5% of the total in a staggered honeycomb, depending on polarization. In an ionic honeycomb a 1.27% isolated contribution gives a 21.1% net effect.

All four channels, selection rules, helicities and interference across two distinct gapped crystals and two pulse geometries, with an exact orbital-frame derivation.

## Reproduction

Run `python3 verify.py` with NumPy. [Harmonics 1 to 7](trace/check.txt).

Explicit two-band crystals and closed coherent dynamics. No quantitative predictions for measured bulk materials. Circular dynamical selection rules require a symmetric periodic state.

## Sources

[Four-current decomposition](https://arxiv.org/abs/2111.08669), [prior MoS2 calculation](https://arxiv.org/abs/2206.11935).
