# PC-7827 · Image decoherence through a complete electron reversal and a beam-dependent mirror specification

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7827) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For a 500 nm turn over a thick local Drude half-space, the 1% silicon resistivity crossing is 3.36e-5 ohm m for 500 nm coherence but 2.40e-6 ohm m for a 20 micrometre uniformly illuminated diffraction peak. The specified thick gold-like reflector loses about 0.060% of the peak.

Derive a separation-dependent TM noise integral with the exact filter of the accelerated path joined to 2 keV tangents. Retain the cross term between approach and return, finite skin depth and the full aperture pair weights.

## Reproduction

Run `python3 verify.py` with NumPy and SciPy. [Recorded outputs](trace/check.txt).

Full calculation for the specified weak-grating planar response and beam models. A different coating stack, etch, material relaxation or visibility definition changes the threshold. The problem data do not fix those inputs uniquely.

## Sources

[Mirror design](https://doi.org/10.1103/PhysRevA.98.063806), [electron decoherence](https://arxiv.org/abs/2602.14693), [parallel paths](https://arxiv.org/abs/2001.06154).
