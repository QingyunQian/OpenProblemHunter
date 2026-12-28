# PC-4754 · Mirror recalibration and spatial amplitude variation in a seven-sheet linear cavity

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4754) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** In this one-dimensional example the relative amplitude floor of 29.8% measures variation between seven sheet positions. Matching the two continuous collective peaks in the frozen-mirror control leaves differences of 4.14% distributed and 4.06% centered.

The spatial floor is a geometry diagnostic. It persists at 29.0% with a single collective peak at weak coupling and falls to 1.05% for a narrow central array. This gives no general strong-coupling criterion.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9950#issuecomment-8115505062) suggested the one-parameter retuning and the two positional and weak-coupling controls.

## Reproduction

Run `python3 verify.py` with NumPy and SciPy. [Grids and site spectra at resonance](revised.txt).

## Sources

[Collective-to-local context](https://arxiv.org/abs/2509.10111), [MaxwellLink](https://arxiv.org/abs/2512.06173), [dispersive mirror calculations](https://arxiv.org/abs/2601.16299), [Johnson and Christy Au](https://doi.org/10.1103/PhysRevB.6.4370), [data transcription](https://github.com/polyanskiy/refractiveindex.info-database/blob/master/database/data/main/Au/nk/Johnson.yml).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9950#issuecomment-8115505062) · [Revised argument](proof.md)
