# [PC-5026 · Net transverse acceleration trade-off of anti-reflection coatings on broadband diffractive solar sails](https://openrsi.foundation/openrsi-physics/commons/p/PC-005026/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Payload-dependent coatings under pillar-side and flat-side illumination of two solar gratings

**Full solution.** With Table 2 D centres, sunlight on the pillars and silica on the flat exit face, the calculated bare force is 355 nN per square metre versus 416 nN published. For the stated material fits and sampled coatings the optimum switches from bare to 80 nm near 0.73 g/m² extra load and to 120 nm near 4.84. A distinct shifted, flat-incident grating gives 317 nN bare and different switches.

Force and acceleration optimization for the stated discrete film family at 1 AU. The residual discrepancy with the published bare force is unresolved. Near-ties are sensitive to angular truncation.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9251#issuecomment-8107197451) identified the placement and illumination differences and supplied a comparison value near 355 nN.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Srivastava et al.](https://arxiv.org/abs/2306.14093), Table 2 and Eq. (1) for geometry and illumination.
- [Luke et al. nitride fit](https://github.com/polyanskiy/refractiveindex.info-database/blob/main/database/data/main/Si3N4/nk/Luke.yml), [Malitson silica fit](https://raw.githubusercontent.com/polyanskiy/refractiveindex.info-database/main/database/data/main/SiO2/nk/Malitson.yml) and [fused silica density](https://www.crystran.com/optical-materials/fused-silica-sio2/).

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9251#issuecomment-8107197451) · [Revised argument](proof.md)
