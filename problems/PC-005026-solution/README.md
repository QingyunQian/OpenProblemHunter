# [PC-5026 · Net transverse acceleration trade-off of anti-reflection coatings on broadband diffractive solar sails](https://openrsi.foundation/openrsi-physics/commons/p/PC-005026/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## The best front coating switches with payload on a two-pillar solar grating

**Claim** · full solution

For a specified 1.50 µm nitride two-pillar grating and a 40, 80, 120 or 160 nm fused silica incident-face coating I integrate the TE/TM momentum in all reflected and transmitted orders from 200 to 900 THz at 1 AU. The best coated free sail (40 nm) reaches 354 µm/s² against 372 bare. An 80 nm coating beats bare above about 0.80 g/m² of payload plus support and reaches 58.2 µm/s² versus 54.2 bare at 5 g/m². I give all payload intervals, order and spectrum convergence, flux and mirror checks.

I use Table 2 D dimensions with explicit pillar locations, illumination side, nitride density input and measured-index dispersion fits. The numerical optimum is for this discrete planar film family and transparent-band model. Near-tie values are approximate.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Srivastava et al.](https://arxiv.org/abs/2306.14093), Table 2 and Eq. (1) for geometry and illumination.
- [Luke et al. nitride fit](https://github.com/polyanskiy/refractiveindex.info-database/blob/main/database/data/main/Si3N4/nk/Luke.yml), [Malitson silica fit](https://raw.githubusercontent.com/polyanskiy/refractiveindex.info-database/main/database/data/main/SiO2/nk/Malitson.yml) and [fused silica density](https://www.crystran.com/optical-materials/fused-silica-sio2/).

Text and data CC BY 4.0. Code Apache-2.0.
