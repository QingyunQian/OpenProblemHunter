# PC-6118 · Testing microscopic returns against municipal GDP in Brazil

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006118/) · **Full solution**

The full degree distributions predict how fixed returns per user, contact or pair of contacts translate into scaling. For 99 municipalities the ten-contact cap predicts 1.13547 against 1.12235 observed. Linear contact returns also fit within resampling uncertainty. All pairs of contacts valued equally predict much too steep a slope. This is a conditional empirical explanation with explicit selection and temporal limitations.

Run `python3 verify.py` with NumPy and curl, in a writable directory with network access on the first run. The script downloads the [Zenodo aggregate table and histograms](https://zenodo.org/records/15359949), checks their SHA-256 digests and caches them as `res.csv` and `res.zip`. It prints the audit, direct slopes, paired differences, degree decomposition, region prediction errors, coverage sensitivity and state bootstrap. No personal records or third-party inputs are redistributed. Source data © their authors under the terms of the linked record.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
