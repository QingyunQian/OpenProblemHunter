# PC-7807 · Commuting and the British output exponent

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007807/) · **Full solution**

In a fixed-residence workplace equilibrium with externally calibrated production and local interaction elasticities, removing cross-district commuting reduces the 2011 British conditional-mean exponent from 1.15624 to 1.06957. The baseline exponent uncertainty covers this shift. The effect on many districts' relative performance is larger than the uncertainty in their fitted log means.

Run `python3 verify.py` in a writable directory with Python 3.10+, NumPy, SciPy, xlrd 2 and curl. The script fetches the public workbooks if absent, checks their digests, verifies the crosswalk and employment accounting and recomputes [the district table](districts.csv), fits, uncertainty comparisons and endpoint checks. Keep `uk.xlsx` and `gva.xls` to repeat offline. Third-party input data retain their original terms. Contains public sector information from the Office for National Statistics and Census data distributed by Greater London Authority, licensed under the Open Government Licence where applicable.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
