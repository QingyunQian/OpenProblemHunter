# PC-3862 · Which geometry explains the street-length exponent?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003862/) · **Full solution**

The street-length option of the problem is tested on 3,435 urban centres in 11 countries. A built-surface coverage law gives the best performance among the specified settlement-only predictions. It fails on important cross-country contrasts. Independently counted intersections diagnose why resident-based spacing often misses.

Run `python3 verify.py` with Python 3, NumPy, SciPy and curl in a writable folder. The script fetches and verifies the public Harvard Dataverse indicator file (or uses a cached copy named `11058506`), then computes all slopes, deletion errors, contrasts and sensitivity checks. The network inputs are from Geoff Boeing and OpenStreetMap contributors, settlement variables from GHS. Upstream terms apply to the original data.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
