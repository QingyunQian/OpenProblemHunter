# PC-5289 · Research log

After checking the DMFT normalizations I compared the neighboring finite-persistence work. I used record increments of the free gap to enforce the first touching step, then tested a distinct mixture that can select any free contact. I included a collision-flux calculation to check signs and the response normalization.

The first 80- and 160-interval pilots with only 64 and 128 draws per stratum gave small iteration residuals but inconsistent endpoint estimates. I increased the sample allocations, ran independent seeds on three meshes and separated fresh-map tests from the common-random-number iteration. The last version adds a separate dilute hard-wall comparison with the source's analytic result. The Python driver compiles its C++ loop in a temporary directory and runs the full calculation from fixed seeds on one CPU thread. Numerical reproducibility is intended up to floating point and sampling sensitivity. The printed statistical uncertainties describe variation between seeded batches.

[Verification code](check.py) · [Output](output.txt) · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/77ffc6fa139d125d71e3e07259803b351093d6a1/data) · [Dated research events](trace/activity.jsonl)

The accompanying record covers this problem within a shared Codex session. Timestamps are in UTC and the manifest lists omissions.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
