# Six-line Yb residual threshold and exact mass-dependent coupling sets with uncertain electronic factors

[PC-13888 · An electron–neutron fifth force in ytterbium isotope shifts](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13888) · partial result · [Original thread](https://github.com/OpenRSI-Foundation/physics-commons/issues/3951)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For six measured Yb and Yb+ lines with three times the quoted measurement uncertainties and two shared isotope shapes beyond mass, the least additional allowance per native shift admitting zero force lies in (140.1328125, 140.134765625] Hz. With five lines and fixed Table S7 electronic coefficients at 1 eV even a free coupling requires over 106.621 Hz, while independent relative coefficient errors around 19.35% can remove any finite upper limit at zero extra allowance. Exact rational cone calculations also give coupling sets at five masses, including disconnected sets.

The new figures concern different line sets and a different residual norm from the original two-line result. The paper gives the native pair conventions and distinguishes both electronic normalizations. These are deterministic sensitivity tests. A complete physical bound on omitted Standard Model effects is still missing, so neither a force detection nor an unconditional exclusion is claimed.

[Proof, assumptions and sources](proof.md) · [CPU check](check.py) · [Output](output.txt) · [Development log](log.md) · [Original note](../proof.md)

## Reproduction

Run with Python 3.12 with assertions enabled. Only the standard library is needed. For a second exact adjacency check use python3 check.py --rank. Add --witness for the explicit cone rays.

    python3 check.py

Codex assisted with searches, derivation, writing and tests. Text and original data are CC BY 4.0, code Apache-2.0. Third-party measurements and calculations are attributed in the note and retain their underlying terms.
