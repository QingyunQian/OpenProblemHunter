# PC-10931 · Host-by-host and paired ranks of Local Group quenching in SAGA DR3

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010931/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

**Partial result.** In SAGA Gold, the all-host upper tails are 22/85 for the Milky Way and 12/85 for M31, with 1/5 paired systems reaching both. A −0.2 dex Local Group satellite-mass shift removes Fornax and Sagittarius from Gold, making the Milky Way rank 85/85. With illustrative host log-mass windows of ±0.2 dex around 10.8 and 11.0, the nominal ranks are 10/31, 0/5 and 0/1. M31 is above the host mass range. The paired count cannot establish population rarity.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [SAGA DR3 host table C1](https://sagasurvey.org/data/saga-dr3-tableC1.txt) and [confirmed satellite table C3](https://sagasurvey.org/data/saga-dr3-tableC3.txt), [Mao et al.](https://arxiv.org/pdf/2404.14498) and [Geha et al.](https://arxiv.org/pdf/2404.14499). [Pace Local Volume Database](https://github.com/apace7/local_volume_database), [specific dwarf catalog](https://raw.githubusercontent.com/apace7/local_volume_database/8f4f4b4d45bcd3a8ca1c7ae5c5bd2b6b0db83ecf/data/dwarf_all.csv).
* The verifier fetches these three source tables, or reads them from `SAGA_DATA_DIR` with filenames `C1.txt`, `C3.txt` and `dwarf_pin.csv` respectively. SHA256 checks are enforced. The upstream catalogs are not redistributed and retain their own terms.

Text and data CC BY 4.0. Code Apache-2.0.
