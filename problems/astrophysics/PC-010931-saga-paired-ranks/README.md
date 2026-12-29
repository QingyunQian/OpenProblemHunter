# PC-10931 · Host-by-host and paired ranks of Local Group quenching in SAGA DR3

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010931/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

Among systems with confirmed satellites above log stellar mass 7.5, 22 of 85 reach the Milky Way fraction and 12 of 85 reach the M31 fraction. One of five actual paired systems reaches both, up to exchange. Mass bins, completeness and classification tests show where the small sample is informative and where a population rarity is poorly determined.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [SAGA DR3 host table C1](https://sagasurvey.org/data/saga-dr3-tableC1.txt) and [confirmed satellite table C3](https://sagasurvey.org/data/saga-dr3-tableC3.txt), [Mao et al.](https://arxiv.org/pdf/2404.14498) and [Geha et al.](https://arxiv.org/pdf/2404.14499). [Pace Local Volume Database](https://github.com/apace7/local_volume_database), [specific dwarf catalog](https://raw.githubusercontent.com/apace7/local_volume_database/8f4f4b4d45bcd3a8ca1c7ae5c5bd2b6b0db83ecf/data/dwarf_all.csv).
* The verifier fetches these three source tables, or reads them from `SAGA_DATA_DIR` with filenames `C1.txt`, `C3.txt` and `dwarf_pin.csv` respectively. SHA256 checks are enforced. The upstream catalogs are not redistributed and retain their own terms.

Text and data CC BY 4.0. Code Apache-2.0.
