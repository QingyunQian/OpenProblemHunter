# PC-1446 · Tin whisker onset from depinning of existing grain boundaries

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001446/)

A critical unobstructed patch on an existing grain boundary gives the observed inverse fourth-power law without paying the thermal cost of a new cap. The pressure is still the difference in elastic energy density. Fitting the published rate curve gives 23.92 MPa and a direct test involving the statistics of free boundary spans.

[Derivation and results](proof.md) · [Reproduction script](verify.py) · [Run output](check.txt) · [Research record](log.md)

## Reproduction

Run `python3 verify.py` with NumPy and SciPy. The script contains approximate marker centers from Fig. 5, fits four rate laws, perturbs coordinates and generates 120,000 independent obstacle configurations. No external files or network access are required. The figure and its fitted line are not redistributed.

## References

- [Chason et al., Significance of Nucleation Kinetics in Sn Whisker Formation, Fig. 5 and Eqs. (1)–(7)](https://link.springer.com/content/pdf/10.1007/s11664-014-3379-8.pdf)
- [NIST, Lead-Free Surface Finishes for Electronic Components, Tin Whisker Growth](https://www.nist.gov/programs-projects/lead-free-surface-finishes-electronic-components-tin-whisker-growth)

Text and original data CC BY 4.0. Code Apache-2.0. Source materials remain under their respective terms.
