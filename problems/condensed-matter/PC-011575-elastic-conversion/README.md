# PC-11575 · Dependence of the boson-peak conversion test on the length proxy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011575/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14178#issuecomment-8210009975) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/423adc5f281952896557edfac4342664e0651fc5/problems/condensed-matter/PC-011575-elastic-conversion)

**Partial result.** At common endpoints the required Rayleigh variance ratios move from 5.05 and 3.01 to 1.24 and 1.35 with an Adam–Gibbs length. Only glycerol has a shear-variance series here.

Conditional on proxy choice, variance estimate and scattering regime. OTP shear fluctuations remain untested.

I include the alternative length relation of Voylov et al., recompute both endpoint requirements and separate variance from radius evidence.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with Python standard library and compare [check.txt](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-011575/)

- [Fragiadakis, Casalini and Roland, Eqs. (3)–(5) and Fig. 3](https://arxiv.org/pdf/1109.0167)
- [Novikov, Dobrynina and Zaitseva, Yenisei Photonics 2024, printed pp. 78–79, Fig. 1](https://efir.sfu-kras.ru/downloads/abstracts-yeph-2024-t1.pdf)
- [Voylov et al., accepted manuscript, Fig. 2 and Table 1](https://link.aps.org/accepted/10.1103/PhysRevE.94.060603)
- [Hong, dissertation, chapter 6 and Table 6.1](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=akron1272292766&disposition=inline)
- [Schirmacher and Ruocco, Sec. II B](https://arxiv.org/pdf/2009.05970)
- [Novikov, J. Chem. Phys. 161, 054501, journal abstract](https://pubmed.ncbi.nlm.nih.gov/39087539/)
