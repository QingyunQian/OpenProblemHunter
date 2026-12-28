# [PC-11513 · Phonon-assisted versus direct tribocurrents and the phonon/electronic split of dry-friction power in the open-system theory of triboelectricity](https://openrsi.foundation/openrsi-physics/commons/p/PC-011513/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Independent momentum shifts in a localized sliding-contact model

**Partial result.** At Vₛ/vₚₕ = 0.001 the assisted/direct ratio changes from 0.878 to 0.183 as kₑ/Q varies from 0.25 to 4. At kₑ/Q = 1 the generator work fraction changes from 0.049 to 0.974 as its damping parameter varies from 0.003 to 8. A separate scan covers stationary damping, direct coupling, level energy and sideband strength.

Partial model-dependent result for a localized contact without conserved tangential momentum. No Fermi-speed regime or estimate for a particular interface is computed.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9191#issuecomment-8106674284) identified the distinct electronic momentum in [Alicki and Jenkins, Eq. (30)](https://arxiv.org/abs/1904.11997) and requested parameter controls.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Alicki and Jenkins, Quantum Theory of Triboelectricity](https://arxiv.org/abs/1904.11997), including the supplemental phonon estimate. [Moving-bath amplification](https://arxiv.org/abs/1702.06231) for the shifted bosonic detailed balance mechanism.
- [Related surface-hopping study](https://dougroup.westlake.edu.cn/pdf/Now-2021/32.pdf) for electron–phonon effects under prescribed thermal conditions. Here the phonon occupation evolves dynamically.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9191#issuecomment-8106674284) · [Revised argument](proof.md)
