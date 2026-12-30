# PC-16131 · When three-dimensional elastic kicks suppress the slow loss tail

**Partial result.** The inverse-cube kernel alone does not decide sufficiency. At A = 15 and B = 21 in the first-shell model, reducing the source gap from 16 to 0.1 changes the no-reset spectral weight below 0.1 from zero to 0.5430. Suppression of the tail is conditional on fast sources. No source statistics or amplitude are inferred for a particular liquid.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-016131/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The inverse-cube elastic law alone permits opposite outcomes even at the same structural time, intrinsic barrier distribution and source dynamics. For a stationary three-dimensional model a rate-moment bound forces a slow loss component in the weak case. A spectral-gap bound removes it in the strong case without a collective stress reset. Both statements hold uniformly in the range of the elastic interaction.

Run `python3 -B verify.py` with NumPy. It computes all-range bounds, lattice sums and a finite-shell spectrum with and without an additional reset. The result addresses sufficiency under the question's inputs. Deciding the mechanism of a particular liquid requires its local elastic amplitudes and temporal statistics.

## Sources and scope

- [Dyre, Solid-that-flows picture of glass-forming liquids](https://arxiv.org/pdf/2311.14460), discussion of elastic facilitation and competing stress relaxation.
- [Gao et al., Unified percolation scenario](https://arxiv.org/pdf/2411.02922), Fig. 6, on the link between percolation and the main loss process.
- [Costigliola, Hecksher and Dyre, Glass-forming liquids need facilitation](https://rucforsk.ruc.dk/ws/portalfiles/portal/104491551/2024_PNAS_121_e2408798121.pdf) for the high-barrier cutoff question.

Text and data CC BY 4.0. Code Apache-2.0.
