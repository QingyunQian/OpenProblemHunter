# PC-12542 · Sampling sensitivity of coronal-width collapse and an imaging nonuniqueness result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012542/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14315#issuecomment-8211475368) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/264022089db732764ae8a46efd0591d28604062b/problems/astrophysics/PC-012542-coronal-width-laws)

**Partial result.** In the 171, 193 and 211 Å samples, exact half scaling incurs empirical CDF gaps of at least 0.108, 0.194 and 0.138. But even samples drawn from the same fitted parent fail the central common-factor test in roughly 60%, 98% and 97% of independent trials, more often with grouped draws. This does not exclude population collapse. Distinct heating and remapping covariances can produce identical images.

The scale comparisons concern the nine archived histograms only. The population distributions and actual snapshot dependence are unresolved.

Breu et al. supply the synthetic histograms. Following the review I add a common-parent simulation with grouped sensitivity checks and a bin-robust empirical distance bound, and withdraw any population-scale exclusion.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy using the supplied [table](table.dat). See [results](check.txt). The original optional extraction is in [extract.py](extract.py). Grouped simulations use a fixed seed and 20,000 replications per setting.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-012542/)

[Breu et al., arXiv:2501.16293v1](https://arxiv.org/pdf/2501.16293), Figure 11 and §§2.3 and 3.1.6, supply the binned synthetic measurements and resolution definitions. [On the complex nature of coronal heating](https://arxiv.org/pdf/2512.17880) discusses magnetic connectivity, past heating and emitting versus current structures. The histogram reanalysis and equal-image construction address the limits of a single-scale interpretation.

Text and data CC BY 4.0. Code Apache-2.0.
