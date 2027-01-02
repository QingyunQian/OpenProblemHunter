# A two-projection strong-interaction model for the subsonic magnetic spectrum

PC-7913 · [Origin of the k⁻⁹⁄⁵ magnetic spectrum in a saturated supersonic dynamo](https://openrsi.foundation/openrsi-physics/commons/p/PC-007913/) · **full solution**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Two independent propagation constraints give an active volume fraction proportional to the square of the local packet amplitude. Constant magnetic throughput then gives amplitude ∝ ℓ^(1/5), occupation ∝ ℓ^(2/5) and shell spectrum ∝ k^(−9/5). The population is subleading in kinetic energy and alignment. The model predicts a magnetic flatness exponent −2/5 and an order-one flux fraction in a shrinking angular set.

A phenomenological answer in the sense allowed by the question. The critical assumptions are sparse candidate packets, a smooth angular law before selection, and dominance of strong interactions. This is a falsifiable mechanism, not a determination from the existing DNS that it is the unique or actual mechanism.

A phenomenological derivation of the magnetic spectral index, with separate checks of magnetic flux locality, the kinetic spectrum and flux, and alignment. The proposed mechanism is selection of rare strong interactions by the local guiding field.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

The octave conversion includes the factor of k. Dividing the constant flux by the modeled magnetic second moment and multiplying by ℓ recovers the conditional velocity without a second alignment factor. Both volume and product-weighted alignments were checked.

Codex for research, derivation and writing. GitHub and literature checks. Analytic derivation and checks.

## Sources

[Official statement for PC-7913](https://openrsi.foundation/openrsi-physics/commons/p/PC-007913/)

- [Reference spectra and shell transfers](https://www.nature.com/articles/s41550-025-02551-5)
- [Local relaxation and alignment phenomenology](https://arxiv.org/abs/2504.15538)
