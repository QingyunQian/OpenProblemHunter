# PC-5753 · The width tension is concentrated in the heavy component, with a lifetime-anchored acceptance test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Multi-sigma experimental tension among ATLAS, CMS, and LHCb determinations of Gamma_s and Delta Gamma_s in B_s^0 -> J/psi K^+ K^-](https://openrsi.foundation/openrsi-physics/commons/p/PC-005753/)

**Partial result**

For the stated ATLAS combination and LHCb Run 2 inputs, the ΓH contrast exceeds 3.36 standard errors for any within-experiment width correlation, assuming independent experiments. A lifetime-only fit gives ΓH=0.61254 ± 0.00421 ps⁻¹. The ATLAS and CMS shifts required in a heavy-component efficiency-slope model correspond to approximately 9.8% and 4.7% relative efficiency deficits at 4 ps.

An inverse nuisance test with published summaries. It identifies a specific component and required bias scale without establishing that the experiments actually have this efficiency error.

## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005753/)

[ATLAS](https://arxiv.org/pdf/2001.07115), [CMS](https://arxiv.org/pdf/2412.19952), [LHCb](https://arxiv.org/pdf/2308.01468), [HFLAV PDG 2026 lifetime tables](https://hflav-eos.web.cern.ch/hflav-eos/osc/PDG_2026/).
