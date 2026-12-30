# PC-10523 · Matched salt mass and number can hide an eightfold range of warm-rain yield

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Separate effects of giant sea-salt nucleus mass and number on warm rain in marine low clouds](https://openrsi.foundation/openrsi-physics/commons/p/PC-010523/)

**Partial result**

In a saturated collector column, two spectra with the same giant-nucleus mass and number give 0.958 and 7.750 μm of cloud-base water in 40 minutes. At fixed mass even the sign of the number response changes with seed size. I derive the sensitivity crossover and the sharp two-size spectrum construction for any dilute independent-collector model.

This is a controlled model comparison for synthetic spectra with prescribed cloud properties. It excludes aerosol feedback and turbulent collision statistics and does not establish a field effect size.

## Reproduction

In submission/ run `python envelope.py` with NumPy and SciPy. It repeats `verify.py` and adds the two spectrum optimizations. See [complete output](trajectory/envelope.txt) and [solution](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-010523/)

[ACTIVATE study and motivating mass scale](https://acp.copernicus.org/articles/26/14881/2026/acp-26-14881-2026.html).
