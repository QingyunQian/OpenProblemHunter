# PC-10523 · Window dependence and fixed-moment ambiguity in a dilute warm-rain model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Separate effects of giant sea-salt nucleus mass and number on warm rain in marine low clouds](https://openrsi.foundation/openrsi-physics/commons/p/PC-010523/)

**Partial result**

In a 2400 s dilute collector column two sparse spectra at matched mass and number yield 0.958 and 7.750 μm. At 8000 m⁻³ the number response changes sign with observation time. Denser single-size cases at 0.18, 0.22 and 0.56 cm⁻³ and 6 µg m⁻³ yield zero rain by 2400 s in the specified column.

The shape construction concerns independent collectors with a fixed background. The sparse grid spans 0.0005–0.032 cm⁻³. Its 40-minute ordering and magnitude cannot be extrapolated to observed GCCN populations.

## Additional checks and scope

The 2400 s cutoff is an observation window. At H = 600 m, L = 0.8, B = 50, M = 1 µg m⁻³ and N = 8000 m⁻³, vary each input independently by factors 0.9 and 1.1. The 0.25 s integration gives the following log secants.

|end (s)|water (μm)|mass|number|
|---:|---:|---:|---:|
|1800|0.12221|5.19509|−4.06251|
|2100|0.62139|3.64990|−2.61856|
|2400|2.46884|3.36872|−2.34643|
|3600|17.82531|0.19015|0.81051|
|4800|17.82531|0.19015|0.81051|

These finite differences use symmetric percentage changes in each control, unlike the reciprocal number perturbations in the earlier table. Their sum need not equal the differential identity. Earlier first arrival matters strongly near the cutoff. Once the available height has been traversed, extending the window stops changing the amount. At the two ACTIVATE mean concentrations highlighted in the review and the cited Dziekan concentration, holding mass at 6 µg m⁻³ for all three synthetic tests, the corresponding yields in order 0.18, 0.22, 0.56 cm⁻³ are zero through 2400 s (log responses undefined), then 14.75, 2.46, 0 μm at 3600 s. These are model controls, with no claim that the field spectra are monodisperse or have this common mass. See control.txt for both time steps and all cutoffs.



## Reproduction

In submission/ run `python envelope.py` with NumPy and SciPy. It repeats `verify.py` and adds the two spectrum optimizations. See [complete output](trajectory/envelope.txt) and [solution](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-010523/)

[ACTIVATE study and motivating mass scale](https://acp.copernicus.org/articles/26/14881/2026/acp-26-14881-2026.html).


For the extra tests run python3 control.py at the root of this problem directory. Compare control.txt. Parameters and column order are explicit in the script.
