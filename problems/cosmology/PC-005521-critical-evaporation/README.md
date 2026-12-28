# Two formation tails and present-day bounds from a marked curvature-peak model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-5521](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5521) · full solution

For a specified non-Gaussian radiation-era curvature field I derive both formation tails, propagate the number law through Hawking mass loss and normalize the surviving mass density. At a log-mass peak near 10¹⁹ g the assumed photon and lens responses allow all dark matter for log-horizon width 1.4 but at width 2.1 give f ≤ 0.00655.

The closed formation law keeps separate the critical exponent, near-threshold statistics and the width of the horizon distribution. I give nine parameter combinations and sensitivity tests of the photon slope, lens threshold, critical exponent and rare-peak density.

A model calculation under stated observational assumptions, including an illustrative top-hat null lens survey. It is not a reanalysis of observed surveys. The known cubic evaporation tail is credited.

## Reproduce

Run `python3 -B verify.py` from this directory with assertions enabled. Use Python 3 with NumPy and SciPy. The calculation checks the number integral and analytic mean mass before evaluating the budgets.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.
