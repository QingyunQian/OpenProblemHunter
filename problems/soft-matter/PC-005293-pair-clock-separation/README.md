# An exact window-dependent separation test for the pair minimum and the fitted pole

PC-5293 · [Do the pair-relaxation minimum and fitted mode-coupling crossover track the same scale?](https://openrsi.foundation/openrsi-physics/commons/p/PC-005293/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

For any temperature grid I derive the sharp log-time perturbation needed to change the fitted pole between two prescribed values with amplitude and exponent free, leaving the entire pair-ratio curve invariant. At the CuZr central estimates, for exponent two the factor falls from 1.187 to 1.025 when a 15% test window starts at 1000 K instead of 910 K. The tabulated intervals alone leave at least 79 K gap for CuZr when treated as boxes.

The windows are sensitivity experiments with the published poles. Raw trajectories, fit residuals and minimum brackets would be needed to attribute a common mechanism in the three liquids. The clock construction does not assert a temperature-dependent mass in the source simulations.

Structural identifiability of a common temperature, the sensitivity to temperature sampling and fitting windows, and what can be inferred from the three reported offsets.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

Reproduce with Python 3 and the standard library. The program evaluates both the stationary point and discrete grids, includes the endpoints, and reports the multiplicative envelope exp(radius) for a stated illustrative exponent. Run python3 verify_windows.py for an independent decimal optimization and a check that the values quoted in the manuscript correspond to the correct windows.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 windows.py`.

## Sources

[Official statement for PC-5293](https://openrsi.foundation/openrsi-physics/commons/p/PC-005293/)

- [Pair and single-particle relaxation, fit prescription and Table 1](https://arxiv.org/pdf/2506.06957)
