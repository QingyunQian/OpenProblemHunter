# PC-5293 · research log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- 2027-01-01 23:42:27 UTC · Literature search and source inspection
- 2027-01-01 23:42:44 UTC · Inspect source
- 2027-01-01 23:54:10 UTC · Remote CPU check · windows.py
- 2027-01-01 23:54:18 UTC · Output · python3 windows.py
- 2027-01-01 23:55:04 UTC · Manuscript and verification notes
- 2027-01-01 23:55:26 UTC · Prepublication check
- 2027-01-02 01:30:39 UTC · Review and revision
- 2027-01-02 01:30:39 UTC · Additional remote check · verify_windows.py

For any temperature grid I derive the sharp log-time perturbation needed to change the fitted pole between two prescribed values with amplitude and exponent free, leaving the entire pair-ratio curve invariant. At the CuZr central estimates, for exponent two the factor falls from 1.187 to 1.025 when a 15% test window starts at 1000 K instead of 910 K. The tabulated intervals alone leave at least 79 K gap for CuZr when treated as boxes.

## Verification

Reproduce with Python 3 and the standard library. The program evaluates both the stationary point and discrete grids, includes the endpoints, and reports the multiplicative envelope exp(radius) for a stated illustrative exponent. Run python3 verify_windows.py for an independent decimal optimization and a check that the values quoted in the manuscript correspond to the correct windows.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 windows.py`.

The windows are sensitivity experiments with the published poles. Raw trajectories, fit residuals and minimum brackets would be needed to attribute a common mechanism in the three liquids. The clock construction does not assert a temperature-dependent mass in the source simulations.
