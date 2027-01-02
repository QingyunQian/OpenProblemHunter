# PC-3176 · research log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- 2027-01-02 01:01:07 UTC · Literature search and source inspection
- 2027-01-02 01:01:49 UTC · Inspect source
- 2027-01-02 01:03:42 UTC · Literature search and source inspection
- 2027-01-02 01:04:09 UTC · Remote CPU check · flux_check.py
- 2027-01-02 01:04:18 UTC · Output · python3 flux_check.py
- 2027-01-02 01:05:21 UTC · Manuscript and verification notes
- 2027-01-02 01:10:14 UTC · Prepublication check

I obtain an exact filtered electron canonical-flux transport identity. With uniform local density bounds, bounded magnetic field and electron second moments and a uniform in-plane electron bulk Hölder exponent h>0, the rate over the specified 0.5 to 3 window is O((d_i/ℓ)^(h/(1+h))). No factor counts islands. A residual inequality tests what must fail for a positive plateau.

## Verification

Run python3 flux_check.py with NumPy. Two manufactured streams with different velocities transport their own labels. The derivative along the filtered velocity, evaluated independently by centered differences, agrees with the two kernel terms to below 2×10⁻¹⁰ in this test. This checks the quotient and signs in a one-coordinate reduction. The code also checks the scale balance at three exponents. It does not simulate the benchmark.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 flux_check.py`.

A conditional exclusion. The assumptions concern the evolved kinetic solution on the whole active interval and may fail at kinetic layers. They are not derived from the Harris initial state. No unconditional extrapolation of finite PIC data is claimed.
