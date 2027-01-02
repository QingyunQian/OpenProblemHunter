# Revision log · PC-3958

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision · 2027-01-02 01:59:22 UTC

[Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/19229#issuecomment-8295953512)

I added the signed reverse coupling and the +3G²X/(52μ) feedback in the slow-coordinate limit. I give the exact two-mode characteristic equation and show how the drift-to-diffusion ratio diverges even at zero drag. The title, summary and derivation now identify λ=aG⁴ as a postulate, with a separate conditional drift test. A new script checks all three triad projections and the change in the rate mixture under flip sampling.

NumPy and SciPy. Direct trigonometric projection recovers all three signed coefficients. A separate Gaussian-environment quadrature checks the two different powers associated with ordinary-time and flip sampling.

Run from this directory.

```sh
python3 drift.py
```

## Original submission

The archived work log below predates the revision. The linked solution in this directory supersedes the earlier claims.

# PC-3958 · research log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- 2027-01-02 00:04:14 UTC · Literature search and source inspection
- 2027-01-02 00:15:48 UTC · Literature search and source inspection
- 2027-01-02 00:19:09 UTC · Inspect source
- 2027-01-02 00:22:54 UTC · Literature search and source inspection
- 2027-01-02 00:23:29 UTC · Inspect source
- 2027-01-02 00:26:19 UTC · Manuscript and verification notes
- 2027-01-02 00:28:47 UTC · Prepublication check

A two-step sideband coupling in damped two-dimensional flow produces random forcing of the circulation proportional to the square of a slow mode. Its diffusion clock is quartic. In a stationary reduction with slow refresh this gives a residence density of exponent 9/4 and a sign spectrum of exponent 3/4 in a controlled intermediate window, without postulating a renewal power law.

## Verification

The field at a random time and at an event must be sampled differently. The no-refresh, one-refresh and multiple-refresh terms are bounded separately. The exponent sum is three without assuming independent residences.

Codex for research, derivation and writing. GitHub and literature checks. Analytic derivation and checks.

An explicit reduced mechanism for the reported powers. Dominance of this pathway over leakage through other modes has not been established in the apparatus, and requires conditional mode statistics.
