# PC-5937 · research log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- 2027-01-02 00:04:17 UTC · Literature search and source inspection
- 2027-01-02 00:05:53 UTC · Inspect source
- 2027-01-02 00:33:20 UTC · Literature search and source inspection
- 2027-01-02 00:33:30 UTC · Remote CPU check · modulus.py
- 2027-01-02 00:33:45 UTC · Output · python3 modulus.py
- 2027-01-02 00:34:21 UTC · Manuscript and verification notes
- 2027-01-02 00:39:52 UTC · Prepublication check

A Gaussian random-phase benchmark with the weak-wave spectrum already gives a non-Gaussian, scale-collapsing modulus increment. For the two-component transverse modulus its limiting flatness is 321/98 and the five-standard-deviation tail is about 6.70×10⁻⁶, with ζ(p)=3p/4 at every fixed order. I give the extension with parallel fluctuation and a finite-separation check.

## Verification

The moment bound controls small midpoint magnitudes. The program uses NumPy and SciPy, a fixed seed and standard errors over independent batches. Extreme tails are integrated directly rather than extrapolated from those samples.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 modulus.py`.

The Gaussian limit concerns the vector components. Establishing that the forced ERMHD sequence has this joint limit needs dynamics or DNS. The finite-separation simulation tests the statistical prediction only.
