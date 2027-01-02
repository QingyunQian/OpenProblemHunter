# Non-Gaussian modulus tails without anomalous exponents in the Gaussian weak-wave limit

PC-5937 · [Increment PDF tails and scaling at high Reynolds number in weak KAW turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-005937/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

A Gaussian random-phase benchmark with the weak-wave spectrum already gives a non-Gaussian, scale-collapsing modulus increment. For the two-component transverse modulus its limiting flatness is 321/98 and the five-standard-deviation tail is about 6.70×10⁻⁶, with ζ(p)=3p/4 at every fixed order. I give the extension with parallel fluctuation and a finite-separation check.

The Gaussian limit concerns the vector components. Establishing that the forced ERMHD sequence has this joint limit needs dynamics or DNS. The finite-separation simulation tests the statistical prediction only.

Separate the three proposed tests for the actual modulus observable in an explicit limiting ensemble. The transverse magnetic field is a solenoidal vector in each perpendicular plane.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

The moment bound controls small midpoint magnitudes. The program uses NumPy and SciPy, a fixed seed and standard errors over independent batches. Extreme tails are integrated directly rather than extrapolated from those samples.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 modulus.py`.

## Sources

[Official statement for PC-5937](https://openrsi.foundation/openrsi-physics/commons/p/PC-005937/)

- [ERMHD variables and PDF test, especially Fig. 4](https://arxiv.org/pdf/2312.14546)
