# Shell cancellation and a sign-changing helicity split for ABC sidebands

PC-3960 · [Short-time decorrelation of large-scale velocity modes in forced helical 3D turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-003960/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

For an isotropic solenoidal sideband covariance without off-diagonal correlations, the six-mode contribution to shell-averaged acceleration variance is identical for ABC and CBA at any separation. Yet ABC alone gives a signed acceleration imbalance of −r/(1+r²) in the axial shell for flat sideband power, reversing sign at leading order on the body diagonal. I give the exact missing terms needed to test persistence.

A conditional second-moment result. Actual sideband statistics, other triads and their interference, and shell energies must be measured to decide the large-box limit. The split concerns accelerations, not directly times.

Isolate the effect on short-time curvature of a triad containing one of the six strong forced modes. Test whether forcing polarization alone can explain different ABC and CBA shell times.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

The NumPy check constructs three-dimensional projected matrices directly for six integer shells and two forcing wavenumbers, sums both signs and checks the trace identity. It uses no helical formula for the signed output.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 sidebands.py`.

## Sources

[Official statement for PC-3960](https://openrsi.foundation/openrsi-physics/commons/p/PC-003960/)

- [Alexakis and Brachet, sparse forcing and interacting triads, section 4.1](https://arxiv.org/pdf/1812.06294)
