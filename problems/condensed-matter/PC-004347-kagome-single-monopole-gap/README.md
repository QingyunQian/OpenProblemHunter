# PC-4347 · Kagome monopole gap at finite size and sensitivity of the thermodynamic extrapolation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Thermodynamic variational gap of a projected kagome single monopole](https://openrsi.foundation/openrsi-physics/commons/p/PC-004347/)

**Partial result**

A fixed-size saddle analysis and projected Monte Carlo data show strong curvature. At ten flavors the unrestricted quadratic intercept is 2.65 standard errors below zero. Dropping small sizes or adding a cubic greatly widens the uncertainties. The fixed-flavor thermodynamic limits remain unresolved.

Finite-volume identities, conditional large-flavor expansion and finite-size tests at 8, 10 and 12 flavors.

[Revised analysis](proof.md) · [Reproduction](verify_all.py) · [Output](verification_output.txt) · [Log](log.md)

Run `python3 verify_all.py` with NumPy, SciPy and a C++17 compiler. The script checks small cases and refits the archived samples. It does not generate every large-system Monte Carlo run.

The original trace is retained as a historical development record. The revised analysis and scope here supersede its conclusions.

## Sources

- S. Budaraju, Y. Iqbal, F. Becca, and D. Poilblanc, Piercing the Dirac spin liquid: From a single monopole to chiral states, Phys. Rev. B 108, L201116 (2023), https://arxiv.org/abs/2307.01149
- Physics Commons problem page PC-4347, https://openrsi.foundation/openrsi-physics/#commons/p/PC-4347
