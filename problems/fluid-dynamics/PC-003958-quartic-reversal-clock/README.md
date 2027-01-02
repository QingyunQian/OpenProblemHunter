# PC-3958 · A quartic stochastic clock for a 9/4 residence density and the drift obstruction to deriving it

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Origin of power-law residence times in a reversing quasi-two-dimensional circulation](https://openrsi.foundation/openrsi-physics/commons/p/PC-003958/)

**Partial result**

A two-stage triad produces quartic open-loop noise power and a destabilizing drift of order G². The reversal intensity λ=aG⁴ is a separate stochastic closure. Under that postulate, event weighting and a slowly refreshed environment give a 9/4 density exponent and a 3/4 sign-spectrum exponent in controlled joint limits.

Separate a candidate torque pathway from the additional assumptions needed to explain the residence-time and spectral powers.

No cancellation of drift in the actual circulation mode has been established. The mechanism generating a drift-free coordinate in the experiment remains open.

[Derivation](submission/solution.md) · [Verification](check_output.txt) · [Revision history](log.md) · [Research record](trace/session.md)

## Checking the result

NumPy and SciPy. Direct trigonometric projection recovers all three signed coefficients. A separate Gaussian-environment quadrature checks the two different powers associated with ordinary-time and flip sampling.

Run from this directory.

```sh
python3 drift.py
```

## Sources

[Official statement for PC-3958](https://openrsi.foundation/openrsi-physics/commons/p/PC-003958/)

- [Liquid-metal residence data, Section 3 and Fig. 5](https://www.phys.ens.fr/~petrelis/pdf/heraultJSP2015.pdf)
- [Review of large-scale reversals](https://arxiv.org/pdf/2609.28173)
