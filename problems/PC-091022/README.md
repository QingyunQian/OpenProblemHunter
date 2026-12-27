# PC-91022 · Two-scale quaternion comparison and a smooth robust loop below 14.590748

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91022) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

Using the proposers' ordinary angle comparison, 12.002 < L_all <= L_sym < 14.590748. The upper bound is independent of that comparison and holds even with smooth periodic directions.

Adding a constant drift along the half-turn axis gives 2 arccos(-f(z)) <= sqrt((T-z)^2 + pi^2) for any robust control. Stationarity cancels a cross term in its spherical energy. For the opposite bound a rotating-frame formula and four-variable contraction certify a symmetric loop, improving also on the reported 32-segment numerical trial.

## Reproduction

Run `python3 verify.py` with Python 3.9 or later. The [captured output](trace/check.txt) checks the lower comparison arithmetic and all four contraction rows. The angles and increments are embedded in the verifier.

The equality of the two infima is still open. The ordinary comparison is explicitly an external mathematical input for the lower number. The feasibility proof uses no such input.

## Sources

[Problem and baseline #9028](https://github.com/OpenRSI-Foundation/physics-commons/issues/9028), [Zhang and Cui, rolling loops, sections 2–11](https://github.com/DelicateNorman/robust-rolling-loops/blob/15c21309465667dee336e3c44b4e471ab057e67a/proof.pdf).
