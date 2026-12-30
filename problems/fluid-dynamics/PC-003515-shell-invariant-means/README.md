# PC-3515 · Stationary well-posedness and uniform block control for the known signed shell ratio

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Shift invariance of stationary inertial-range multipliers in a scalar shell model](https://openrsi.foundation/openrsi-physics/commons/p/PC-003515/)

**Partial result**

[Mailybaev and Thalabard, Zero modes, Eqs. (29)–(30)](https://arxiv.org/pdf/2605.26359v2#page=4) already give the stationary mean recursion and its inertial root y = γ^(−3ζ₁), with γ = λ^(1/3) = √a. Substituting y in y²+cy=1/a identifies their positive root with the expression below. Here I prove well-posedness for positive diffusivity and noise, uniqueness of the invariant law on ℓ², and a quantitative finite-diffusivity estimate uniform on translated fixed blocks, including the parity transient.

The statistic weights ratios by the signed preceding amplitude. It gives no convergence theorem for the unweighted joint multiplier law.

## Additional checks and scope

The [revision request](https://github.com/OpenRSI-Foundation/physics-commons/issues/15484#issuecomment-8232583943) concerns priority. I also corrected the auxiliary backward sweep at its terminal shell. The omitted outgoing bond removes ε²/2 from the last drift coefficient, leaving ε²/(2a). The bulk recurrence is unchanged.

[Mailybaev and Thalabard, Zero modes, Eqs. (29)–(30)](https://arxiv.org/pdf/2605.26359v2#page=4) is the source for the recurrence and exponent. See also [u9lyfish’s independent review and further discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/15484#issuecomment-8233401603). The present claim concerns the construction and error estimate only.

## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003515/)

[Multiplier formulation and perturbative background](https://arxiv.org/pdf/2605.26359).
