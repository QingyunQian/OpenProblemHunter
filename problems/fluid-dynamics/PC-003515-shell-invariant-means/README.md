# PC-3515 · Unique finite-energy stationary law and a quantitative inertial limit of signed multiplier averages

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Shift invariance of stationary inertial-range multipliers in a scalar shell model](https://openrsi.foundation/openrsi-physics/commons/p/PC-003515/)

**Partial result**

For every positive noise strength and diffusivity the infinite forced system has a unique invariant probability on ℓ², with almost surely well-defined multipliers. The ratio of adjacent stationary means converges to (√(c²+4/a)−c)/2, where a=λ^(2/3) and c=ε²(1+1/a)/2, uniformly on fixed translated inertial blocks. I give a bound that isolates the slowly damped shell parity effect.

This settles existence and a signed, amplitude-weighted statistic. It does not establish the question's unweighted block convergence.

## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003515/)

[Multiplier formulation and perturbative background](https://arxiv.org/pdf/2605.26359).
