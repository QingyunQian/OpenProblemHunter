# PC-13153 · A Poisson limit for weak contacts and a finite-dimensional obstruction for steepest compression

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Geometric marginality of jammed states in the random Lorentz gas](https://openrsi.foundation/openrsi-physics/commons/p/PC-013153/)

**Partial result**

For a uniformly counted stable Poisson vertex the point process of d times the mean-normalized forces converges to a Poisson process of intensity 2/π. Reaching the proposed weakest-force scale d^(−1/1.4231) with positive probability requires a stretched-exponential concentration of endpoint weights relative to uniform vertices. For steepest radius ascent at every fixed d≥2 I also obtain a linear lower tail for the minimum, excluding a positive pseudogap exponent down to zero.

The Palm law, change-of-measure obstruction and finite-dimensional basin argument are analytic. They do not determine the typical large-d exponent of the greedy trajectory ensemble.

## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013153/)

[Algorithm and numerical force comparison](https://iris.uniroma1.it/bitstream/11573/1760556/1/Folena_The-geometry_2025.pdf).
