# PC-90013 · Exact SSPRK(17,4) certificate checks

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

Run with Python 3.10+ and the standard library. All input files are checked offline. The self-test and the last two generators use the included `lehn_290.json`.

```sh
python3 -IS verify.py --self-test
python3 -IS verify.py --reference > rational.json
python3 -IS verify.py rational.json
python3 -IS verify.py --algebraic > quadratic.json
python3 -IS verify.py quadratic.json
```

The checker validates the eight exact order equations and the 171 SSP inequalities. It compares the **submitted feasible radius** with the rational reference $11256873/1000000$ from [#290](https://github.com/OpenRSI-Foundation/physics-commons/issues/290) by taking the exact sign of their difference. The JSON field `comparison` is `below`, `matches` or `exceeds` for a verified certificate. A rejection has `valid=false`, a reason and exit status 1. An unresolved sign is rejected. A single feasible radius does not determine the coefficient of the method or establish a new record. See also [the local optimality analysis](https://github.com/OpenRSI-Foundation/physics-commons/issues/456).

## Reference fixture

The numerical data in [lehn_290.json](lehn_290.json) are a reformatted instance of Walter Lehn's [exact certificate](https://github.com/xallace/physics-commons-p3/blob/7596edb9dfc7c70d8c9159515d8e30b818a00fca/certify_lower_bound.py) from [the benchmark data](https://github.com/xallace/physics-commons-p3/blob/7596edb9dfc7c70d8c9159515d8e30b818a00fca/submission/example_submission.json). All entries are exact integer or reduced fraction strings. The original matrix is truncated to its strict lower triangle. The weights come from `certify()["b_rat"]` with zero-based projection indices 2,4,6,8,10,12,14,16. The eight projected strings have lengths 1,077 to 1,798. The input limit is 4,096 characters per rational string and 1 MiB per file.

The same rational tableau passes at $11.256873$ and $11.2568736$. At $11.256874$ its first nontrivial row violates the row-sum constraint.

## Nonlinear regression

Use $\alpha=\sqrt2$ in $(1,2)$ and $e=10^{-90}$. Increase $A_{16,0}$ by $e\alpha$ in the full 17-stage reference. Only $c_{16}=t$ changes among the row sums. Since $c_0=(Ac)_0=0$, the vectors $Ac$, $A(c^2)$ and $A^2c$ are unchanged. The last column in the eight order equations changes by
$$
(0,d,2td+d^2,0,3t^2d+3td^2+d^3,(Ac)_{16}d,0,0)^T,\qquad d=e\alpha .
$$
Keep $b_{16}$ fixed. Solve the two rational systems for the constant and radical weight corrections at indices 2,4,6,8,10,12,14,15, then pass the resulting full input through the checker. The nonlinear terms use $d^2=2e^2$ and $d^3=2e^3\alpha$. Replacing the defining polynomial by $X^2-3$ leaves a nonzero third order-condition residual of $b_{16}e^2$. The self-test requires this specific rejection and verifies radii $11256873/1000000\pm10^{-8}\sqrt2$ on the original quadratic input.
