# PC-11241 · Path-dependent multiplication thresholds in a one-zone magnetar cascade

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can magnetic pair supply limit a quasi-steady magnetar twist?](https://openrsi.foundation/openrsi-physics/commons/p/PC-011241/)

**Partial result**

For 50% recycling and a 5×10¹⁴ G polar field the effective condition is ηNY ≈ 1. Extending the conversion path from 0.15 to 2 stellar radii at resonant length 0.03 R moves the numerical root from 0.561 to 1.196 rad. Changing the resonant length from 0.01 to 0.30 R at conversion length 0.25 R moves it from 0.562 to 1.021 rad.

This is a parametric multiplication test on one self-similar flux tube. Neither length is predicted. There is no appreciable feedback of the demanded current on the supply in this closure. A physical twist limit remains open.

## Additional checks and scope

The two length scales are free inputs. Write $hR$ for the resonant length, replacing .03 by $h$ in $N$, and $\ell R$ for the ray horizon. The computed root solves $\eta\max_\gamma[N(h)Y(\ell)]+n_s/n_d=1$. At fixed geometry the optimum product scales linearly with $h$. Thus, wherever the maximum is positive, the critical $h$ is $.03(1-n_s/n_d)/[\eta\max N(.03)Y(\ell)]$ for $n_s<n_d$.

|fixed input|varied values in R|root angles (rad)|
|---|---|---|
|h = 0.03|ℓ = .15, .25, .35, 1, 2|.561, .751, .849, 1.083, 1.196|
|ℓ = 0.25|h = .01, .015, .03, .10, .30|.562, .640, .751, .906, 1.021|

The columns in control.txt are ℓ, h, p, angle, angle omitting the seed term, and seed ratio at the root. At (.25,.03), $n_s/n_d=0.0005911$ and removing it changes 0.751315 to 0.751228 rad. Omitting the ratio tests unit gain, without asserting spontaneous ignition with no seeds. Long rays test extrapolation of this closure. A physical ray escape criterion, voltage feedback and transport between flux surfaces would be needed to select the lengths.



## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011241/)

[Twisted magnetosphere geometry and opacity background](https://arxiv.org/pdf/2210.00104).


For the extra tests run python3 control.py at the root of this problem directory. Compare control.txt. Parameters and column order are explicit in the script.
