# The indicator ramp requires a broad interface distribution under direct intermittency mixing

PC-1632 · [Physical origin of the outer linear ramp of the log-indicator function in zero-pressure-gradient turbulent boundary layers](https://openrsi.foundation/openrsi-physics/commons/p/PC-001632/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Inverting the full outer fit gives required free-stream fractions 0.00614, 0.10993 and 0.31366 at Y=0.15, 0.30 and 0.45. No Gaussian interface law can attain these three values even with arbitrary shift and scale. A distribution-free moment optimization gives a minimum interface coefficient of variation near 0.1747 on the sampled constraints and an independent velocity-variance test.

A test of direct occupancy alone, using the published smooth fit as the target. The moment comparison is sensitive to fit errors and interface definitions. Entrainment may also change the velocity on the turbulent side.

Invert the published ramp for the interface statistics that would produce it by mixing an unchanged logarithmic turbulent velocity with free-stream fluid. Test the width requirement without identifying different outer-thickness conventions.

## Remove the unknown free-stream constant

Use the fitted indicator $I$ in (4.1)–(4.2) of Monkewitz and Nagib, with $b=0.11$, $a=1/0.384$. Let the turbulent conditional velocity be the log law anchored to the profile at $b$ and the nonturbulent one the constant free-stream value. If the two states are separated by a random single height $X$, the required free-stream fraction is its CDF. In friction units put
$$
 D(Y)=\int_Y^\infty I(t)\,dt/t,\qquad
 G(Y)=\int_b^Y [I(t)-a]\,dt/t .
$$
Then the conditional velocity difference is $D+G$ and
$$
 F_X(Y)=G/(D+G),\qquad \mathrm{Var}(u^+|Y)\ge GD .
$$
The second statement is the between-state variance. In particular the required variance at 0.45 is at least 4.39. It can be compared independently of the height extraction algorithm. In the ideal linear segment $G=7.7[Y-b-b\log(Y/b)]$, so the required onset of occupancy is quadratic with coefficient $7.7/[2bD(b)]$. A density turning on with a nonzero jump there would give the wrong onset.

## Quantitative shape and width tests

Numerical integration of the full smooth fit gives the three fractions in the summary. Their normal quantiles are about $-2.5042,-1.2269,-0.4855$. They would have to be collinear. In fact the first two predict 0.5201 at the third height. This test is insensitive to a constant rescaling of thickness. Even without normality there is a minimum spread.

Given CDF values on a grid form bins of masses $p_i$ on intervals $J_i$, with the final interval open to infinity. For a positive height,
$$
 \min_{h>0}\mathbb E(1-X/h)^2
 =\frac{\mathrm{CV}^2}{1+\mathrm{CV}^2}.
$$
For fixed $h$ the least loss compatible with the bin masses places them at $x_i$ equal to the projection of $h$ onto the closed bins, taking an infimum for open endpoints. Within each possible bin of $h$, omit that bin (zero cost). The other $x_i$ are fixed, so clip $h=\sum p_ix_i^2/\sum p_ix_i$ to the candidate interval and take the smallest loss. With pointwise CDF tolerance $r$ move cumulative masses down by $r$ at grid points left of $h$ and up by $r$ to its right, clipped to $[0,1]$. This minimizes the loss for that $h$ since it decreases up to the containing bin and increases thereafter. The code minimizes over all such candidate distributions, each itself feasible.

For $Y=0.115,0.120,\ldots,0.450$ the minimum CV is approximately 0.17471. With 0.005 or 0.01 absolute CDF uncertainty it drops to 0.16749 or 0.16104. Table 3 of the comparison source lists a value 0.17 for Chauhan et al. at friction Reynolds number 14,500. This is close enough that rounding and interface choices matter. I do not interpret this as a statistically significant exclusion. The quantile test is a stronger shape restriction on a particular family.

## Reynolds-number implication

An invariant outer indicator over the fitted range **including the outer deficit integral** requires an invariant occupancy curve in these coordinates under this mechanism. If the interface law varies, it cannot by itself preserve the ramp unless the conditional velocities also change. At fixed $D$, a measured fraction $F$ would require an excess on the turbulent side of $G-FD/(1-F)$, giving a direct residual profile for a conditional velocity test. The calculation does not infer a trend in $Re_\tau$ from the pooled fit.

## Verification

Use NumPy and SciPy. The integral is cut at 4, with a reported check on the last unit. The smooth cutoff error beyond 4 is negligible since both logarithmic softplus terms differ from their asymptotes by exponentially small remainders. The moment bounds are numerical on the indicated grid.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 invert.py`.

## Sources

[Official statement for PC-1632](https://openrsi.foundation/openrsi-physics/commons/p/PC-001632/)

- [Indicator fit and data conventions, Fig. 7 and equations 4.1–4.2](https://doi.org/10.1017/jfm.2023.448)
- [Interface-height comparisons, Table 3](https://iopscience.iop.org/article/10.1088/1742-6596/3173/1/012026)
