# A single-hexagon vacancy-limit Kerr example with off-resonant marker crossings

A finite six-site nonlinear eigenmode and a comparison to a literal vacancy. This is a single-hexagon vacancy-limit example without a two-dimensional interior bulk.

The occupied flake has two off-resonant marker transitions along a line. At the certified probes the same signatures arise on deleting one site. The nonlinear energy is above the clean band, where triviality is automatic.

## Model and self-consistency

Use one regular unit circumradius hexagon of the honeycomb with open ends, indexing its sites by $`j=0,\ldots,5`$ in increasing angle $`\pi j/3`$. Use nearest hopping one and Haldane second hopping $`H_{j,j+2}=i\sqrt3/2`$, $`H_{j,j-2}=-i\sqrt3/2`$ cyclically. These are the two opposite turn signs along two successive bonds of the hexagon. There is no sublattice mass. Denote this matrix by $`H_0`$ and use $`g=10000`$. Fix the component at site zero to one and write $`\psi=(1,v)`$. In the same splitting put

```math
H_0=\begin{pmatrix}0&u^\dagger\\u&B\end{pmatrix}.
```

The following convergent series prescription specifies the stationary vector to arbitrary precision. Start at zero and iterate

```math
v\mapsto \frac{u+Bv+g\,\operatorname{diag}(|v|^2)v}{g+u^\dagger v}.
```

In max norm on the closed ball of radius $`r=2/g`$, the numerator is bounded by $`1+4r+gr^3`$, and the denominator below by $`g-4r`$ since every absolute row sum is below four. Thus the ball maps inside itself. Its Lipschitz constant is at most

```math
\frac{4+3gr^2}{g-4r}+\frac{4(1+4r+gr^3)}{(g-4r)^2}<1/1000 .
```

The fixed point gives the requested exact stationary equation with energy $`E_{\rm NL}=g+u^\dagger v`$, necessarily real by Hermiticity. More than $`1/(1+5r^2)`$ of the intensity is on one site (strict interior). For unit normalization absorb $`\|\psi\|^2`$ into $`g`$.

## Why the mode itself is trivial

The occupied matrix differs from $`H_*=H_0+g|0\rangle\langle0|`$ by norm at most $`gr^2=1/2500`$. On the site-zero orthogonal complement its compression has largest eigenvalue below five. Thus $`E_{\rm NL}>9999`$ is the top eigenvalue, also above the entire clean band. At any energy strictly above the top eigenvalue the diagonal blocks of the localizer have opposite definite signs. The Schur complement gives equal positive and negative counts for **any** probe coordinates. At equality continuity from above gives marker zero wherever invertible. This proves the required statement at the nonlinear mode energy globally.

## Off-resonant certificate

Put $`\eta=3/4`$, $`E=-6/5`$, probe $`(x,0)`$ and use the Pauli order of the question. In the upper spinor block the Hamiltonian is $`H-EI`$, the lower block is its negative and the lower-left diagonal entries are $`\eta(e^{i\pi j/3}-x)`$. Denote the half-signature by $`m`$. The following checks use $`H_*`$ before the tiny tail correction.

| Hamiltonian | $`x`$ | $`m`$ | gap greater than |
|---|---|---|---|
| clean | all $`j/8`$ for $`-2\le j\le4`$ | 0 | $`1/10`$ |
| $`H_*`$ | $`-1/4`$ | 0 | $`1/20`$ |
| $`H_*`$ | $`0,1/8`$ | $`-1`$ | $`1/20`$ |
| $`H_*`$ | $`3/8`$ | 0 | $`1/20`$ |
| $`H_*`$ | $`1/2`$ | 0 | $`1/10`$ |

These are reproducible rational certificates. For each row subtract, then add, the stated radius times identity and eliminate by consecutive diagonal Schur complements. All scalar pivots are nonzero, and in both calculations the positive count is $`6+m`$. All entries lie in $`\mathbb Q(\sqrt{-3})`$. The attached code includes the arithmetic and each pivot test. Equality of the endpoint counts for the shifted matrix excludes every eigenvalue in the closed gap interval.

The clean localizer is Lipschitz in $`x`$ with constant $`3/4`$, so its gap on the entire segment is at least $`1/10-3/64`$. The stationary tail correction costs at most $`1/2500`$ in occupied gap and changing energy costs its absolute change. Hence for all $`|E+6/5|\le1/50`$ the stated markers at the test points persist, with open neighborhoods. There must be a gap closing on each side of the occupied central patch, whereas no clean crossing exists along this segment. To check energy selectivity the code also verifies zero for both systems at the center at energies $`-8/5`$ and $`-1`$.

## A bound explaining the vacancy interpretation

At each listed off-resonant probe reorder the two localizer entries at site zero together. For the surrogate $`H_*`$ their block $`J`$ has eigenvalues $`\pm\sqrt{(g-E)^2+\eta^2(1-x)^2}`$. The coupling $`V`$ to the other ten entries has $`\|V\|^2=\|u\|^2=2+2(3/4)=7/2`$ because the two spinor copies have disjoint hopping columns. If $`L_{\rm del}`$ is the ten-dimensional localizer after deleting the site, the Schur complement is $`L_{\rm del}-V^*J^{-1}V`$. Its inverse is a compression of the inverse of the original twelve-dimensional matrix. Its gap is thus at least the original certified gap, and the removed block has zero signature. The Schur correction is at most $`7/(2g)`$ for these negative probe energies, less than the smallest tabulated occupied gap minus $`1/50`$. Hence at those table points throughout the central window the true Kerr matrix, the large onsite surrogate and the literal deletion all have equal marker. This explains the finite effect without suggesting a bulk interpretation.

## Context and sources

In response to the [review of #6624](https://github.com/OpenRSI-Foundation/physics-commons/issues/6624), I narrow the claim and add a quantitative deletion comparison. The question comes from nonlinear spectral localizers and soliton-induced topology. The construction below uses a bounded fixed-point ball and exact shifted inertias, so there is no spectral decision based on the tolerance of a nonlinear solver.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5029) · [arXiv 2307.08374](https://arxiv.org/abs/2307.08374) · [arXiv 2404.09560](https://arxiv.org/abs/2404.09560)
