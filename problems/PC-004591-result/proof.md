# A linear entropy-circulation inequality and a finite-power efficiency deficit

Three-state engine on any of the allowed connected graphs, with no speed or variation budget on the two controls.

I give a controls-only constant $`C`$ for $`|\oint T\,dS|\le C L`$, prove that a uniform quadratic replacement fails, and combine it with a gap-span bound and positive-heat bound to constrain power and efficiency jointly.

## Reachability and dual norms

Write $`T_-,T_+`$ and $`\lambda_-,\lambda_+`$ for endpoints and $`u=(0,1,2)`$. Put $`m=\min_e a_e\exp(-\lambda_+/T_-)`$, $`K=\max_e a_e\exp(\lambda_+/T_-)`$, $`t_0=1/(2K)`$, $`\delta=e^{-1}(m t_0)^2/2`$. All edge rates lie between $`m`$ and $`K`$ and exit rates are at most $`2K`$. From any initial site to any given site prescribe a path of length $`r\le2`$. Integrating its ordered jumps and requiring no other jumps gives probability at least $`e^{-1}(mt_0)^r/r!\ge\delta`$ in time $`t_0`$, even with time-dependent controls. Periodic extension therefore gives $`p_i\ge\delta`$ at all phases.

Write $`v^2=T\sum_e j_e^2/M_e`$ and $`L=\int v`$. Because $`M_e\le K`$, the continuity equation and edge Cauchy inequality give

```math
|\dot S|\le v\sqrt{K|E_g|/T}\log(1/\delta),\qquad
|d(u\cdot p)/dt|\le v B,\quad B=\sqrt{K\sum_{ij\in E_g}(u_i-u_j)^2/T_-},
```

where $`E_g`$ counts undirected edges once. Subtract $`\sqrt{T_-T_+}`$ from the temperature in the closed integral. The maximum of $`|T-\sqrt{T_-T_+}|/\sqrt T`$ is $`\sqrt{T_+}-\sqrt{T_-}`$. Hence

```math
|\oint T\,dS|\le CL,\qquad C=(\sqrt{T_+}-\sqrt{T_-})\sqrt{K|E_g|}\log(1/\delta).
```

A control jump with fixed state contributes zero. This argument works for piecewise smooth cycles with jumps, also for bounded measurable controls using heat and the integrated-by-parts definition of work.

## Joint restrictions

Detailed balance gives $`\dot S-\dot Q/T=\sum_e j_e^2/M_e`$ directly by taking each forward/backward flux log ratio. Thus with $`D=\int v^2\ge L^2/\tau`$ and $`U=u\cdot p`$,

```math
W=\oint T\,dS-D=\oint\lambda\,dU,\quad
W\le\min(CL-L^2/\tau,\, A L),\qquad A=B(\lambda_+-\lambda_-)/2.
```

The second estimate subtracts the gap midpoint. In particular for $`x=L/\tau`$ and $`P=W/\tau>0`$, $`P\le\min(Cx-x^2,Ax)\le C^2/4`$. Positive and negative variations of $`U`$ are equal, giving $`Q_{\rm in}\le\lambda_+ BL/2`$. With $`Q_{\rm out}=Q_{\rm in}-W`$,

```math
D/T_+\le\int v^2/T\le Q_{\rm out}/T_- -Q_{\rm in}/T_+.
```

Consequently

```math
\eta\le 1-T_-/T_+-\frac{2T_- x}{T_+\lambda_+ B}
\le 1-T_-/T_+-\frac{2T_-P}{T_+\lambda_+ B\min(C,A)}.
```

Also $`Q_{\rm out}/Q_{\rm in}\ge\lambda_-/\lambda_+`$. Positive power excludes vanishing denominators.

## Why a state-only area law cannot generally be quadratic

Choose an interior control pair and two nearby distinct temperatures $`T_h>T_c`$ whose accessible gap-to-temperature ratios contain a common open interval around $`r>0`$. Alternate two fixed-duration strokes with ratios $`r-\varepsilon`$ at hot and $`r+\varepsilon`$ at cold. Generators depend only on these ratios. At zero perturbation the periodic solution is Gibbs at $`r`$. The simple stationary eigenvector of the positive period map varies analytically, so fluxes are $`O(\varepsilon)`$ and $`L=O(\varepsilon)`$.

To check a nonzero first derivative, work in the Gibbs inverse-weight inner product where the common forward generator is self-adjoint. In an eigenmode of rate $`\alpha>0`$ let $`a,b`$ be its hot and cold decay factors. The first-order state obeys relaxation toward the corresponding component of $`-p'_r`$ or $`p'_r`$ respectively, by differentiating stationarity. Solving the two affine updates, the hot increment is the component of $`-2\varepsilon p'_r`$ times $`(1-a)(1-b)/(1-ab)`$ to first order. Since $`-p'_r=(u-\langle u\rangle)p_r`$, the increment in $`U`$ is strictly positive to first order by summing weighted squares. The entropy increment is $`r`$ times this to first order. The circulation equals the hot entropy increment times $`T_h-T_c`$, hence is linear at small length. Control changes at unchanged state are essential to this example.

## Context and sources

The entropy-production geometry in the source supplies the length. The increment is a bounded dual entropy gradient on the periodically reachable set, a zero-cost control construction proving the length exponent, and explicit finite-time deficits. I found no earlier Commons solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4591) · [arXiv 2606.00698](https://arxiv.org/abs/2606.00698)
