# An interrupted-sweep width with separate departure and settling certificates

Quantify a reproducible finite-window width for both projectors, including recrossings, temporal uncertainty and loss of identifiability.

On the specified stop grid at squared coupling 4, the nominal diabatic and energy widths are 5.469 and 11.145 in sweep units. A population uncertainty of 0.00005 broadens the second estimate to roughly 9.45 through 14.67. At 8 and 16 the energy contrast fails the stated resolution test.

## Measurement and width function

Let $`x=t\sqrt{v/\hbar}`$, $`g=|\Delta|/\sqrt{\hbar v}`$, $`r=g^2`$. Assume positive coupling by a fixed basis phase. Use independent preparations in the lower eigenstate at $`-T`$, here $`T=32`$. For larger couplings increase $`T`$ so $`T\gg g`$. At each desired stop make a sudden measurement of the negative Z population or rotate the instantaneous **upper** eigenstate onto the readout port. Use separate identical sweeps and include all outcomes. In scaled units solve

```math
i\psi'=(xZ+gX)\psi/2,\qquad y_D=|\psi_2|^2,\quad y_E=|\sqrt{(1+x/E)/2}\psi_1+\sqrt{(1-x/E)/2}\psi_2|^2,\quad E=\sqrt{x^2+r}.
```

Let grid step be $`h`$, indices $`0,\dots,m`$. Set $`d=|y_m-y_0|`$. With thresholds relative to this measured change, define

```math
a(q)=\min\{j:|y_j-y_0|>0.1d+q\},\qquad b(q)=\max\{j:|y_j-y_m|>0.1d+q\}.
```

Report $`W(r,P)=h\max(0,b(0)-a(0)+2)`$ for the selected projector. This spans from the last grid point of the initial contiguous tolerance run to the first point of the final contiguous run. The intervening oscillations are all included. At zero contrast report unresolved. These formulas and the two-component recurrence in the supplied code determine the function without fitting a sigmoid.

## Resolution and validation

If every population including endpoints has simultaneous error at most $`e`$, every threshold residual changes by at most $`2.2e`$. Use $`d>24e`$ as a conservative reporting rule and bracket the ideal grid width by substituting $`q=+2.2e`$ and $`-2.2e`$ respectively. This also avoids the negative-tolerance case. On $`M`$ stops and $`N`$ shots per stop, Hoeffding permits $`e_{\rm shot}=\sqrt{\log(2M/\delta)/(2N)}`$ for failure probability $`\delta`$. Add systematic errors. If timing jitter is bounded by $`s`$ and the projector tracks the actual stop, add $`gs/2`$ for D and $`s/(2g)`$ for E. These follow from the commutator with the fixed projector and the derivative of the moving projector, respectively. No subgrid excursion can be excluded by sampling alone. To certify intervals between stops one can inflate by the same Lipschitz constants times half a step and expand time endpoints by half a step.

With $`h=1/256`$, brackets based on total residual population budget $`e=5\cdot10^{-5}`$, widths rounded to three decimals, obtain

| $`r`$ | D | E | E bracket |
|---|---|---|---|
|0.1|9.473|0.684|0.684 to 0.688|
|0.5|7.547|2.191|2.184 to 2.191|
|1|6.699|2.715|2.707 to 2.719|
|2|4.969|5.098|5.074 to 5.117|
|4|5.469|11.145|9.445 to 14.672|
|8|7.453|unresolved|—|
|16|10.430|unresolved|—|

The code exponentiates the midpoint Hamiltonian with internal step $`l`$. In its interaction picture the perturbation is $`uZ/2`$ conjugated by midpoint evolution, $`|u|\le l/2`$. The constant-matrix odd term integrates to zero. The conjugated $`Z/2`$ changes at rate at most $`g/2`$, giving first-order error at most $`gl^3/24`$. Higher Dyson terms sum to at most $`e^{l^2/8}(l^2/8)^2/2`$. Multiply the sum by $`2T/l`$ for a state norm bound by unitarity. Pure-state probability errors are at most the norm error. At $`l=1/1024,g\le4`$ this is below $`1.1\cdot10^{-5}`$ apart from roundoff. The table treats the entire $`e`$ as the allowance around the simulated curve. For combined predictions and experimental errors add the budgets. The code compares both resolutions on the same grid.

## Interpretation

For an infinite sweep the two contrasts tend to $`1-e^{-\pi r/2}`$ and $`e^{-\pi r/2}`$. The latter requires $`r<(2/\pi)\log(1/(24e))`$ for the nominal contrast test. At finite endpoints compare the measured contrast itself and test longer sweeps for preparation or stopping artifacts. In the adiabatic limit D tracks $`(1+x/E)/2`$, giving width $`8g/3`$ when endpoints are far enough. Thus a strong-coupling time can still be measured in D while a width normalized to the exponentially small excitation probability is ill-conditioned. Absolute transient excitation above a noise floor is a different observable.

## Context and sources

Time-resolved sweeps and basis dependence are established in 1007.1326, 2203.16348 and Vitanov's quant-ph/9811066. I define a finite-grid width and propagate simultaneous errors through both endpoint references and every oscillatory crossing.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4298) · [arXiv 1007.1326](https://arxiv.org/abs/1007.1326) · [arXiv 2203.16348](https://arxiv.org/abs/2203.16348) · [arXiv quant-ph/9811066](https://arxiv.org/abs/quant-ph/9811066)
