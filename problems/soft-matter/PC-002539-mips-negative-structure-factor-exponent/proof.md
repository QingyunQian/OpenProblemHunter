# PC-2539 · All twelve active-particle spectra and a sign reversal under shell selection

**Partial result.** I withdraw the interface exclusion and any deduction of universal criticality. The data are too short and the compared physical windows differ. The kinetic result is a closure and the finite-correlation-length obstruction requires exact power-law input.

All twelve archived runs are included. The new script checks windows of three through seven populated shells and deletes contiguous time blocks in place of the earlier independent-frame error bars.

## Finite-window comparison

Use all orientations. Fit \(\eta=2+\operatorname{slope}(\log S,\log k)\) by unweighted ordinary least squares on occupied bins of the first ten rows using their actual mean wave numbers. The labels 111 and 114 denote cubic and elongated boxes. The last pair of columns is the minimum and maximum after deleting one of four consecutive, equal-size time blocks and recomputing mean powers before fitting. These are sensitivity ranges, not confidence intervals.

|run|frames|shells|vectors|k low|k high|eta|omit low|omit high|
|---|---|---|---|---|---|---|---|---|
|abp16k_111_l16.0_r1|40|4|16|0.216|0.432|0.666|0.101|0.854|
|abp16k_111_l18.5_r1|40|4|16|0.216|0.432|1.296|1.086|1.519|
|abp16k_111_l21.5_r1|40|4|16|0.216|0.432|-0.032|-0.184|0.221|
|abp16k_114_l14.0_r1|40|10|63|0.349|0.689|-0.446|-0.595|-0.363|
|abp16k_114_l16.0_r1|40|10|63|0.349|0.689|-0.281|-0.322|-0.25|
|abp16k_114_l17.5_r1|40|10|63|0.349|0.689|-0.543|-0.833|-0.393|
|abp16k_114_l18.5_r1|40|10|63|0.349|0.689|-0.517|-0.6|-0.444|
|abp16k_114_l19.0_r1|40|10|63|0.349|0.689|-0.537|-0.658|-0.334|
|abp16k_114_l21.5_r1|40|10|63|0.349|0.689|-1.001|-1.237|-0.809|
|abp32k_111_l16.0_r1|28|4|16|0.171|0.343|1.388|1.054|1.521|
|abp32k_111_l18.5_r1|28|4|16|0.171|0.343|-0.569|-0.623|-0.458|
|abp32k_114_l18.5_r1|28|10|63|0.277|0.547|-0.088|-0.234|0.104|

The 18.5 cubic comparison is especially fragile. The larger run uses 28 frames over 55 reduced time units, four occupied bins and only 16 counted wavevectors. In the stored frame ordering the individual shell powers have lag-one correlations 0.953, 0.973, 0.911 and 0.802. Even deletion of seven consecutive frames can leave strong dependence. Its three through seven shell estimates are +0.479, −0.569, −0.448, −0.421 and −0.062. The 16,000-particle run uses higher wave numbers. These data establish neither a size trend at a common physical window nor an interface-free exponent. Selecting low density variance is not a direct control on interfacial scattering.

## What survives analytically

The kinetic dispersion used local swim speed and collisional pressure. Adding a chemical-potential term proportional to \(-\nabla^2\rho\) already changes the \(k^4\) coefficient under conserved dynamics. An eleven-parameter fit of the closure cannot isolate it in the WCA model.

For exact \(S\propto k^{-p},p>2\), the log slope of \(A/(1+\xi^2 k^2)\) is everywhere greater than −2 at finite positive \(\xi\). In least squares on log powers, eliminating the free log amplitude leaves the weighted variance of \(-p\log k+\log(1+\xi^2 k^2)\). Each pairwise difference shrinks strictly with increasing \(\xi\), so the variance decreases for a nondegenerate positive-weight grid. A negative fitted eta alone does not ensure every pair is steeper than −2. It cannot exclude a finite minimizer. The earlier 17.5 refit with eta −0.045 and length 26.97 illustrates the distinction.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002539/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14023#issuecomment-8209176115) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/57f37df57fa3a2caf3ba09ee52a882fc898c234d/problems/soft-matter/PC-002539-mips-negative-structure-factor-exponent) · [Sources and checks](README.md)
