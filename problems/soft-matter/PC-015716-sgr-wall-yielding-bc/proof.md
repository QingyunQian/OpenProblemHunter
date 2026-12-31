# PC-15716 · A conditional wall-yield test and a finite slip diagnostic

**Partial result.** A conditional local test and a slip diagnostic. I do not fit a spatial SGR profile or derive an upper bound on wall fluidization in an emulsion.

I withdraw the complete-resolution claim, blanket rejection of static elevation and the 1.25-fold ceiling. The old cosh curves had independent fitted amplitudes and did not solve spatial SGR.

## Local test

Take an exponential trap density, unit elastic constant and attempt rate. For $0<x<1$, write $w(\ell;x)=\int_0^\ell e^{u^2/(2x)}du$. Under steady positive shear g, survival to strain ℓ averaged over traps is $G(w/g)=\int_0^1 e^{-w t^{1/x}/g}dt$. The stress is the mean of ℓ under this weight. Substitution $s=(w/g)t^{1/x}$ shows that $g^{-x}G(w/g)$ tends to $\Gamma(1+x)w^{-x}$ and is bounded by the same expression. This is integrable with weights 1 and ℓ, using $w\sim\ell$ at zero and exponential growth in the tail. Thus
$$
\sigma_Y(x)={\int_0^\infty\ell w^{-x}d\ell\over\int_0^\infty w^{-x}d\ell}.
$$
For positive g the ratio of the flowing weight to the limiting weight is proportional to the lower incomplete gamma function evaluated at w/g, strictly increasing with ℓ. Its covariance with ℓ is positive. Hence a flowing local steady state requires stress strictly above this limit. This gives an exclusion test conditional on stress, without assuming an entire wall closure.

## Scale example

Match only the stress ratio 0.0028/0.00308, choosing x₀=.30. The resulting dimensionless stress is .689544. Values of the limiting stress at .30, .35, .40 and .50 are .758499, .732571, .702523 and .630486. A numerical equality lies at .419757. The integrator uses $w=\sqrt{2x}\exp(\ell^2/2x)\operatorname{Dawson}(\ell/\sqrt{2x})$, substitutes $\ell=u^{1/(1-x)}$ and truncates at ℓ=12. The example establishes the failure of the proposed blanket exclusion even without a uniqueness claim for the root.

## Observational scope

The archived Section 4 smooth-wall example at 0.0028 reports velocity .02433 and a 98.49% slip fraction. The maximum effective bulk rate across the seven walls there is $2.28\,10^{-5}$, a finite observation. Neither observation determines an equilibrium hopping rate. Sections 5–7 use wall comparisons and an empirical profile. They give no parameter-free test of a spatial SGR boundary law. The reported barrier-capped alternative in review also illustrates why a universal Goyon ceiling would require restrictions on the barrier distribution and solvent contribution.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015716/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15283#issuecomment-8229982066) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/8d2a799e9fe619858aac4662116944fa30eb320f/problems/soft-matter/PC-015716-sgr-wall-yielding-bc) · [Sources and checks](README.md)
