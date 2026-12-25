# Auger filling and fast escape as one possible effective description of the splitting crossover

Partial rate-model illustration. The density dependence of the rates is not established by these traces.

Normalized coupling at 40 ps is 0.923, 0.467 and 0.459 for fluences 100, 450 and 1000. The assumed fast escape and Auger filling are one possible description. At 450 and 1000 both $`k`$ and $`A`$ are effective fit parameters. The fixed-parameter ablation is withdrawn as support for rate growth. The review reports a comparably good fit after refitting the constant-rate model.

## Populations and capture

Use ns and micrometres. Write $`f=F/100`$ for the fluence ratio and take initial density $`5700 f`$ from the reported conversion. Model the unresolved initial cascade as a branching impulse: 40 percent residual bright polaritons $`R`$, 60 percent relaxed 1s excitons $`X`$. The two branches are counted only once. Then

```math
\dot R=-R/0.0033,\quad \dot X=-2k^2 tX-A X^2,\quad
\dot P=\tfrac12 A X^2(1-P/P_*)-P/\tau.
```

$`P`$ counts screening-active plasma pairs. An Auger event consumes two excitons. A pair arriving at an already occupied screening region does not add to active coverage, and can go to an inactive pool at flux $`AX^2 P/(2P_*)`$. This is a mean-field random deposition model with one active pair per effective region. It conserves the event budget and $`0\le P/P_*\le1`$. The term proportional to time describes Gaussian loss of spatial overlap (a translating Gaussian packet through a Gaussian probe has this form). It need not be the 1s radiative lifetime.

The following interpolation applies only to $`1\le f\le10`$:

```math
k=\min(130,2.8 f^{2.2}),\quad A=10^{-4} f^{1.45}/0.6,\quad
 P_*=235.2,\quad \tau=0.12+2.36 f^{1.5}/(12+f^{1.5}).
```

The conversion coefficient starts near the reported order of magnitude. Its growth would require a rising local pair density relative to the illuminated mean, for instance concentration into hot spots. If $`A_{\rm loc}`$ is fixed, the effective multiplier is $`\langle X^2\rangle/\langle X\rangle^2`$. The assumed increase is substantial (factor 28 at the highest fluence), an independent check on this explanation. Saturation of fast traps motivates the bounded lifetime interpolation. The latter gives the observed recovery scales without assigning separate equations to the three traces.

## Solution and crossover

Let $`E(t)=\exp[-(kt)^2]`$. Then

```math
X=\frac{X_0 E(t)}{1+A X_0\sqrt\pi\,\operatorname{erf}(kt)/(2k)},\quad
 b=P/P_*=\int_0^t h(v)\exp[-(t-v)/\tau-\int_v^t h(w)dw]dv,\quad h=AX^2/(2P_*).
```

The comparison with $`b_*=h/(h+1/\tau)`$ is useful. This moving fixed point strictly decreases. Starting below it, $`b`$ crosses once and then decreases. For large $`k`$ the integrated hazard fills a substantial fraction before the first resolved delay and the subsequent decay is nearly exponential. At small fluence there is a time window after bright decay but before maximum coverage.

Model the splitting ratio by

```math
y=[1-1.13 u^{0.55}/(3.5+u^{0.55})](1-0.55 b),\qquad u=R/(0.4\times5700).
```

The first factor interpolates prompt blockade and the second is the coherent amplitude of a mixture of clear and screened regions. At zero detuning the complex probe transmission up to a common numerator is

```math
t(\xi)=[\kappa/2-i\xi+(\Omega_0 y/2)^2/(\gamma/2-i\xi)]^{-1}.
```

It follows by eliminating the linearized exciton polarization. The real pole separation is $`\sqrt{(\Omega_0 y)^2-(\kappa-\gamma)^2/4}`$ when resolved. Thus $`y`$ represents fitted oscillator coupling, not peak distance in an unresolved doublet. In particular equal linewidths give the stated pole ratio exactly.

## Quantitative checks

The figure omits interfering early delays other than zero. Use 40 ps as first comparison. The predicted $`y`$ values at zero, 40, 250 and 850 ps are respectively

| fluence | 0 | 40 | 250 | 850 |
|---|---|---|---|---|
|100|0.749|0.923|0.818|0.967|
|450|0.553|0.467|0.556|0.734|
|1000|0.431|0.459|0.518|0.653|

These approximate the visible trajectory scales in Fig. 5c. The low branch reaches its second minimum at about 211 ps. The endpoint estimate $`(t_2-t_1)/\log[(1-y_1)/(1-y_2)]`$ from that minimum to 850 ps is 0.372 ns compared with the reported exponential scale 0.3 ns. Its tail approaches 0.302 ns as production ceases. For the high branches use 40 to 850 ps. The check also removes both density multipliers while leaving the lifetime intact. At 450 the minimum shifts to 95 ps, beyond the excluded interval. That ablation holds the other full-model parameters fixed. It provides no evidence against a refitted constant-rate alternative. A different spot size and independent measurement of 1s spatial overlap could test the assumed escape mechanism.

The solver freezes the exact hazard at each midpoint and integrates that scalar linear step exactly. Step halving tests the minimum location and the trace. The extra transmission test recovers the input coupling from complex inverse transmission at unequal widths.

## Fit identifiability and units

The [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/7163#issuecomment-8061059010) reports $`\chi^2\simeq37`$ for a refit with constant $`k,A`$, compared to about 35 for 44 points with the varying rates. The residual depression at 450 is about 0.01 versus plotted uncertainties of 0.03–0.04. Those are the reviewer's comparison numbers, not a second digitization in this work. The small difference does not identify the fluence law. Nor does it rule out Auger events. The original 95 ps minimum is solely a sensitivity of one fixed set of remaining parameters.

For a scale check take the effective area to be $`20`$ square micrometres (the scale in [arXiv:2401.02868](https://arxiv.org/abs/2401.02868)). Model the overlap as $`\exp[-(vt/R)^2]`$ with $`R=\sqrt{20/\pi}`$ micrometres. Then $`v=kR`$ converts the high-fluence values 76.6 and 130 per ns to about $`1.93\times10^5`$ and $`3.28\times10^5`$ m/s. A different Gaussian area convention changes order-one factors. These speeds are far above the order $`10^4`$ m/s thermal comparison for 4 K excitons. At $`f=10`$ the assumed $`A`$ is $`4.70\times10^{-3}`$ cubic micrometres per ns, about 47 times the $`10^{-4}`$ reference scale. Thus a literal translation or independently verified Auger coefficient cannot be inferred. An explanation by spatial concentration would require an independent measurement of its large second moment.

## Context and sources

I use the Fig. 5 density conversion, delayed dynamics, interference exclusion and Auger scale from arXiv:2401.02868. I give a finite-capacity closure and solve it at all three fluences including a rate-law ablation. I found no earlier Commons result.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5274) · [arXiv 2401.02868](https://arxiv.org/abs/2401.02868)
