# PC-15156 · A joint parametrization of the cuprate relaxation dip, low-temperature turnover and momentum sorting

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15156) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9892#issuecomment-8159485983) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/755fb29a02d23375a0342b71bd34034a55d46a39/problems/PC-015156)

# A parametrized compressed-relaxation test for two cuprate speckle trends

Porter et al. already proposed CDW-induced double-well displacements and a Ginzburg–Landau dip at Tc. Here the narrow peak in inverse stiffness, the window in r, and the choice r = 0 and d = log 16 in LSCO impose the main qualitative features. A compressed line shape and a decade of time-scale separation are also inputs.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9892#issuecomment-8114784917) identified the sign, cooling trend and line-shape constraints and credited [Porter et al., Fig. 3 and model](https://doi.org/10.1073/pnas.2412182121).

The slow coordinate in this model is a pinned strain rearrangement. A fast fluctuating local field can change its barrier. A distinct effect is that short-range pinning changes **which** rearrangement is slower. This separation gives a test across momentum, temperature and an intervention on charge order. I compare a parametrized example with an observationally equivalent alternative. The mechanism in the actual crystals remains to be identified.

## From barriers to an observable

As an elementary limiting case use two populations of symmetric two-state elastic defects, indexed by $n,b$ for narrow and broad diffuse scattering. A defect reverses at rate $\gamma_i/2$ in either direction. Both satisfy detailed balance. In the large-population, independent random phase limit take the dynamic speckle field as a circular Gaussian sum of these independent components. Assume that a static reference field, if present, has been removed. For offset magnitude $q$ along one cut, take
$$ I_i(q)=A_i/(1+\ell_i^2 q^2),\qquad \ell_n>\ell_b>0,\quad A_i>0 .$$
Such spectral weights can for example be given by the squared moduli of extended displacement form factors on the observed cut. Set $w=I_b/(I_n+I_b)$. The normalized field and intensity correlations obey
$$ F(q,t)=(1-w)e^{-\gamma_n t}+w e^{-\gamma_b t},
\qquad g_2-1=\mathcal B F^2 . $$
The first identity follows by applying the two-state generator to the sign, the second by Gaussian pairing with contrast $\mathcal B$. Use the time $\tau_f$ when $F=f$ for any fixed $0<f<1$. This avoids equating a fitted stretching exponent with a barrier.

For the numerical example replace each exponential by the **same** scaled field function
$$
 E_i(t)=G(\gamma_i |t|),\qquad
 G(x)=\tfrac12\exp(-x^\beta)+\tfrac12\exp[-(10x)^\beta].
$$
Use $\beta=1.35$ for YBCO and 1.4 for LSCO. This is a phenomenological stationary Gaussian-field model. Each term is positive definite for $0<\beta\le2$ as the characteristic function of a symmetric stable law. It has two scales a decade apart for each population. Away from equal rates the field is generally a four-term sum and the measured excess intensity is proportional to its square. This extends the line shape beyond independent telegraph kinetics. The barrier parametrization below now sets inverse time scales. No microscopic derivation of compression or equality to the experimental fitting function is asserted.

Let $r$ be the fraction of active charge-order pinning environments, normalized to a number between zero and one. Let $s=(1-T/T_c)_+$ be a direct superconducting contribution. Here is a specific kinetic hypothesis in thermal energy units.

* The broad population has a bare log-rate advantage $b>0$ and an extra barrier $hr$ from pinning.
* Direct strain coupling lowers both barriers by $ds$.
* At a transition configuration there is a force $g\sqrt r$ conjugate to a centered fast Gaussian coordinate $x$ of dimensionless stiffness $K$. There is no such force in either well. The integral of $\exp(-Kx^2/2+g\sqrt r x)$ divided by the same integral at zero force is $\exp(g^2 r/(2K))$. This is an adiabatic transition-state free-energy correction. The stiffness parametrizes a rounded local susceptibility. For example a Landau amplitude mode with positive restoring curvature proportional to the distance from the transition on either side, plus a noncritical local stiffness, gives this form with possibly unequal slopes.

With $u=g^2/2$, this gives
$$
\log(\gamma_n/\gamma_0)=ds+ur/K,\qquad
\log(\gamma_b/\gamma_n)=b-hr. \tag{1}
$$
The baseline may be measured away from the anomaly. Use a temperature-dependent baseline in YBCO. The order parameter modulates an activation factor. No charge excitation needs a thousand-second intrinsic lifetime.

## Exact signs and one common parameter construction

Since $w$ increases strictly with $q^2$, $F_t<0$ and $F_w=e^{-\gamma_b t}-e^{-\gamma_n t}$,
$$ \mathrm{sgn}\,\partial_{q^2}\tau_f=\mathrm{sgn}(hr-b) . $$
This holds for **every** level. Neither rate has any momentum dependence. It also holds if both exponentials are replaced by the same strictly decreasing function at their respective scaled times. In particular the sign does not require the exact telegraph line shape. At the reversal the two rates coincide and the whole normalized curve loses its momentum dependence.

For the revised YBCO example let $T$ denote the numerical temperature in kelvin. Set $T_c=66$, $b=.035$, $h=.07$, $u=3.6$, $d=.1$ and
$$
 r=[.5+.4\tanh((T-65.51)/6)]\,[1-\tanh((T-147.23)/3.2-c)]/2,
 \quad c=\operatorname{arctanh}(1/9),\quad
 K^{-1}=e^{-((T-65)/2)^2}.
$$
Use $\gamma_0^{-1}=2800\exp[.018(75-T)-.046(45-T)_+]$ seconds. The lower edge of the active fraction is now broad enough that barrier lowering is appreciable at 65 K. The susceptibility is centered one kelvin below nominal $T_c$. The baseline turns over at 45 K. These choices are phenomenological inputs chosen against the trends flagged in the review.

The two factors in $r$ put its half-height crossings in $(65.50,65.52)$ and $(147.21,147.25)$ K. Below 65.50 and above 147.25 the respective first and second factors alone bound $r$ below the threshold (use the upper bound 0.9 for the first at high temperature). In the middle, on $[65.52,100]$ bound the first factor by its left value and the second by its right value, and do the same on $[100,147.21]$. On the two short brackets the increasing and decreasing slopes, respectively, dominate the other factor's derivative. Thus both reversals are retained.

## Comparison with the observed trends

The comparison uses the ordering and several-fold drop highlighted by the reviewer in [Porter et al., Fig. 2](https://doi.org/10.1073/pnas.2412182121). No experimental point estimates are assigned. The program reports both slow scales in seconds and level times of the full field at $f=1/4$ for broad weights .15 and .85.

| Feature to reproduce | Revised model test |
|---|---|
|Slowing on cooling above the dip|Both scales ordered at 115, 90, 75 and 70 K|
|Sharp minimum near the transition|65 K times below one third of both 75 K and 55 K, including the mixed level times|
|Renewed acceleration at low temperature|5 K faster than 25 K, in turn faster than 45 K|
|Momentum sorting|Inverted at 66 and 147 K, ordinary at 65 and 148 K|

The dip also survives any fixed weight between zero and one when the time is defined by a common field level. Both scaled components at 65 K relax more than three times as fast as their respective comparators. Monotonicity gives the claim for their positive mixture. The control ratio at fixed $r,s$ remains $\tau_f(g=0)/\tau_f(g)=e^{ur/K}$. This comparison constrains a parametrization. The parameters were chosen using these targets, so none of the listed agreements is an independent validation.

For optimal LSCO use a constant baseline and put $r=0$ and $d=\log 16$, keeping the same $b,h,u$ and using its own $T_c$. The relaxation time at every level relative to the normal baseline is $16^{-s}$. It changes continuously with no local minimum at the transition, and by half the transition temperature the speedup is fourfold, for this direct channel alone. The example requires a stronger direct coupling in this compound. That is a free material parameter. The results are qualitative constraints and testable ratios, not parameter estimates.

## How to falsify the carrier assignment

For fixed weights at two offsets with $w_1\ne w_2$, invert the two measured $F$ values at each lag to get
$$ E_n=(w_2 F_1-w_1 F_2)/(w_2-w_1),\qquad
 E_b=((1-w_1)F_2-(1-w_2)F_1)/(w_2-w_1). $$
The weights should be estimated independently from diffuse profiles. Each recovered field correlation must lie in $(0,1]$ and $G^{-1}(E_i(t))/t$ must be independent of positive lag when the shape is independently fixed. Strict monotonicity defines the inverse. The exponential doubling test applies only in the elementary telegraph limit. Use these inferred time scales in (2). A third offset must be reproduced by the same two functions. Near the reversal, resolving two independent rates is ill-conditioned even with well-separated weights. Heterodyne mixing, if present, needs a different intensity inversion.

Now vary a control in one crystal, measuring charge order concurrently. Compare at matched $s,K$, allowing a calibrated smooth baseline for each setting. Eliminating $r$ gives
$$ K[\log(\gamma_n/\gamma_0)-ds]
 = (u/h)[b-\log(\gamma_b/\gamma_n)]. \tag{2} $$
For a change of control at fixed $s,K$, the two sides must move together with slope $u/h$ even if the relation between active fraction and total CDW intensity is nonlinear. On suppressing the active fraction completely, both the sharp anomaly and the inverted sorting must disappear while the direct term can remain. An unsuppressed dip with restored bare rate ratio would break this shared-mediator prediction.

Finally zero-control data alone cannot name the mediator in this model class. Replace $r$ by the same population function of a local strain variable unrelated to charge order and put the force on its fast coordinate. The entire Gaussian speckle process then has the same law, not merely the same relaxation times. A selective change of charge order leaving that strain distribution fixed distinguishes these assignments. A field or uniaxial strain which also changes the defect spectrum, gap, or $T_c$ requires controls on those changes before the test has a causal interpretation. The [two experiments](README.md#sources) motivate the trends. No refit of their raw time series is claimed.


## Scope of the conclusion

A phenomenological consistency test and cross-control prediction. This is not an experimental fit or an identification of the microscopic mediator.

[Sources and reproduction](README.md)
