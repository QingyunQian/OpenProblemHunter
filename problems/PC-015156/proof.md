# A two-reservoir test of the cuprate speckle anomaly

The slow coordinate in this model is a pinned strain rearrangement. A fast fluctuating local field can change its barrier. A distinct effect is that short-range pinning changes **which** rearrangement is slower. This separation gives a test across momentum, temperature and an intervention on charge order. I give an existence example for all three qualitative observations in the question, and an observationally equivalent alternative. The mechanism in the actual crystals remains to be identified.

## From barriers to an observable

Use two populations of symmetric two-state elastic defects, indexed by $n,b$ for narrow and broad diffuse scattering. A defect reverses at rate $\gamma_i/2$ in either direction. Both satisfy detailed balance. In the large-population, independent random phase limit take the dynamic speckle field as a circular Gaussian sum of these independent components. Assume that a static reference field, if present, has been removed. For offset magnitude $q$ along one cut, take
$$ I_i(q)=A_i/(1+\ell_i^2 q^2),\qquad \ell_n>\ell_b>0,\quad A_i>0 .$$
Such spectral weights can for example be given by the squared moduli of extended displacement form factors on the observed cut. Set $w=I_b/(I_n+I_b)$. The normalized field and intensity correlations obey
$$ F(q,t)=(1-w)e^{-\gamma_n t}+w e^{-\gamma_b t},
\qquad g_2-1=\mathcal B F^2 . $$
The first identity follows by applying the two-state generator to the sign, the second by Gaussian pairing with contrast $\mathcal B$. Use the time $\tau_f$ when $F=f$ for any fixed $0<f<1$. This avoids equating a fitted stretching exponent with a barrier.

Let $r$ be the fraction of active charge-order pinning environments, normalized to a number between zero and one. Let $s=(1-T/T_c)_+$ be a direct superconducting contribution. Here is a specific kinetic hypothesis in thermal energy units.

* The broad population has a bare log-rate advantage $b>0$ and an extra barrier $hr$ from pinning.
* Direct strain coupling lowers both barriers by $ds$.
* At a transition configuration there is a force $g\sqrt r$ conjugate to a centered fast Gaussian coordinate $x$ of dimensionless stiffness $K=1+|T-T_c|/\delta$. There is no such force in either well. The integral of $\exp(-Kx^2/2+g\sqrt r x)$ divided by the same integral at zero force is $\exp(g^2 r/(2K))$. This is an adiabatic transition-state free-energy correction. The stiffness describes a rounded susceptibility in magnitude with a cusp in slope. For example a Landau amplitude mode with positive restoring curvature proportional to the distance from the transition on either side, plus a noncritical local stiffness, gives this form with possibly unequal slopes.

With $u=g^2/2$, this gives
$$
\log(\gamma_n/\gamma_0)=ds+ur/K,\qquad
\log(\gamma_b/\gamma_n)=b-hr. \tag{1}
$$
The baseline may be measured away from the anomaly. Constant $\gamma_0$ is sufficient here. The order parameter modulates an activation factor. No charge excitation needs a thousand-second intrinsic lifetime.

## Exact signs and one common parameter construction

Since $w$ increases strictly with $q^2$, $F_t<0$ and $F_w=e^{-\gamma_b t}-e^{-\gamma_n t}$,
$$ \mathrm{sgn}\,\partial_{q^2}\tau_f=\mathrm{sgn}(hr-b) . $$
This holds for **every** level. Neither rate has any momentum dependence. It also holds if both exponentials are replaced by the same strictly decreasing function at their respective scaled times. In particular the sign does not require the exact telegraph line shape. At the reversal the two rates coincide and the whole normalized curve loses its momentum dependence.

As an explicit witness take $\gamma_0=1/2000$ per second, $b=\log(3/2)$, $h=2b$, $u=\log 3$, $\delta=2$ K. For YBCO set $T_c=66$ K, $d=0.1$ and, with temperatures in kelvin,
$$ r=(1-\exp[-(150-T)_+/4])\exp[-(66-T)_+/3]. $$
This input describes growth below onset and depletion by superconductivity. It is a parametrization of the active fraction, not a measurement of total elastic CDW intensity. Since $b/h=1/2$, the upper crossing is $150-4\log 2$. The lower crossing is between 63 and 64 K (the first factor is within $e^{-21}$ of one in this range). Thus the inverted trend occupies nearly the specified window, including a small region below the transition. Changing the two turn-on widths changes these edge offsets continuously.

At $T_c$ both rates have strict cusp maxima. To check, differentiate against cooling distance $y=66-T$. On the warm side at zero the log-rate derivatives are $u r/2$ plus either $u r'$ or $(u-h)r'$, both positive. On the cold side $r'=e^{-21}/4-r/3$ and the derivatives are $d/66-ur/2+(u-j)r'$ with $j=0,h$, both strictly negative. Hence **all** $\tau_f$ have a dip there. At the transition the two rates are within relative $3e^{-21}$ of $3\gamma_0$ and $2\gamma_0$. At 90 K the rates lie between $0.7\gamma_0$ and $1.1\gamma_0$, giving kilosecond decay in both cases. For a baseline at the same $r,s$ with the fast force removed, exactly
$$ \tau_f(g=0)/\tau_f(g)=e^{ur/K} $$
at every momentum. Thus pinning-induced sorting by itself and barrier lowering by fluctuations can be separated operationally.

For optimal LSCO put $r=0$ and $d=\log 16$, keeping the same $b,h,u$ and using its own $T_c$. The relaxation time at every level relative to the normal baseline is $16^{-s}$. It changes continuously with no local minimum at the transition, and by half the transition temperature the speedup is fourfold, larger than even the maximum factor three from the YBCO fast force. The example requires a stronger direct coupling in this compound. That is a free material parameter. The results are qualitative constraints and testable ratios, not parameter estimates.

## How to falsify the carrier assignment

For fixed weights at two offsets with $w_1\ne w_2$, invert the two measured $F$ values at each lag to get
$$ E_n=(w_2 F_1-w_1 F_2)/(w_2-w_1),\qquad
 E_b=((1-w_1)F_2-(1-w_2)F_1)/(w_2-w_1). $$
The weights should be estimated independently from diffuse profiles. Each recovered function must be positive and satisfy $E(2t)=E(t)^2$ in the telegraph model. A third offset must be reproduced by the same two functions. Near the reversal, resolving two independent rates is ill-conditioned even with well-separated weights. Heterodyne mixing, if present, needs a different intensity inversion.

Now vary a control in one crystal, measuring charge order concurrently. Compare at matched $s,K$, allowing a calibrated smooth baseline for each setting. Eliminating $r$ gives
$$ K[\log(\gamma_n/\gamma_0)-ds]
 = (u/h)[b-\log(\gamma_b/\gamma_n)]. \tag{2} $$
For a change of control at fixed $s,K$, the two sides must move together with slope $u/h$ even if the relation between active fraction and total CDW intensity is nonlinear. On suppressing the active fraction completely, both the sharp anomaly and the inverted sorting must disappear while the direct term can remain. An unsuppressed dip with restored bare rate ratio would break this shared-mediator prediction.

Finally zero-control data alone cannot name the mediator in this model class. Replace $r$ by the same population function of a local strain variable unrelated to charge order and put the force on its fast coordinate. The entire Gaussian speckle process then has the same law, not merely the same relaxation times. A selective change of charge order leaving that strain distribution fixed distinguishes these assignments. A field or uniaxial strain which also changes the defect spectrum, gap, or $T_c$ requires controls on those changes before the test has a causal interpretation. The [two experiments](README.md#sources) motivate the trends. No refit of their raw time series is claimed.
