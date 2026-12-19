# Three resolutions of the scalar inverse problem

**Partial result.** For a single oscillatory well I separate the width measured by the period from the common branch displacement. A second Abel inversion using a hypothetical signed cycle mean recovers that displacement with an explicit stability bound away from the minimum. A one-sign force inequality also limits the integrated slope given endpoint speeds.

I treat this as identifiability from expansion and linear perturbation observables. There is no specified data vector, covariance or prior from which to assign numerical posterior odds for a plateau.

## Resolved history

For flat FRW in general relativity, subtract independently specified species from $3M_{\rm Pl}^2 H^2$ and call the result $E(N)$, $N=\log a$. For a canonical minimally coupled field
$$\dot\phi^2=-E'/3,\qquad V=E+E'/6,\qquad
\phi(N)=\phi_i\pm\int_{N_i}^N {\sqrt{-E'/3}\over H}\,dN.$$
Here primes mean $d/dN$. These follow by scalar energy conservation. A positive residual increasing with expansion fails this test. On every strictly rolling interval the reconstruction is unique up to field origin and orientation. At a regular reversal change sign and require all repeated field values to give the same potential and derivatives. Away from stops the reconstructed solution satisfies Klein–Gordon by differentiating the energy. At a stop require the equation by continuous extension. An exactly static solution at a smooth stationary point cannot start rolling spontaneously by ODE uniqueness.

Flatness concerns $V_\phi=(E'+E''/6)/\phi'$, not just $E'\simeq0$. For example in a background $H=p/t$ a regular solution on a linear slope $b$ has $\dot\phi=-bt/(1+3p)$ irrespective of the nonzero slope. Early near-freezing therefore need not indicate a flat field interval. A useful finite-resolution check uses
$$\int_{t_i}^{t_f} a^3 V_\phi\,dt=a_i^3\dot\phi_i-a_f^3\dot\phi_f.$$
If the slope has one sign and endpoint speeds are bounded by $v_i,v_f$, the weighted mean absolute slope is bounded by $(a_i^3v_i+a_f^3v_f)/\int a^3dt$. For a pointwise bound one needs, for example, an independent curvature bound $K$, adding $K|\Delta\phi|$ on a monotone segment.

## Unresolved rapid oscillations

Subtract the vacuum floor and assume a single well with monotone sides and small $H$ times the oscillation period. Write $W(v)=\phi_+(v)-\phi_-(v)$ for the inverse-branch separation. During one frozen orbit
$$J(E)=2\sqrt2\int_0^E\sqrt{E-v}\,W'(v)dv,\qquad P(E)=J'(E),\qquad
-{dE\over dN}\simeq3J/P.$$
Indeed $J=\oint\dot\phi\,d\phi=\int\dot\phi^2dt$. The last equality is leading cycle averaging when the energy loss per orbit is small and the period varies slowly. Thus the dilution law determines $d\log J/dE$ but leaves a normalization. If a period calibration fixes it and the range down to zero is sampled, Abel inversion gives
$$W(v)={1\over\pi\sqrt2}\int_0^v {P(E)\over\sqrt{v-E}}dE.$$
Interchanging integrals gives the beta integral $\pi$. Even this leaves an arbitrary common shear $\phi_\pm(v)\mapsto\phi_\pm(v)+s(v)$ preserving branch monotonicity. For example $\pm\sqrt v+\epsilon v$ are distinct wells over a bounded range with the very same periods if $2|\epsilon|\sqrt{v_{\max}}<1$. A power $V\propto|\phi|^n$ implies $J\propto E^{1/2+1/n}$ and $E\propto a^{-6n/(n+2)}$. A resolved average dilution faster than radiation would therefore require $n>4$ **within that family**. It cannot identify this asymptotic power below the measured energies.

## What the spectra add

In longitudinal gauge with equal metric potentials, perturbations obey
$$\delta\ddot\phi_k+3H\delta\dot\phi_k+(k^2/a^2+V_{\phi\phi})\delta\phi_k
=4\dot\phi\dot\Phi_k-2V_\phi\Phi_k.$$
Together with $\delta\rho_\phi=\dot\phi\delta\dot\phi-\dot\phi^2\Phi+V_\phi\delta\phi$ this supplies independent curvature sensitivity. A common shear of inverse branches is a degeneracy of the averaged background only. One should propagate this equation with the other species and initial modes, not assign a free fluid sound speed.

For finite bandpowers and growth data, let $R$ be the matrix of derivatives of predicted observables with respect to flexible potential coefficients, $D$ the nuisance derivative matrix, both whitened by the data covariance. Minimize the linearized squared residual over nuisance shifts. Orthogonal projection leaves information matrix $R^t(I-DD^+)R$ where $+$ is the Moore–Penrose inverse. A first-order feature functional is identifiable exactly when its gradient lies in this matrix's range. Null directions are unlimited as the basis expands at fixed data dimension. At a regular point of constant rank the level-set theorem also gives actual local degeneracies. In particular a plateau claim requires resolving the slope functional or a finite-interval bound after this projection. Finite projected spectra are not direct measurements of $E''$. These conclusions distinguish what can be inferred in principle from what a fit with a specific shape prior supplies.

The check integrates the inverse-width formula for a sheared quadratic well and tests dilution powers.

## Which information would break the shear ambiguity?

The expansion reconstruction follows [Starobinsky](https://arxiv.org/abs/astro-ph/9810431), the monomial dilution exponent follows [Turner](https://doi.org/10.1103/PhysRevD.28.1243) and period-to-width inversion is the classical argument of Landau and Lifshitz, *Mechanics*, §12. The following diagnostic supplements that argument. It is formulated for idealized frozen cycles, without identifying the extra observable with a CMB measurement.

Suppose the signed first moment $X(E)=P(E)\langle\phi\rangle_E$ were known as well, with a fixed origin. Let $C=(\phi_++\phi_-)/2$. Change variables separately on both branches in the time integral of $\phi$. For absolutely continuous branches with finite period,
$$X(E)=\sqrt2\int_0^E\frac{(CW)'(v)}{\sqrt{E-v}}dv,\qquad CW=(\phi_+^2-\phi_-^2)/2.$$
Since $W(0)=0$, applying the same Abel kernel a second time yields
$$ C(v)=\frac{\int_0^v X(E)(v-E)^{-1/2}dE}{\int_0^v P(E)(v-E)^{-1/2}dE},\qquad \phi_\pm=C\pm W/2.$$
The integral swap is absolutely convergent by local integrability of the branch derivatives and the beta integral. A field translation adds the same constant to $C$. On any range with $W(v)\ge w>0$, let $b=2\sqrt v/(\pi\sqrt2)$ and take uniform errors $\eta_X,\eta_P$ on $[0,v]$. Triangle inequalities for the ratio give
$$|\widehat C-C|\le b(\eta_X+|C|\eta_P)/(w-b\eta_P)$$
when the denominator is positive. This bound alone offers no uniform guarantee at a vanishing width.

In the family $\phi_\pm=\pm\sqrt v+\epsilon v$, the same period $\pi\sqrt2$ coexists with $\langle\phi\rangle_E=3\epsilon E/2$. This distinguishes the examples once the extra signed information is supplied. A transfer calculation is still required to say which such differences affect actual cosmological data.
