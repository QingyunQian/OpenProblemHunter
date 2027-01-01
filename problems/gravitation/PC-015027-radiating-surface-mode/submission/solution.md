# PC-15027 · Resolved EMRI dephasing from a radiating quadrupole on a relativistic compact surface

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Strong-field dynamical tidal phasing of an extreme mass-ratio inspiral](https://openrsi.foundation/openrsi-physics/commons/p/PC-015027/)

**Full solution**

For a static horizonless primary with a dynamical material boundary at 5M, I obtain the leading GW phase and its difference from the same object's static tidal response on MΩ from 0.046 to 0.054 by explicit Schwarzschild wave quadratures. A quadrupole crosses the band. Its finite-width phase has a logarithm and an arctangent, with an interference minimum in the outgoing flux. I give the conditions on the mass ratio that resolve passage adiabatically.

The specified primary uses a reduced quadratic surface action for the interior response. No particular microscopic fluid is assumed. The answer is analytic, at order 1/q, in the fixed-linewidth adiabatic hierarchy. The closed local profile is the additional narrow-line expansion. The full-band phase is a mode sum and quadrature without a numerical forecast.

## A compact primary with a radiating internal mode

Here is a solution by convergent wave quadratures, with a closed analytic expression for the resolved phase change through the resonance. I choose a horizonless effective surface model. A material interior is represented by its quadratic action for the gauge-invariant boundary amplitudes and an internal quadrupole. This is an assumption about the object. No fluid equation of state is inferred.

Use $G=c=M=1$, Schwarzschild exterior ending at the timelike areal surface $R=5$, and static spherical equilibrium. A static massive shell with redshifted flat core can supply this background. Its Israel density and pressure are $(1-\sqrt{f_R})/(4\pi R)$ and $[(1-1/R)/\sqrt{f_R}-1]/(8\pi R)$, respectively, where $f=1-2/r$. For the perturbations specify the effective interior directly on the surface after reduction to the two physical gravitational polarizations. It replaces all inner propagation. No matching to a particular microscopic shell perturbation law is assumed. The model is a GR exterior with a material timelike boundary.

Use the even Zerilli–Moncrief and odd Cunningham–Price–Moncrief variables $X$ in the conventions of Martel and Poisson. In tortoise coordinate $x=r+2\log(r/2-1)$ the exterior quadratic Lagrangian for each real harmonic is proportional to $\tfrac12\int_{x_R}^\infty(\dot X^2-X'^2-VX^2)dx$. In the same normalization add at $x_R$
$$-\tfrac12 h X_R^2+\tfrac12(\dot Q^2-\omega_0^2 Q^2)+k Q X_R,\qquad \omega_0=1/10.$$
Use the same oscillator parameters for the five real even quadrupoles. In other sectors retain only the spring. This rotationally invariant constitutive law uses time at infinity, i.e. the material frequency in proper time is $\omega_0/\sqrt{f_R}$. Take positive $h$ of order one, for instance in $(1,2)$, and sufficiently small fixed $k>0$ with $k^2<h\omega_0^2$. The spring may depend on parity and degree. The energy is positive by completing the square in $Q$ and by positivity of both exterior potentials. There is no heat bath. Variation gives
$$X'_R=h X_R-kQ,\qquad \ddot Q+\omega_0^2 Q=kX_R.$$
The boundary flux of the exterior exactly balances the time derivative of the internal plus interaction energy. Retarded radiation damps the coupled mode. The static comparison eliminates $Q$ by minimizing its potential at each time. Thus the spring becomes $h_s=h-k^2/\omega_0^2$. This matches the full zero-frequency boundary response. In particular if $P,D$ are the independent static exterior solutions normalized to growing and decaying multipoles, the ratio of induced to applied coefficients is $-(P'-h_sP)/(D'-h_sD)$ at the surface in both models. It is this same static Love datum, with the radius dependence included, that is held fixed. Both calculations keep relativistic wave propagation outside the star.

## Full flux by one-dimensional integrals

Take $\Omega$ in $[0.046,0.054]$ so $r_p=\Omega^{-2/3}>6$. Set $\omega=m\Omega$, with $m$ now the azimuthal integer. At positive $\omega$ use $e^{-i\omega t}$ and
$$X''+(\omega^2-V)X=q S,\qquad
V_o=f[\ell(\ell+1)/r^2-6/r^3],$$
$$V_e=2 f\frac{n^2(n+1)r^3+3n^2r^2+9nr+9}{r^3(nr+3)^2},\qquad n=(\ell-1)(\ell+2)/2.$$
For reproducibility, $S$ is the harmonic source of Martel and Poisson, Eqs. (4.27) and (5.16), multiplied by $f$ to convert their two-dimensional d'Alembertian and divided by $q$. Equivalently apply those projections to the unit source
$$\frac{T^{\mu\nu}}q=
\frac{u^\mu u^\nu}{u^t r^2}\delta(r-r_p)\delta(\cos\theta)\delta_{2\pi}(\varphi-\Omega t),\qquad
u^\mu=(1,0,0,\Omega)/\sqrt{1-3/r_p}.$$
There is no Fourier normalization factor in the coefficient of the single harmonic exponential. Use spherical harmonics of unit norm. Defining $\mathcal I(y)=\int yS\,dx$ means simply testing those delta and first-derivative distributions, with $dx=dr/f$. In the even 22 sector the source is real up to an overall phase with a nonzero derivative term from the radial derivative of the orbit's projected stress trace.

Let $v,w$ solve the homogeneous equation with surface data $(1,0),(0,1)$ respectively. For the outgoing solution use
$$u(x)=e^{i\omega x}+\int_x^\infty\frac{\sin[\omega(t-x)]}{\omega}V(t)u(t)\,dt,\qquad \beta=u'_R/u_R.$$
This and the analogous forward integrals for $v,w$ (replace infinity by initial data at $x_R$ and use $\sin[\omega(x-t)]$) are convergent successive-integral specifications. The tail potential is integrable. The Wronskian gives $\operatorname{Im}\beta=\omega/|u_R|^2>0$. Write $J=\mathcal I(v+h w)$, $C=\mathcal I(w)$, $D_b=\beta-h$ and $\delta=\omega_0^2-\omega^2$. The outgoing coefficient divided by $q$ is
$$Z_d=\frac{\delta J-k^2 C}{u_R(\delta D_b+k^2)},\qquad
Z_s=\frac{\omega_0^2 J-k^2 C}{u_R(\omega_0^2 D_b+k^2)}. \tag{1}$$
Indeed the left homogeneous solution has slope $h-k^2/\delta$ at unit surface value. Its product with the outgoing solution divided by their Wronskian gives the radial Green function on the respective sides of the source. Equation (1) removes the singularity of the bare oscillator and keeps the complex radiative self-energy. In all uncoupled modes take $Z_d=Z_s=J/(u_R D_b)$. Negative frequencies follow by reality and stationary modes carry no luminosity.

For either prescription $j=d,s$ set
$$F_j=\frac1{32\pi}\sum_{\ell\ge2}\frac{(\ell+2)!}{(\ell-2)!}\sum_{m=1}^\ell (m\Omega)^2
\big(|Z^e_{j,\ell m}|^2+|Z^o_{j,\ell m}|^2\big). \tag{2}$$
This includes the negative-frequency partners. The luminosity is $q^2 F_j$. At fixed frequency the material work averages to zero by the energy identity, so there is no missing internal absorption term. The angular momentum flux is the luminosity divided by $\Omega$. A change of stored energy on the slow evolution contributes at higher order for fixed linewidth.

The sum has the usual exterior angular momentum barrier convergence here. For large $\ell$, $V/\ell^2=f/r^2+O(1/\ell)$ decreases from the surface outwards. It exceeds $(m\Omega/\ell)^2$ by a uniform margin from the surface to a fixed distance beyond the orbit, since $r_p>6$ and $f(r_p)/r_p^2-\Omega^2=(r_p-3)/r_p^3$. The inner positive-Robin solution is increasing in this forbidden region. There is no inner oscillatory well at high degree. Under-barrier propagation to the outer turning point suppresses the outgoing coefficient exponentially in $\ell$ while the source has only polynomial factors. More explicitly the barrier exponent contains $\ell\int_{x_p}^{x_p+c}\sqrt{f/r^2-(m\Omega/\ell)^2}\,dx$ for some fixed $c>0$. The outgoing solution continued inward has the growing branch there by the simple turning-point connection, and its logarithmic derivative has opposite sign in real part to the left solution's. For $m/\ell\to0$ rescale $r$ by $\ell/\omega$ near the outer turning point to obtain the same simple connection. The additional barrier only increases the exponent. These estimates justify retaining the whole sum in (2).

## Phase including a finite passage

Let $e=(1-2\Omega^{2/3})/\sqrt{1-3\Omega^{2/3}}$ and $W=-2\Omega\,de/d\Omega>0$. With the same initial phase, the result for the twice-orbital GW phase is
$$\Phi_d(\Omega)-\Phi_1=\frac1q\int_{\Omega_1}^{\Omega}\frac{W(t)}{F_d(t)}dt,\qquad
\Delta\Phi_{\rm dyn}(\Omega)=\frac1q\int_{\Omega_1}^{\Omega} W(t)\frac{F_s(t)-F_d(t)}{F_d(t)F_s(t)}dt. \tag{3}$$
Equations (1)–(3) are functions of only specified wave quadratures, without a fitted flux or unknown tidal response. They follow by balancing $q\dot e=-q^2 F$. In the equatorial circular problem the only radiating coupled pair is $m=\pm2$ by equatorial symmetry. Thus the numerator of the second integral contains just this pair, whereas the denominator uses every mode. The result includes the nonresonant frequency dependence on the full band. The additional argument of an outgoing complex amplitude is of order $q^0$, outside the stated order.

Here is an analytic evaluation within the resonance, where a static expansion of (1) fails. Evaluate the following coefficients at $\Omega_*=\omega_0/2$ in the even 22 channel. Write $D_b^{-1}=b-i y$ with $y>0$. Let $f_0$ be the contribution of this pair to (2) at $k=0$, $B$ the remaining flux, $F_0=B+f_0$. Choose $h$ for which $J\ne0$ and $B>0$. Such choices are generic. The derivative source in even 22 is nonzero and $v,w$ are independent, so at most one value of $h$ loses this pair. A separate spring for even 33 avoids its exceptional value by the same argument. One can ensure a strictly positive background on the entire compact band by first fixing the 33 spring with nonzero amplitude at the centre. Its zeros are isolated and finite by analytic dependence of the left solution on the orbit. Choose the 44 spring to avoid the finite set of exceptional values at those zeros. The even $\ell=m$ projected density has nonzero spherical harmonic on the equator for all these degrees.

Use
$$z=\frac{\omega_0^2-4\Omega^2+k^2 b}{k^2y},\qquad
a=\frac{b+C/J}{y},\qquad d=\frac{f_0 a}{F_0},\qquad
s^2=\frac{B}{F_0}\left(1+\frac{f_0a^2}{F_0}\right).$$
The ratio $C/J$ is real. At bounded $z$ in the narrow-line limit $k\to0$, (1) gives
$$F_d=B+ f_0\frac{(z-a)^2}{z^2+1}+O(k^2),\qquad F_s=F_0+O(k^2).$$
The pole is at $\omega=\omega_0+k^2(b-iy)/(2\omega_0)+O(k^4)$, and the flux has an interference minimum. In particular a positive Lorentzian added to the flux would miss the minimum. For a finite passage from $z_i$ to $z_f<z_i$ the dynamical phase minus the static phase accumulated on that segment is
$$\frac{k^2 y W_*}{4q\omega_0 F_0}
\big[\mathcal P(z_i)-\mathcal P(z_f)\big]+O(k^4/q),\qquad
\mathcal P(z)=d\log[(z-d)^2+s^2]+\frac{1+d^2-s^2}{s}\arctan\frac{z-d}{s}. \tag{4}$$
Indeed $\mathcal P'=(1+z^2)/[(z-d)^2+s^2]-1$. The static phase on this segment to the same order is the prefactor times $z_i-z_f$. The elapsed dynamical time is the dynamical phase divided by $2\Omega_*$ to leading narrow-line order. The derivative in (4) is positive at $z=a$, and negative wherever $(z-a)^2>1+z^2$. This gives a resolved dephasing curve and an explicit sign test. Endpoints in (4) must lie in the stated scaled regime. The dispersive wings are included by (3), avoiding any arbitrary infinite-time step.

The adiabatic ordering is important. Hold $k$ fixed and take $q$ sufficiently small that $2|\dot\Omega|\ll\Gamma^2$ across the line, where $\Gamma=k^2y/(2\omega_0)+O(k^4)$, with no freely excited mode at entry. This inequality is possible since $|\dot\Omega|=qF_d/(-e')$ on the compact band. A causal pole convolution has memory $O(1/\Gamma)$. Replacing its chirped source phase over delay $\tau$ by the instantaneous linear phase has error bounded by $\sup|\dot\omega|\tau^2/2$. Integrating against $e^{-\Gamma\tau}$ gives an error relative to the resonant amplitude scale of order $\sup|\dot\omega|/\Gamma^2$, with a further small fractional change of the forcing over a damping time. Hence the finite-width passage above is the leading two-timescale result, including radiation reaction on the sweep. The narrow-line formula is an expansion of that leading coefficient after the adiabatic limit. A simultaneous limit violating this hierarchy would require evolving the retarded mode with its full memory.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015027/)

- [PC-015027, official shard 751](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/751.json) and [normalization challenge #8217](https://github.com/OpenRSI-Foundation/physics-commons/issues/8217).
- [Martel and Poisson](https://arxiv.org/pdf/gr-qc/0502028), sections IV–VI, for the projected Einstein sources and wave luminosity normalization.
- [Maggio, van de Meent and Pani](https://arxiv.org/abs/2106.07195) for circular inspirals with reflective boundary conditions. [Fransen et al.](https://arxiv.org/pdf/2005.12286) and [Avitan et al.](https://arxiv.org/abs/2306.00173) for resonance and Love-number comparisons.

## Prior work on this problem

The all-state search found a normalization challenge #8217 and no matching solution. Earlier work treated reflective compact surfaces and tidal phase shifts. This calculation ties the restoring force and radiative width to the same boundary action, freezes its zero-frequency response for the comparison, and integrates the inverse total flux through the interference profile.
