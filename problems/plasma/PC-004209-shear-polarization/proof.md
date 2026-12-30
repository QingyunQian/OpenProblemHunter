# PC-4209 · A finite-time shell coefficient for shear-to-pseudo conversion

**Partial result.** Partial result at fixed Galerkin cutoff. The pressure estimate requires the unknown solution. A power law across inertial scales would require additional scale-uniform coefficient and shell-energy estimates. The packet runs span one interaction time.

[Maron and Goldreich](https://arxiv.org/pdf/astro-ph/0012491), §6.2.2 and Fig. 13, already gave the order $(k_z/k_\perp)^2$ converted fraction and a run starting with shear waves alone. I withdraw any priority claim for those observations. Here two forced passive equations determine the shell coefficient from the limiting perpendicular evolution at fixed cutoff and time.

## Observables

Take a uniform guide field along direction 3 and write $z^\pm=v\pm b$ with $b$ in velocity units. For $p=|k_\perp|>0$ define the orthonormal transverse pair
$$
 e_s=(k_y,-k_x,0)/p,\qquad
 e_p=(k_3 k_x,k_3 k_y,-p^2)/(p|k|).
$$
For a shell $S$ let $E_S$ be the sum of $|z^+|^2+|z^-|^2$ there, a common multiple of total fluctuation energy. Let $E_\pm$ and $C$ be the squared norms and real cross inner product of $e_s\cdot z^\pm$ within $S$. Direct expansion gives
$$
 f_s=(E_++E_-)/E_S,\qquad
 r_s=\frac{E_+-E_-}{\sqrt{(E_++E_-)^2-4C^2}} .
$$
The correlation is undefined if either projected physical field is zero. This is the normalized real inner product across modes, with no subtraction of a guide field inside a nonzero shell. A pure shear mixture may have $r_s=0$ when balanced, or $r_s=\pm1$ with one Elsasser sign. Shear fidelity and signed alignment answer different questions.

## A pressure bound independent of a frequency ridge

For equal viscosity and magnetic diffusivity $\nu\ge0$ the equations are
$$
 (\partial_t\mp V_A\partial_3+z^\mp\cdot\nabla-\nu\Delta)z^\pm=-\nabla P,\qquad
 -\Delta P=\partial_i\partial_j(z_i^-z_j^+).
$$
Suppose the initial perturbations are entirely shear. In a periodic domain the parallel component $w^\pm=z^\pm_3$ is advected by a divergence-free velocity, with sole source $-\partial_3P$. Taking the parallel energy inner product and discarding nonpositive diffusion gives $\|w^\pm(t)\|_2\le\int_0^t\|\partial_3P\|_2\,ds$. Here and below norms use volume averages. The same argument works for orthogonal Fourier truncation. For any nonaxial shell with $E_S>0$,
$$
 1-f_s=\frac{\sum_{S,\pm}(1+k_3^2/p^2)|w^\pm(k)|^2}{E_S}
 \le \frac{2(1+\chi_S^2)}{E_S}
       \left(\int_0^t\|\partial_3P\|_2\,ds\right)^2 ,
 \quad \chi_S=\sup_S|k_3|/p.
$$
This is sufficient even with strong transfer and arbitrary phase broadening. It can be loose for a weakly populated shell. One can sharpen it by evaluating the exact forced advection solution $w^\pm(t)=-\int_0^t U_\pm(t,s)\partial_3P(s)\,ds$, where $U_\pm$ propagates the measured advecting field and diffusion. Retain only the shell of that integral in the equality above. The bound itself needs neither a locality hypothesis nor an assumption that power cannot cross shells.

Exact persistence throughout an interval requires and suffices that $\partial_3P=0$ throughout it, for initially zero parallel components, with the zero mode fixed. Generic shear modes couple. For example take $z^+$ proportional to $\hat y\cos(x+\epsilon z)$ and $z^-$ proportional to $\hat x\cos(y+\epsilon z)$. The double divergence of their product contains $\sin(x+\epsilon z)\sin(y+\epsilon z)$, hence a nonzero parallel pressure gradient at the sum mode. Its parallel amplitude begins linearly in time. At fixed amplitude and $\epsilon\ll1$ its power begins at order $\epsilon^2 t^2$.

## Aspect ratio at fixed strength

In units of perpendicular scale and packet speed, write $\nabla=(\partial_1,\partial_2,\epsilon\partial_\zeta)$ and $V_A=1/\epsilon$. This keeps linear propagation and nonlinear distortion comparable. At fixed Fourier cutoff on this coordinate box and fixed dimensionless time, nonaxial data independent of $\epsilon$ and initially shear obey
$$
 1-f_s(S,t)=\epsilon^2
 \frac{\sum_{\pm}\|\mathcal P_S W^\pm(t)\|_2^2}{E_S^{(0)}(t)}
 +O(\epsilon^4)
$$
when the limiting shell energy is positive. Here $Z^\pm$ are the limiting perpendicular solutions obtained by setting $\epsilon=0$ in the rescaled equations with $\mp\partial_\zeta$ retained. The pressure $P_0$ has zero perpendicular mean. The coefficient is obtained from
$$
 (\partial_t\mp\partial_\zeta + Z^\mp\cdot\nabla_\perp-\nu\Delta_\perp)W^\pm
 =-\partial_\zeta P_0,\qquad W^\pm(0)=0
$$
with the same truncation. Thus the leading conversion can be predicted by two forced scalar problems on the strongly interacting reduced solution.

To prove this, use the projected finite-dimensional system. For $p>0$ the Leray matrix is analytic at zero aspect ratio. For $p=0$ and nonzero longitudinal index use the constant projection onto directions 1 and 2, its continuation from positive $\epsilon$. Such axial modes have zero parallel velocity. The perpendicular-mean pressure at nonzero longitudinal index is minus the corresponding coefficient of $w^-w^+$, by the pressure equation, so it vanishes at leading order. Dissipation and ideal skew advection bound the finite system for any fixed interval. Smooth parameter dependence and the symmetry $(\epsilon,w)\mapsto(-\epsilon,-w)$ give $z_\perp=Z+O(\epsilon^2)$ and $w=\epsilon W+O(\epsilon^3)$. Inserting these expansions proves the formula. No uniform-in-cutoff analyticity is assumed. The preceding pressure inequality holds directly for smooth continuum solutions. For a family of packets with $k_\parallel\propto k_\perp^\gamma$, $\gamma<1$, comparable dimensionless profiles and bounded leading coefficients, the one-interaction leakage scales at most as $k_\perp^{-2(1-\gamma)}$, for instance $k_\perp^{-2/3}$ at $\gamma=2/3$. This concerns newly generated pseudo energy. Inherited pseudo modes can be advected into a shell without this suppression.

## Measurement in a nonlinear 3D ensemble

The verifier solves the two full vector equations in the above coordinates for one unit of time with $\nu=0.015$. Initialize Fourier packets in $1\le p^2\le5$, longitudinal indices $\pm1$, with independent Gaussian shear coefficients and conjugate symmetry. The rms perpendicular gradient of each sign is normalized to 1, giving equal nominal distortion and propagation times. In a second run that of the minus sign is 0.6. Equal gradients leave random energy imbalance. Four matched realizations are used for each parameter. This is the first nonlinear interaction of freely evolving disturbances. No assumption of a developed stationary cascade enters the result.

Use a strict componentwise two-thirds dealiasing mask, Fourier pressure projection, classical RK4 and $30^3$ points with 24 equal steps for the main runs. The verifier checks transversality, initial ideal nonlinear energy conservation separately for each sign and the shear/pseudo decomposition. The rms departure from freely propagating and diffusing fields, divided by the initial norm, is 0.36–0.38 for the equal-gradient runs. These states undergo appreciable nonlinear deformation. Axial power is reported separately and remains below $6\times10^{-5}$ on average.

| $\epsilon$ | oblique $f_s$ | oblique $r_s$ | pseudo fraction, $0<p<2.5$ | $2.5\le p<4.5$ | $4.5\le p<7.5$ |
|---:|---:|---:|---:|---:|---:|
|1|.97214|.0206|.02252|.07552|.04750|
|.5|.98722|.0203|.01087|.02850|.01758|
|.25|.99580|.0202|.00366|.00831|.00507|
|.125|.99885|.0201|.00101|.00218|.00132|

Oblique excludes $k_3=0$. The three perpendicular shells also include generated $k_3=0$ modes. At $\epsilon=.25$ the three respective shear correlations are .0201, .0120 and −.0747 with sample standard deviations .076, .139 and .072. At minus-to-plus gradient ratio 0.6 they become .512, .066 and −.314. The latter oblique $f_s=.99780$ and $r_s=.505$ illustrate that the near-zero correlation in the first ensemble is not required by shear preservation. These small ensembles illustrate dynamics and scatter, without precise population inference.

For seed 310 at $\epsilon=.25$ the oblique leakage is .0050814 at $24^3$, $30^3$ and $42^3$, and with halved time step at $30^3$, at printed precision. The last-shell correlation changes from −.07238 to −.07332 between the coarsest and finest grids. In the paired ensemble reducing aspect ratio from .25 to .125 reduces the oblique leakage by a factor of about 3.64, approaching the quadratic regime. Within one run the intermediate shell can have greater fractional conversion than either neighbor. Neither a universal dependence on $p$ alone nor a signed correlation can be inferred from critical balance alone.


## What the prefactor can and cannot tell us

In the two cosine example above put unit amplitude on each incident mode and take the shell to contain both incident and both product wavevectors with their negatives. At zero time $-\Delta P=\sin(x+\epsilon z)\sin(y+\epsilon z)$. The difference wave has zero parallel gradient. The sum wave has pressure $-\cos(x+y+2\epsilon z)/(4+8\epsilon^2)$. The squared parallel source norm is $\epsilon^2/[8(1+2\epsilon^2)^2]$ per sign. In the sum mode the conversion from parallel to pseudo power multiplies by $1+2\epsilon^2$. Dividing by the initial total energy one, the leakage starts at
$$
 \frac{\epsilon^2}{4(1+2\epsilon^2)}t^2+O(t^3).
$$
In particular the small-aspect prefactor starts at $t^2/4$. By contrast, rotating the second perpendicular wavevector to be parallel to the first and choosing its shear direction accordingly keeps perpendicular scales, parallel scales and incoming energies fixed but kills both advective products. There is no leakage. This shows explicitly why an aspect-ratio order estimate leaves even the vanishing of the prefactor undecided. For general packets the time-dependent pressure is unknown until the flow is solved. Neither this short-time comparison nor finite-cutoff smooth dependence gives a scale-uniform positive prefactor or a bound as the cutoff grows.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004209/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13729#issuecomment-8206189817) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/7a7a28be9943c550be7dc913930059796e1b6171/problems/plasma/PC-004209-shear-polarization) · [Sources and checks](README.md)
