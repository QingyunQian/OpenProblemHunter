# PC-2766 · Charge relaxation versus frozen charge in a weak-field chiral plasma

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Nonlinear chiral magnetic evolution with charge damping in the radiation era](https://openrsi.foundation/openrsi-physics/commons/p/PC-002766/)

**Partial result**

At second order in amplitude, retaining longitudinal inertia gives a resonant generated-power peak larger by a factor asymptotic to 1/(e²g⁶) than Gauss-consistent Ohmic relaxation, but both give the same leading late generated field and transfer delay. The smaller peak ratio g²/e² and the g⁴ suppression of the late amplitude apply only against a frozen-charge driver. Strict quasineutrality deletes this drive.

Order-ε² charge-driven field (order-ε⁴ power) and integral scale in an explicitly specified weak-field closure. No unstable chiral mode, nonlinear saturation by feedback or developed turbulent inverse cascade is resolved.

## A weak-field nonlinear experiment

I give an analytic benchmark in which charge transport generates magnetic power by mode coupling. A peak here means a maximum of the driven response in the specified epoch. All seeded and driven modes have $p\ge k>C\mu_5(0)$, so none is chirally unstable. Flow and axial feedback occur beyond the order of this peak. A separate magnetic seed provides a nonzero initial integral scale. The input has no uniform guide field. This tests growth driven directly by the convective charge current, without assuming a homogeneous-charge instability or a turbulent steady state.

Use a flat radiation epoch starting at a temperature well above the electron mass and below electroweak restoration, for example 10 GeV. Treat the electron–positron component as relativistic with other radiation included in the expansion. Use conformal time $t$ in inverse comoving plasma-frequency units, $a=1+\mathcal H_i t$, $T=T_i/a$, and take $\mathcal H_i\ll g^5$ over the experiment. The fields are comoving, in units with plasma frequency, comoving enthalpy density and light speed one. Physical magnetic energy density has a further $a^{-4}$ factor and lengths a factor $a$ in addition to the units. Use constant comoving transport coefficients over this short interval. Let $0<g\ll1$ be a current collision rate, $k=g^2$, viscosity $\nu=1/(4g)$, axial diffusivity $D_5=1/(3g)$, flip rate $\Gamma=g k^2>0$ and charge susceptibility $\chi=3$. These are model parameters with a relativistic sound-speed term $1/\chi$. For instance one can set $g=10^{-2}$ in the integral solution. The hierarchy is a family of plasma closures, not a precision calculation of transport coefficients of the Standard Model.

### Dynamical closure

Use one periodic coordinate $z$ of period $2\pi/k$, divergence-free transverse fluid velocity $v$ and transverse $B$. Retain all three electric and current components. With a positive anomaly coefficient $C$, axial susceptibility $\chi_5>0$ and axial chemical potential $\mu_5$, use
$$B_t=-\nabla\times E,\quad E_t=\nabla\times B-J,\quad \rho=\partial_z E_z,\quad
J=j+\rho v+C\mu_5 B,$$
$$j_t+gj=E+v\times B-\nabla\rho/\chi,\quad
v_t=\nu v''+\mathcal P_\perp(\rho E+J\times B),$$
$$\chi_5(\partial_t+\Gamma-D_5\partial_z^2)\mu_5=C E\cdot B. \tag{1}$$
Primes here are spatial. This is a two-current inertial, incompressible closure in the radiation rest frame. It retains current inertia also transversely on plasma time scales. The velocity advection term vanishes in this geometry and the longitudinal pressure enforces incompressibility. The divergence of an axial current proportional to $\rho B$ vanishes as well. We neglect higher kinetic moments and vortical transport. Fix $C,\chi_5$ at any positive finite values, e.g. one in model units. The following leading power result depends on the specified $C\mu_5$.

Gauss and Ampère imply $\rho_t=-\partial_z j_z$. As a check, the space-average energy
$$\tfrac12\langle E^2+B^2+j^2+v^2+\rho^2/\chi+\chi_5\mu_5^2\rangle$$
has derivative $-\langle g j^2+\nu |v'|^2+\chi_5(\Gamma\mu_5^2+D_5|\mu_5'|^2)\rangle$. The convective and chiral work terms cancel between the sectors and the longitudinal pressure-current term cancels by continuity. This rules out using an undamped prescribed longitudinal driver in (1).

Let $e_{hp}=\hat x\sin(pz)+h\hat y\cos(pz)$ for $h=\pm1$, so $\nabla\times e_{hp}=hp\,e_{hp}$ and each has mean square one. Set
$$v(0)=\varepsilon\hat x\cos(2kz),\quad E_z(0)=-\varepsilon\cos(3kz)/3,\quad
\rho(0)=\varepsilon k\sin(3kz),\quad j_z(0)=0,$$
$$A=\frac{\varepsilon^2 k^2}{4g},\qquad B(0)=A e_{+,6k},\qquad
C\mu_5(0)=k/2,\qquad E_\perp(0)=0,\quad
j_\perp(0)=\nabla\times B(0)-(k/2)B(0).$$
Initial axial fluctuations vanish. The volume is globally neutral and the net magnetic flux is zero. Take $\varepsilon\to0$ at each fixed $g$, then the weak-collision limit for the simple closed peak formulas. Observe through $0\le T_s=gk^2t\le 1+|\log g|$ within the radiation epoch, requiring $\mathcal H_i(1+|\log g|)\ll g^5$. This ordering makes the small-field errors controllable even on the slow resistive interval.

## Calculation through the first generated magnetic power

At first order
$$v^{[1]}=\varepsilon e^{-k^2t/g}\hat x\cos(2kz),\quad
E_z^{[1]}=-\varepsilon L(t)\cos(3kz)/3,\quad
L=e^{-gt/2}[\cos(\omega t)+(g/2\omega)\sin(\omega t)],\quad
\omega^2=1+3k^2-g^2/4.$$
Indeed $E_{z,tt}+gE_{z,t}+E_z-E_z''/3=-(v\times B)_z$. Set $\kappa(t)=(k/2)e^{-\Gamma t}$. There is no first-order transverse magnetic drive. The nonlinear term $\rho v$ has equal coefficients
$$F(t)=\varepsilon^2 k\,e^{-k^2t/g}L(t)/4$$
in each of $e_{\pm,k}, e_{\pm,5k}$ by the sine product identity. Thus low and high wavenumbers arise at the same perturbative order. Dropping the charge-flow term would give neither mode.

For $p=dk,\ d=1,5,6$, the following three-by-three integral matrix computes all magnetic coefficients through order $\varepsilon^2$. Define $F_d=F$ for $d=1,5$ and zero for 6. With $X=(b,E_h,j_h)^T$,
$$M_{hp}(t)=
\begin{pmatrix}0&-hp&0\\hp-\kappa&0&-1\\0&1&-g\end{pmatrix},\quad
X(t)=U(t,0)X(0)-\int_0^t U(t,s)(0,F_d(s),0)^Tds,\tag{2}$$
where $U$ is the time-ordered exponential of $M_{hp}$, equivalently the sum of all ordered integrals of its products starting with the identity. The series is absolutely convergent on every specified finite interval by the exponential majorant. Use the projected initial data above. For $d=6$ only the positive helicity is present. In this geometry $v\times B$ has no transverse part, so (2) retains every second-order drive. In either calculation below the shell powers, magnetic energy and integral length (using inverse wavenumber convention) are
$$P_d=\sum_h |b_{h,dk}|^2,\qquad \mathcal E_B=\tfrac12\sum_d P_d,\qquad k\xi_B=\frac{\sum_d P_d/d}{\sum_d P_d}. \tag{3}$$
The absolute error in the powers at fixed $g$ is $O_g(\varepsilon^6)$ and the length ratio has error $O_g(\varepsilon^2)$ where the leading denominator is nonzero.

The response of the fluid is included. For example the first new transverse velocity is
$$v^{[3]}=\int_0^t e^{\nu(t-s)\partial_z^2}\left[\rho^{[1]}E_\perp^{[2]}+
j_z^{[1]}\hat z\times B^{[2]}\right](s)\,ds,$$
where $j_z^{[1]}=-\partial_t E_z^{[1]}$ and the superscripts include their small factors. In particular the force from the seed and longitudinal current is nonzero. The correction to $E_z$ at this order is convolution of $-(v^{[1]}\times B^{[2]})_z$ with the damped longitudinal sine Green function (replace $3k^2$ by $p^2/3$ in $\omega^2$ for each spatial mode). Axial feedback is the convolution of $C E_\perp^{[2]}\cdot B^{[2]}/\chi_5$ with $e^{(D_5\partial_z^2-\Gamma)(t-s)}$. The new velocity changes $\rho v$ only at fourth order. These order statements follow also by iterating (1). For fixed positive $g$ the linear damped wave and heat propagators on a finite interval bound the mild equations near the zero-field trajectory. Use smooth periodic data, tracking $E_z$ with one extra derivative by its wave equation and $j_z$ by its time derivative. The remaining products are bounded in a one-dimensional Sobolev algebra of order above $3/2$. Small-data iteration on successive finite subintervals gives the stated expansion with constants allowed to depend on $g$ and the endpoint.


## The quasi-static comparison with frozen charge

Use the same shear, magnetic, axial and charge inputs and the same viscosity, flip and conductivity. Specify the quasi-static convention since this choice matters. Set $J=\nabla\times B$ and discard current inertia in Ohm's law, so
$$E=-v\times B+\nabla\rho/\chi+g(\nabla\times B-\rho v-C\mu_5 B).$$
Retain Faraday, the force law and the axial equation. Here $\rho_t=-\nabla\cdot J=0$. The charge pattern is stationary, also what a passive conserved charge would do in this shear. This is the MHD extrapolation with a stored charge fluctuation. It cannot impose the longitudinal Maxwell constraint at the same time, since its algebraic electric field does not in general have divergence $\rho$. This loss of a physical degree of freedom is part of the comparison. Only the dynamical model takes independent electric and current initial data. Imposing strict quasineutrality instead would discard the specified charge fluctuation altogether.

Put $u(t)=g k^2 t$, $F_0=\varepsilon^2 k/4$ and
$$G_{dh}(t,s)=\exp[-d^2(u(t)-u(s))+(hd/2)(e^{-u(s)}-e^{-u(t)})].$$
At magnetic order the quasi-static solution is exactly
$$b^{Q}_{h,dk}=G_{dh}(t,0)b(0)+hp g F_0\,\boldsymbol 1_{d\ne6}\int_0^t G_{dh}(t,s)e^{-k^2s/g}ds. \tag{4}$$
This results from the transverse component of Ohm's law. The pressure and $v\times B$ terms are longitudinal. The force correction to the shear is the heat integral as before with the algebraic $E$ and $J_z=0$. Products enter at the same or higher orders. In particular the driven waves persist because charge outlives the shear. Define
$$A_Q=\varepsilon^2 g^2/4,\qquad A=g A_Q.$$
For $t\gg g/k^2$, the generated amplitudes are $hd A_Q G_{dh}(t,0)[1+o(1)]$ as $g\to0$. Indeed $G(t,s)/G(t,0)=1/G(s,0)$ differs little from unity on the forcing time scale $u(s)=O(g^2)$ and is bounded by $\exp[(d^2+d/2)u(s)]$. Also $0<G(t,s)\le1$. Hence the maximum of $P_1+P_5$ is $52 A_Q^2[1+o(1)]$, reached to leading order for $g/k^2\ll t\ll1/(gk^2)$. At that maximum $k\xi_B\to12/52$. Subsequently (3) and (4) give the helicity-dependent decay and transfer toward $k\xi_B=1$ on the $u=O(1)$ scale.

## Dynamical peak and the surviving field

In the next estimates work with the calculated coefficients of order $\varepsilon^2$, taking the small-field limit first. For either generated shell the zero-$\kappa$ Laplace transfer following from (2) is
$$\widehat b=\frac{hp(s+g)\widehat F}{s^3+gs^2+(1+p^2)s+gp^2},\qquad
\widehat F=F_0\,\frac{s+k^2/g+g}{(s+k^2/g)^2+g(s+k^2/g)+1+3k^2}.$$
The longitudinal and transverse oscillators are nearly resonant. On the layer $0\le t\le t_*=40|\log g|/g$ the leading solution is
$$b=hp F_0 e^{-gt/2}\frac{t}{2}\sin t+o(A).\tag{5}$$
For clarity, integrating the driven electric oscillator and then Faraday gives
$$b=hp\int_0^t H(t-s)[F(s)-(hp-\kappa(s))b(s)]ds,$$
where $H$ is the time integral from zero of $e^{-gt/2}[\cos(\Omega t)+(g/2\Omega)\sin(\Omega t)]$, $\Omega^2=1-g^2/4$. Uniformly $H=e^{-gt/2}\sin t+O(g)$ by direct integration. Replacing $F$ by $F_0 e^{-gt/2}\cos t$ has integrated absolute error $O(F_0)$ on this interval by the $O(g^2)$ frequency shift and $k^2/g=g^3$. The feedback operator has sup norm at most a constant times $k^2t_*=o(1)$. The remaining sine–cosine convolution gives (5). The seed remains $A[1+o(1)]$ there by the same bounded kernel, including an initial current of size $O(kA)$.

The envelope of $t e^{-gt/2}/2$ peaks at $2/g$ and a sine extremum lies within a bounded time of that point. Writing $\mathrm e$ for Euler's number, the dynamical peak and the correlation length there are
$$\max(P_1+P_5)=52 A^2/\mathrm e^2\,[1+o(1)],\qquad
k\xi_B\longrightarrow\frac{1/6+12/\mathrm e^2}{1+52/\mathrm e^2}.\tag{6}$$

It is important to compute the residual independently of the error in (5). For $\ell=hp-\kappa(t)$ the exact slow coordinate
$$Y=b+hp j_h-hp g E_h,\qquad Y'=hp g(F_d-\ell b)$$
eliminates the fast derivatives. The integral of $F$ through the layer is $g F_0[1+o(1)]$ by $\widehat F(0)$ and the exponential tail. The magnetic feedback contributes $O(g k^2 t_* A)=o(g^3 A)$ to $Y$. Thus at layer exit the generated slow amplitude is $h d g^3 A[1+o(1)]$, and the seed coordinate is $A[1+o(1)]$.

Here are error bounds for propagating this small remainder. The fast pair $W=(E_h,j_h)$ obeys the constant oscillator with matrix $\left(\begin{smallmatrix}0&-1\\1&-g\end{smallmatrix}\right)$ and drive $(\ell b-F_d,0)$. Its propagator is bounded by a constant times $e^{-g t/2}$. On the layer this gives $|W|\lesssim k A/g+ F_0 t e^{-gt/2}$ for the generated shells. Over the second half of the layer one needs a sharper estimate. There $Y=O(g^3 A)$ by the same integral bound and $b=Y+O(k|W|)$. Absorbing the $O(k^2)W$ perturbation into the exponential gives decay at least $e^{-g(t-s)/3}$ and hence $W(t_*)=O(k g^3 A/g)$, with the initial and forcing tails negligible. For the seed use $A$ instead of $g^3 A$.

Beyond the layer divide $Y,W,b$ by $G_{dh}(t,t_*)$. This changes the damping rate by only $O(gk^2)$. In these variables the same fast estimate bounds $W$ by its exit value plus $O(k/g)$ times the supremum of $Y$ and a negligible forcing tail. The relative difference of $b$ from $Y$ in supremum norm is therefore $O(k^2/g)$ on the scale of the exit amplitude and the running supremum. In the equation for rescaled $Y$ the homogeneous term cancels, leaving an integrated error bounded by $O((1+|\log g|)k^2/g)$ times that same scale. This tends to zero and closes the bound. It proves uniformly after the layer
$$b_{h,dk}=h d g^3 A G_{dh}(t,0)[1+o(1)]\quad(d=1,5),\qquad b_{+,6k}=A G_{6+}(t,0)[1+o(1)].\tag{7}$$
In particular there is no larger late peak.

## Quasi-static transverse evolution with Gauss's law and Ohmic charge relaxation

Keep the transverse Ohm law in (4) but keep longitudinal displacement current, $E_{z,t}=-j_z$, and $\rho=\partial_z E_z$. Set $g j_z=E_z+(v\times B)_z-\partial_z\rho/3$. This imposes the initial longitudinal field and charge, with the longitudinal current set algebraically. It cannot also match the inertial datum $j_z(0)=0$. At first order the pressure term increases the relaxation rate to $(1+3k^2)/g$ for the specified $3k$ mode. Thus in (4) replace the decay rate $k^2/g$ by
$$
\lambda=(1+3k^2+k^2)/g .
$$
Indeed the extra $k^2/g$ comes from shear decay. Since $0<G\le1$, the magnitude of each generated coefficient is bounded by $p g F_0/\lambda$. At $t=g|\log g|$ this bound is attained to relative $o(1)$ for all four coefficients. After this layer the same integrability estimate as in (4), now with forcing duration $O(g)$, gives
$$
b^{O}_{h,dk}=hd\, g^3 A\,G_{dh}(t,0)[1+o(1)],\qquad
\max(P_1^O+P_5^O)=52 g^6 A^2[1+o(1)] .
$$
Here $k g^2 F_0=g^3 A$. In particular (7) agrees at leading order with this *relaxing* comparator. The generated peak is smaller than (6) by a factor asymptotic to $\mathrm e^2 g^6$. At that early Ohmic peak the seed still dominates, $k\xi_B\to1/6$ (resistive attenuation is negligible up to the peak, since approaching the upper bound requires $u=o(1)$). The late crossover calculated below is shared. This is a formal algebraic Ohm comparison on a time scale shorter than the inertial relaxation time, which is exactly where it misses the oscillatory peak.

In standard strictly quasineutral chiral MHD one drops $\rho v$ and the independent longitudinal fluctuation. With the otherwise matched initial fields the transverse source vanishes here, the seed follows $A G_{6+}$, and $k\xi_B=1/6$ at this order. This comparator cannot accept the initial nonzero charge as a free input. Thus the late suppression relative to frozen charge measures loss of a sustained source. It cannot be attributed uniquely to inertia.

## Interpretation

The dynamic to **frozen-charge** ratio of peak generated powers is $g^2/\mathrm e^2[1+o(1)]$. The ratio of corresponding post-transient generated amplitudes is even smaller, $g^4[1+o(1)]$. A control changes only the longitudinal source in (2) to its static-charge value $F_0 e^{-k^2t/g}$. The coordinate $Y$ then receives an impulse $hp g F_0 g/k^2$ to leading order. Indeed the oscillator estimate gives $|W|\lesssim(F_0+k\sup |Y|)/g$ during forcing, so $b-Y=O(k F_0/g)+O(k^2\sup |Y|/g)$, both small on the $A_Q$ scale. Integrating to $t=|\log g|\,g/k^2$ costs $O(g^2|\log g|)$ in resistive time. This recovers (4) to leading order after forcing even with transverse inertia. Longitudinal oscillation and charge damping have removed almost the entire coherent impulse in (1).

After the early peak the dynamical integral scale returns close to its seed value $1/(6k)$. By (7) the eventual change to dominance of $k$ occurs at
$$u=\frac{3}{35}|\log g|+O(1),$$
from comparing $e^{-36u}$ with $g^3e^{-u}$, with bounded axial factors and a negligible fifth harmonic at crossover. By the endpoint $k\xi_B\to1$. Thus the long-wave migration survives with a delay and much less magnetic power. It consists of nonlinear production at a difference frequency followed by selective decay. No claim of a scale-free turbulent inverse cascade or a universal suppression factor follows from this experiment.

### Extension to finite weak amplitudes

For an all-orders integral prescription, use (2) on every transverse Fourier mode, adjoining the other real quadrature and using the zero-mode equations at $p=0$. In its forcing replace the second-order current by $\rho v+C(\mu_5-\kappa/C)B$ projected onto that mode. Use the full heat integrals for $v$ and $\mu_5$ in (1) and the full longitudinal damped sine integral just described. At order $m$ take the sum of products of coefficients of orders $a+b=m$ in every bilinear source (and the analogous sum over three orders for any expanded cubic product), with the order-zero axial term already in $M$. These recursions involve only earlier orders. The finite-interval small-data iteration above is analytic in $\varepsilon$ by the convergent bilinear majorant on each subinterval. Consequently summing the coefficients before forming (3), now over all positive shells and quadratures, gives the nonlinear solution at sufficiently small nonzero amplitude. A uniform magnetic zero mode stays absent by Faraday. This also explains why retaining the Lorentz-driven flow does not require adding a new leading magnetic power here. In the quasi-static prescription use (4)'s scalar propagator with the same replacement of the current. The transverse force contains at most one derivative of $B$, controlled by the resistive and viscous heat propagators with an integrable inverse-square-root time bound. The same expansion applies.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002766/)

- [PC-002766 in official shard 138](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/138.json) and [earlier archive #6550](https://github.com/OpenRSI-Foundation/physics-commons/issues/6550).
- [Charge-flow magnetic growth](https://arxiv.org/pdf/2607.22815) and [relativistic chiral MHD](https://arxiv.org/pdf/2607.22816) for the motivation and role of the longitudinal response. Equations (1) specify the closure used here.

## Prior work on this problem

[#6550](https://github.com/OpenRSI-Foundation/physics-commons/issues/6550) reports archived records. This benchmark separates transient resonance, charge decay and the slow magnetic field with explicitly different longitudinal closures.
