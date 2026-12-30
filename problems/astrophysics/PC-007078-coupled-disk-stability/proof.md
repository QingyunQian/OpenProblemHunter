# PC-7078 · Column response tests for joint thermal and inflow stability in an opaque disk

**Partial result.** Conditional disk model. The cooling derivatives at fixed column and fixed temperature and the magnetic flux response during compression and mass exchange have not been determined for real AGN disks.

I credit Piran's stability criteria and Zheng et al.'s thermal threshold including advection. I work out the independent column constraints, paired counterexamples and a specific lagged response.

## Attribution and incremental test

The background is [Piran, ApJ 221, 652 (1978)](https://doi.org/10.1086/156069) and [Zheng, Yuan, Gu and Lu (2011), Eq. 16](https://arxiv.org/pdf/1103.0347). The instantaneous thermal and secular criteria below ($A>0,B>0$ for nonmarginal long waves) are Piran's criteria expressed in response derivatives. For scattering opacity, insert $n=2\gamma$ in the hydrostatic law below. Multiplication of the fixed-column $A$ by $(1+g+nm)/2$ gives $5g+2(n+2)m-2$. With an advected fraction $f$ and $Q_{\rm adv}/Q^+\propto H^2$, it gives instead

$$5g+2(n+2)m-2+f[6-8g-(8+2n)m].$$

This is the negative of the thermal instability discriminant in Zheng et al. in the same convention for the advected fraction. The quarter-pressure threshold and the advective thermal condition therefore receive no novelty claim.

The specific tests worked out here concern changing the independent column response at fixed thermal response, the opacity and mass-dependent flux inequalities, and an explicit finite stress-time transfer function. For example, for $0<m<1$, $g=0$, $n=2$, $c>0$, stability on the thermally damped branch requires

$$\mu>\frac{1-2m}{2m}-\frac{4(1-m)\ell}{mc}.$$

This is obtained by solving the combined secular inequality below. A measurement of $m$ and the thermal criterion alone leaves a full half-line of unstable column closures. The stress delay and the selected nonlinear loss law are model assumptions. No survey-level priority is asserted for such closures.

## Domain

Radiation dominance alone fixes neither mode. The discriminant for slow mass redistribution involves a *second*, independent response of the escaping flux to column mass. In the pure-radiation, constant-$\alpha$, radiatively cooled limit, let the effective transport depth obey locally
$\bar\tau\propto P_{\rm rad}^{-s}\Sigma^\ell$.
At negligible magnetic pressure, *both* long-wave modes decay precisely for

$$s>1,\qquad \ell>(1+s)/2$$

away from marginal cases. A steep opacity drop with temperature at unchanged density sensitivity can damp the thermal mode while leaving a growing ring mode. A toroidal field can change both inequalities. With electron scattering and conserved toroidal flux during compression, the magnetic threshold can be as low as one quarter of the total pressure. The response of that flux during *mass exchange* matters separately. I give the general criterion, its nonlinear limits and a luminosity response below.

These are local results in the height-integrated thin-disk description used in the question. They apply at wavelengths long compared with thickness and short compared with radius, on times long compared with vertical equilibration. Radial entropy gradients, winds and irradiation are neglected unless represented by a specified local loss. The perturbation of a flux integrated over height is what matters. Midplane opacity alone generally gives the wrong input. Neither a universal critical Eddington ratio nor a universal light curve follows from the problem data. Below I construct disks with the same thermal response and opposite inflow stability to demonstrate the nonuniqueness.

## Two slow modes and a stress relaxation time

Fix Keplerian angular frequency $\Omega$. Write $W>0$ for the magnitude of the vertically integrated outward stress, $Q^+=(3/2)\Omega W$, and $Q^-$ for total local heat loss, including any specified advective loss. Linearize at $Q^+=Q^-$. Put $x=\delta\ln T,\ y=\delta\ln\Sigma$ and write the logarithmic derivatives in that order as
$(a,b)=\nabla\ln W_{\rm eq}$ and $(c,d)=\nabla\ln Q^-$. All other equilibrated variables have already been eliminated. In particular $W_{\rm eq}(T,\Sigma)$ means the stress closure at a given instantaneous thermal state, before imposing heat balance.

For specific thermal entropy $S$, let $t=\Sigma T S_{\ln T}/Q^+>0$ and $\chi=-S_{\ln\Sigma}/S_{\ln T}$. In the radiation limit $S\propto T^3 H/\Sigma$, so
$\chi=(1-h_\Sigma)/(3+h_T)$ with $h_i=\partial\ln H/\partial\ln i$. The prescription assumes support does reversible work or its irreversible heating is included in $Q^+$. In units of $t$ the linearized first law, mass transport, and a single relaxation law for $w=\delta\ln W$ are

$$
\dot x-\chi\dot y=w-cx-dy,\qquad
\dot y=-q w,\qquad
r\dot w=a x+b y+\zeta-w.
$$

Here $r=t_{\rm stress}/t\ge0$ and $\zeta$ drives stress fluctuations. In the local Keplerian diffusion equation $\partial_{t_{\rm phys}}\Sigma=3\partial_R^2(\nu\Sigma)$, $W=(3/2)\Omega\nu\Sigma$. Hence $q=2t k^2W/(\Omega\Sigma)>0$ for a radial Fourier component $k\ne0$. Uniform surface density is conserved at $k=0$. For $r>0$ the losses in these equations must have no additional direct dependence on $w$. Instantaneous closures below take $r=0$ unless stated.

Put
$$
A=c-a,\qquad B=bc-ad,\qquad F=A+q(b+\chi a).
$$
The homogeneous determinant for time dependence $e^{p t_{\rm phys}/t}$ is
$$D(p)=r p^3+(1+rc)p^2+Fp+qB.$$
Thus for instantaneous stress, decay is equivalent to $F>0,\ B>0$. For delayed stress the first column of the cubic Routh table gives
$$1+rc>0,\quad F>0,\quad B>0,\quad (1+rc)F>rqB.$$
The final equality with the other three strict gives an oscillatory neutral pair. These tests refer to the retained modes. Extra independent dynamical fields require their own response equations.

With instantaneous stress and $A\ne0$ the small-$q$ poles are $-A+O(q)$ and $-q B/A+O(q^2)$. Indeed $dx/dy=(b-d)/A$ along the heat-balanced curve, so $d\ln W/d\ln\Sigma=B/A$. A negative derivative is the Lightman–Eardley criterion. For $A<0$ the equilibrium curve itself repels on the thermal time. The slow growing eigenvalue there is a linear statement and a generic perturbation leaves that curve before one can follow a slow cycle. At $A=0$ use the polynomial directly. For $B=0$ one root is zero and nonlinear terms matter.

Two checks on familiar limits follow. With radiation support, electron scattering and fixed $\alpha$, $(a,b,c,d)=(8,-1,4,-1)$, so $A=-4,\ B=4$ and the equilibrium stress slope is $-1$. If instead $\alpha\propto(P_{\rm gas}/P_{\rm rad})^\eta$ locally, the ratio scales as $\Sigma^2 T^{-7}$, giving $A=7\eta-4$ and $B=4+\eta$. This recovers the published $4/7$ stress threshold. Even a thermally stable branch can be overstable with delayed stress. For example $(a,b,c,d)=(8,-1,8.01,-3)$, $\chi=2/7,\ q=0.1$ gives decay at $r=0$ and a growing conjugate pair at $r=1$. These loss derivatives are produced by the local opacity slopes $u=1,v=-0.01$ defined below. This is a sensitivity test, with no fitted stress delay.

## What the magnetic and opacity measurements must constrain

Take $P=\Sigma\Omega^2H/2$ and $W_{\rm eq}=2\alpha H P$ with constant $\alpha$. Denote the gas, radiation and magnetic fractions by $g,\ 1-g-m,\ m$. At fixed radius use $P_{\rm gas}\propto\Sigma T/H$, $P_{\rm rad}\propto T^4$, and local response $P_B\propto\Sigma^\mu H^{-n}$. Differentiating the sum gives
$$
h_T=\frac{4(1-g-m)+g}{1+g+nm},\qquad
h_\Sigma=\frac{g+\mu m-1}{1+g+nm},\qquad
a=2h_T,\quad b=1+2h_\Sigma.
$$
The denominators are taken positive. For diffusion with local opacity derivatives $u=\partial_{\ln\rho}\ln\kappa$, $v=\partial_{\ln T}\ln\kappa$ and $\rho\propto\Sigma/H$,
$$ c=4-v+u h_T,\qquad d=-1-u(1-h_\Sigma). $$
Vertical variation or convective transport can instead be included using measured slopes of the *effective* depth $\bar\tau\equiv{\rm const}\,T^4/Q^-$. With radiation as the only escaping energy, $c=4(1+s)$ and $d=-\ell$ in the notation above. Use separate partial derivatives at fixed column and fixed temperature. A slope measured *along equilibria* cannot supply both.

1. **Magnetic mechanism.** At $g=0$ with electron scattering one obtains
$$
A=\frac{4[(n+2)m-1]}{1+nm},\qquad
B=\frac{4+(4n+8\mu-8)m}{1+nm}.
$$
The thermal threshold $m>1/2$ for fixed magnetic pressure ($n=0$) agrees with the fixed-field calculation of Sądowski. Holding it fixed also as mass changes ($\mu=0$) then yields $B<0$ and a growing ring. Indeed the equilibrium stress slope is exactly $-1$. A magnetic field that stays proportional to total pressure at all times with a constant fraction merely rescales the thickness and retains the original radiation instability.

   For predominantly toroidal field with $B_\phi H$ fixed during vertical changes, $n=2$. Holding flux per radial length fixed gives $\mu=0$, while compression conserving flux per unit mass gives $\mu=2$. Both give $B>0$ and thermal damping for $m>1/4$. With a gas contribution the electron-scattering thermal boundary becomes $5g+2(n+2)m=2$. A collapsing column with retained toroidal flux raises its magnetic share and can stop on the supported branch. Flux loss can prevent this. The quoted thresholds refer to specified responses and dissipation laws. Fast cooling relative to inflow favors the opportunity to compress into magnetic support, consistent with the global simulations of Jiang and collaborators. A magnetic fraction measured in a single snapshot does not establish how flux responds to a mass perturbation.

2. **Opacity mechanism.** At $g=m=0$ the preceding equations give $A=4(s-1)$ and $B=8\ell-4(1+s)$, proving the opening criterion. In the local diffusion prescription this is
$$
 -4-12u < v < -4+4u.
$$
In particular, temperature-only opacity with $u=0$ cannot strictly damp both long-wave modes, however steep the negative slope. For $u=1,v=-7/2$ both decay. This is a derivative example, not an assertion that Kramers opacity dominates luminous nuclei. For the iron bump the relevant thickness and buoyancy changes must also enter $c,d$.

   In OPALR20, Jiang, Davis and Stone report depth slopes against midplane pressure of $-0.89$ for the total depth and $-2.90$ for the flux-weighted depth (Section 5.1, following equation 16). Their latter quantity includes the effect of vertical advective escape. To translate these numbers, take $P\simeq P_{\rm rad}$ and **test** their use as fixed-column response slopes. Total depth alone would give $c=7.56$ and $A=-0.44$. The weighted slope gives $c=15.6$, $A=7.6$. In the latter case the required column response is $\ell>1.95$. For example $\bar\tau\propto P_{\rm rad}^{-2.90}\Sigma^\ell$ with $\ell=1$ or $2$ gives identical fixed-column temperature response and opposite signs $B=-7.6$ or $+0.4$. The normalizations can match at the observed state. The published fluctuations cover a limited pressure interval, are correlated with heating, and do not constitute controlled partial derivatives. The calculation identifies the specific missing test even if the pressure slope is accepted. A quiet thermal track alone cannot settle the inflow question.

3. **Combined effects.** With $n=2,\ g=0$ and measured $(c,-\ell)$ the full long-wave test is
$$
c(1+2m)>8(1-m),\qquad
[(2+2\mu)m-1]c+8(1-m)\ell>0.
$$
At $c=15.6,\ell=1$, for example, the second inequality requires $m>19/58$ for $\mu=0$ and $m>19/214$ for $\mu=2$. This holds *if* the depth slopes persist as the field changes. It illustrates how the same thermal evidence can place very different requirements on magnetic support. A controlled test would perturb $T$ and $\Sigma$ separately, specify flux transport for each, and measure stress and surface losses before slow radial evolution. Frequency dependence or phase lag would require response functions instead of static logarithmic derivatives.

## When growth stops

**Thermal excursions.** On the fast time scale at fixed $\Sigma$ with instantaneous stress, put $\mathcal R(T)=Q^-/Q^+$. The sign of $\dot T$ is the sign of $1-\mathcal R$. The first accessible sign-changing crossing with $\mathcal R$ increasing attracts the trajectory. If there is no intervening zero and the loss ratio stays below one up to the edge of the model, continued heating leaves its range of validity. A sign reversal of the derivative alone does not guarantee a reachable equilibrium. Cooling can end on gas or magnetic support. Heating can end where opacity-mediated escape strengthens enough or advection carries away an increasing heat fraction. For a delayed stress the fast subsystem must also pass the dynamic stability test.

A finite-amplitude illustration follows from the same magnetic closure. Take $n=2,\mu=0,g=0$ with electron scattering. Add the usual local scaling for advected heat $Q_{\rm adv}/Q^+=f=C(H/R)^2$ with a fixed entropy-gradient factor $C>0$. This scaling results from comparing transport of specific energy of order $\Omega^2H^2$ to release of orbital energy of order $\Omega^2R^2$ per unit mass. Using it off equilibrium assumes a local inflow proportional to stress and a prescribed entropy gradient. A genuinely nonlocal advective flux must be evolved explicitly. At fixed $\Sigma$, let $H_0$ be the magnetic-only height and $z=H/H_0>1$. Then $m=z^{-3}$ and $T^4\propto H(1-m)$ is strictly increasing. Since $Q^+\propto\Sigma H^2$ and $Q_{\rm rad}\propto T^4/\Sigma$,
$$
\mathcal R(z)=U(z^{-1}-z^{-4})+V z^2,\quad U,V>0.
$$
Its extrema satisfy $2V(z^3)^2-U z^3+4U=0$. When $0<V<1$, two extrema above one with maximum above and minimum below unity give two attracting branches separated by a repeller. For $U=5/2,V=1/100$ exact polynomial root counting gives just three crossings, at $z\simeq1.255,2.494,8.379$. Starting just below or above the middle one approaches the low or high crossing, respectively. For coupled stability, at balance differentiate the sum of the two losses, with $f=Vz^2$ at this particular column and $f=C(H/R)^2$ as the column changes. This gives
$$
A=(1-f)(4-a)+af,\qquad B=(1-f)(4b+a)+af.
$$
Both outer equilibria have $A,B>0$. In the nonmagnetic limit the same prescription gives $A=-4+12 f,\ B=4+4 f$ so $f>1/3$ suffices. The high-$f$ branch is an illustration of saturation under this loss law. For order-unity $C$ the flow can already be too thick there for quantitative thin-disk predictions. Without that loss ($V=0$) the hot runaway above the larger crossing has no upper saturation in this model.

**Mass segregation.** On attracting thermal branches set $W_*(\Sigma)=W(T_*(\Sigma),\Sigma)$. For a periodic local strip or zero-flux ends, $\partial_{t_{\rm phys}}\Sigma=K\,\partial_R^2 W_*$ with $K=2/\Omega>0$. Multiplication by $\Sigma-\langle\Sigma\rangle$ and integration shows that the half squared column contrast changes at rate
$$-K\int W_*'(\Sigma)|\partial_R\Sigma|^2\,dR.$$
A uniformly positive slope throughout the attained interval restores uniformity. A negative slope amplifies contrast. A negative-diffusion equation cannot be extrapolated to arbitrarily fine rings. Saturation requires either exit from the negative-slope range, additional spatial transport, or changes of the closure.

One can make the finite-amplitude endpoint condition exact at any specified finite radial resolution. For equal-area neighbouring zones with conservative flux proportional to the difference in $W_*$, a closed connected array is stationary exactly when all $W_*$ values agree. Each mass-conserving state of that kind with every occupied slope positive is locally attracting. Indeed the sum over zones of $\int_{\Sigma_i^*}^{\Sigma_i} (W_*(v)-W_{\rm common})\,dv$ is locally positive definite and its time derivative is minus a positive weighted sum of squared stress differences. Locally the masses at equal stress are increasing functions of that stress, so fixing total mass isolates the stationary state. In two equal zones with mean column $\Sigma_0$ and contrast $\pm u$, $\dot u$ is proportional to $W_*(\Sigma_0-u)-W_*(\Sigma_0+u)$. For $W_*'(\Sigma_0)<0$ it grows until the first attracting equal-stress pair, if reached before a fold or boundary. This is a criterion for ring saturation, not a selection of ring spacing. A unique nonlinear ring profile cannot be inferred without the spatial transport law. With external feeding, repeated cycles are possible if the cool branch accumulates mass all the way to a fold and the hot branch drains it back to the other fold, with jumps into their respective basins. A stable feed-through point can stop this process. The local instability alone does not require a cycle.

## Observable variability

In a radiatively cooled annulus the small fractional surface-flux signal is $L=cx+dy$. Elimination in the driven equations gives the transfer function
$$
\frac{L(p)}{\zeta(p)}=
\frac{[c-q(\chi c+d)]p}{D(p)}.
$$
For $r=0$ and strictly damped modes, a nonzero numerator gives a spectral power gain proportional to
$$
\frac{(\omega t)^2}{[qB-(\omega t)^2]^2+F^2(\omega t)^2}.
$$
A stationary turbulent input is filtered by this gain. Its maximum is at $\omega t=\sqrt{qB}$, a broad band for strong damping. Slow spatially varying stress offsets are compensated by mass redistribution. Fast ones are thermally filtered. The uniform $q=0$ case has no such low-frequency cancellation. In the presence of advective losses one must use just the surface-radiation derivatives in the output row, retaining total losses in the dynamics. A fluctuating external supply, direct coronal emission and reprocessing have different transfer functions.

Thus stability allows substantial stochastic variability, enhanced response near weak damping and separate opacity-driven convection cycles. Jiang and Blaes found luminosity variations by factors of roughly 3–6 on year scales in one global iron-bump calculation. This is an example, not a general amplitude prediction. For $10^8 M_\odot$ at $20GM/c_{\rm light}^2$ with $\alpha=0.03$, $(\alpha\Omega)^{-1}\approx17$ days. The radial time estimate $(R/H)^2/(\alpha\Omega)$ at $H/R=0.005$ is about $1,860$ years. These are scale estimates, distinct from the exact derivative-dependent pole times. Absence of observed cycles over decades is weak evidence. A unique amplitude, long-term occupation fraction or limit period would require the input fluctuation spectrum, boundary feeding, radial coupling, flux evolution and the loss function away from the observed state. The opposite-sign constructions above demonstrate the ambiguity already at linear order.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007078/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14091#issuecomment-8209449161) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/04f1071c5554de5be8b45139d133a4cf0f832eeb/problems/astrophysics/PC-007078-coupled-disk-stability) · [Sources and checks](README.md)
