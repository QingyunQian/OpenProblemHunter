# A clock obstruction with turning fields and finite negative work

I use the obstruction alternative and the percent-scale alpha benchmark of [Vacher and Schöneberg, Eqs. (6)–(7) and surrounding discussion](https://arxiv.org/pdf/2403.02256). Their drift argument is the starting point. I derive a work budget for an arbitrary number of fields which permits reversals of the drift and episodes of braking.

Use Einstein gravity with positive-definite sigma-model metric $G$, kinetic term $-G_{ij}\partial\phi^i\partial\phi^j/2$, potential $V$, Maxwell term $-e^{-A(\phi)}F^2/4$, fixed bare charges and matter sector, with $\ln\alpha=\mathrm{const}+A$. Work with renormalized low-frequency couplings. Assume an unscreened homogeneous clock signal, other clock parameters fixed or independently disentangled, and the bound $|\dot A_0|\le10^{-18}$/yr. This conservative envelope contains the central value plus three quoted errors of Eq. (6). It is a stated cut, not a new likelihood. The target is $|A_*-A_0|\ge0.01$. A version for any target follows below.

Set $a_0=1$, $1/a_*\le1201$, $H\ge H_0\sqrt{\Omega_m}a^{-3/2}$, $H_0\ge 6\times10^{-11}$/yr and $\Omega_m\ge1/4$. For example a conserved dust component and nonnegative other energy densities suffice for the expansion bound. Let $v=\dot\phi$, $P=a^3v$ and $D_tv+3Hv=F_{\rm tot}$ include every matter source as well as $-\nabla V$. Impose the following class restrictions on the interval.

* $g_0=\|\nabla A_0\|>0$, $\sup\|\nabla A\|\le L g_0$, and $|\dot A_0|\ge c g_0\|v_0\|$. The last condition excludes an arbitrarily fine present alignment perpendicular to the clock gradient.
* The integrated fractional negative work is bounded by $B$, with
$$\int_*^0 \max(0,-\langle v,F_{\rm tot}\rangle/\|v\|^2)\,dt\le B.$$
Use nonvanishing speed, or the equivalent inequality on nonzero-speed intervals with a common integrable majorant. A pointwise sufficient condition is $\langle v,F_{\rm tot}\rangle\ge-\eta H\|v\|^2$, giving $B\le\eta\log1201$.

These are restrictions on couplings, angles and forces, without prescribing the alpha history. For example for a flat target space, linear $A$, and a constant downhill force along its gradient (linear potential on the traversed patch, negligible averaged electromagnetic source), any initial momentum within a forward cone of cosine $c$ stays in that cone, $L=1,B=0$. A nonzero total source is also allowed by the work and angle inequalities. Transverse forces may bend the trajectory without a work cost. The restrictions apply to the full effective action, so a proposed stabilizer or radiative correction which changes them moves the model out of this class.

Metric compatibility gives $d\log\|P\|/dt=\langle v,F_{\rm tot}\rangle/\|v\|^2$. Integrating **backwards**, $\|v(t)\|\le e^B a^{-3}\|v_0\|$. By continuity this also prevents a moving trajectory from stopping at finite time under the integrable-majorant condition. Consequently the entire total variation satisfies
$$\int_*^0|\dot A|dt\le {L e^B\over c}\,{|\dot A_0|\over H_0}\,{2(a_*^{-3/2}-1)\over3\sqrt{\Omega_m}}.$$
This makes no monotonicity assumption on $A$ or its projected force. Even $L=1.5,c=0.5,B=1$ gives less than $0.0076$, excluding the target throughout that box (smaller $L,B$ and larger $c$). Equivalently a candidate must pay a minimum $Le^B/c$ equal to the desired shift divided by the drift and expansion factor. It bounds intermediate excursions too.

This excludes the specified mechanism on a necessary background and local test. A joint fit including linear perturbations, BAO, supernovae, primordial abundances and force tests cannot restore a model already failing that test. It says nothing against a different fit requiring a smaller shift, a change of electron mass, screening, efficient settling, or a near-zero present projection. No universal inference about Hubble tension is intended. The check evaluates the envelope and an independent quadrature of the expansion factor.

## A nonlinear action class with a forward invariant cone

The general bounds on braking and projection above constrain trajectories. The following more restricted hypotheses are specified on the Lagrangian, sources and initial data. They imply both inequalities without fitting a trajectory.

Use a Riemannian product $G=dx^2+g_Y$, with $Y$ possibly curved, and smooth scalars $h,f$ on $Y$ having gradients of norm at most one. For example use the unit sphere and coordinate heights. In consistent field units take
$$
 V=V_0 e^{-\kappa x+b h(y)},\qquad
 A=\lambda(x+\epsilon f(y)),\quad V_0,\kappa>0,\quad\lambda\ne0.
$$
Allow the sum $S$ of nonpotential sources to obey $\|S\|\le s\kappa V$ uniformly on the allowed matter states, $0\le s<1$. This is a source restriction, including the electromagnetic contribution, not an assertion that all realistic plasmas satisfy it. If $|b|/\kappa+s\le r(1-s)$ for $0<r\le1$, then $F_x\ge(1-s)\kappa V$ and $\|F_Y\|\le r F_x$. Require the initial velocity to have positive $x$ component and $\|v_Y\|\le r v_x$.

Parallel transport in this product preserves the axis and the transverse norm. Transport the integral equation for $a^3 v$ to its final tangent space. It is the sum of a vector in the stated cone and an integral of cone vectors with positive weights, hence stays in the cone at all times. Thus $\langle v,F\rangle\ge(1-r^2)v_x F_x\ge0$ and $B=0$. With $r|\epsilon|<1$ the projection and norm constants can be taken as
$$
 c=\frac{1-r|\epsilon|}{\sqrt{1+r^2}\sqrt{1+\epsilon^2}},\qquad
 L=\sqrt{1+\epsilon^2}.
$$
Indeed the transverse part can subtract at most $|\lambda\epsilon|r v_x$ from the magnitude of the axial clock derivative, and $\|\nabla A\|\ge|\lambda|$. The choices $r=1/2$, $s=1/10$, $|b|/\kappa=1/4$, $|\epsilon|=1/4$ obey these requirements and lie inside the excluded numerical box. The cone allows transverse turning and nonzero bounded matter sources.

[Vacher and Schöneberg, Eq. (13)](https://arxiv.org/pdf/2403.02256) give the single-field momentum argument. Strong late deceleration and a vanishing present speed, discussed in their Sec. II.3, are precisely escapes restricted by the trajectory assumptions above. In the product example the sign of the axial force and initial velocity rules them out dynamically. This conditional obstruction is not a general no-go statement for scalar actions.
