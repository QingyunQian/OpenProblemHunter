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
