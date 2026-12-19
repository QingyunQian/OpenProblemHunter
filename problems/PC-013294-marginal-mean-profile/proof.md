# From marginal turbulent transport to a quantitative mean-profile test

I use a local effective-viscosity closure in the spirit of [the marginal-state theory](https://arxiv.org/abs/nlin/0505010) and derive a finite-residual test and a fixed-bulk-Reynolds-number comparison. These distinguish the proposed mechanism from what can be established by momentum balance alone.

Use matched viscosity wall units in a channel of half-height $h$ or pipe of radius $h$. Write $R=hu_\tau/\nu$, $y$ for inward wall distance in wall units, $S=dU^+/dy$, $t=1-y/R$. Exact stationary fully developed momentum balance is
$$t=S+P+W,\qquad W=-\langle u'v'\rangle^+.$$
Here $P$ is polymer stress in excess of the viscosity included in $S$. Thus two very different fluctuating states can have the same profile if the *sum* of the two extra stresses matches. In an overlap interval take $S>0$, $m=(S+P)/S>0$.

## Selection mechanism

Suppose turbulent momentum transport is positive but small near a threshold of sustainability. Use $K$ for turbulent kinetic energy in wall units. A minimal local kinetic-energy budget, with explicit residual $E$, is
$$SW={a^2mK\over y^2}+{b K^{3/2}\over y}+E,\qquad W=c^2K.$$
The first loss is the action of effective viscosity at gradient scale $y/a$, the second a turnover loss. $E$ includes transport, polymer work not represented by that viscosity and nonlocal effects. Treat these as a hypothesis to test, particularly when elastic stresses drive fluctuations. The parameters $a,c$ must characterize the limiting near-wall dynamics, not be freely refitted for each polymer.

The feedback is explicit. At small $W$ and fixed $y$, production per energy is approximately $c^2t/m$ while viscous loss per energy is $a^2m/y^2$. Increasing $m$ drives their difference strictly down. With small residual and no alternative source of turbulence, sustained polymer stretching by that turbulence cannot persist beyond their crossing. If loss of stretching relaxes polymer stress while a surplus of production stretches chains further, the branch approaches $m_*=cy\sqrt t/a$. For example the reduced adaptation equation $d\log m/ds=\chi(c^2t/m-a^2m/y^2)$ with any $\chi>0$ has that globally attracting fixed point on positive $m$, by the sign on its two sides. The relaxation speed can change with species while the selected value does not. The mechanism requires enough available polymer stress to reach the crossing and no strong independent elastic energy source. It is conditional, not a theorem that all viscoelastic turbulence selects this branch.

For $W>0$ define
$$e={b y\sqrt K\over a^2m}+{y^2 E\over a^2mK}.$$
Eliminating $m$ gives the directly checkable formula
$$S={a\over c y}\sqrt{(t-W)(1+e)}.$$
If $0\le W/t\le\delta$, $|e|\le\delta<1$ and $a/c$ lies within relative $\delta$ of a common $A$, then
$$(1-\delta)^2\le {yS\over A\sqrt t}\le(1+\delta)^{3/2}.$$
This predicts a shared logarithmic slope for $1\ll y\ll R$ with a finite outer correction. The intercept needs matching too. For instance matching $S=1$ to $S=A/y$ at $y=A$ for large $R$ gives $U^+=A+A\log(y/A)$ outside. Distinct buffer layers can violate intercept universality even at equal slope. Near-wall viscosity matching is essential.

## Does it imply common drag?

At fixed $R$, for profiles starting at zero, the velocity difference is bounded by the integral of the absolute shear difference. The bulk speed is exactly
$$U_b^+(R)=\int_0^R S(y)(1-y/R)^jdy,\qquad j=1\ {\rm channel},\quad j=2\ {\rm pipe},$$
by exchanging the area and shear integrals. Thus an overlap error bound is obtained by integrating the shear envelope with this weight and adding measured inner and outer errors. For example the common-reference relative shear error in the overlap is at most $\max(2\delta-\delta^2,(1+\delta)^{3/2}-1)$. Wall-integrated error controls the whole profile; weighted error controls bulk friction.

Let $F(R)>0$ be the reference bulk curve, and assume each actual curve is within $|\log(U_b^+/F)|\le\epsilon$ over the compared range. At matched $Re_b=R U_b^+$, if $d\log(RF)/d\log R\ge\mu>0$, each $|\log(R/R_{\rm ref})|\le\epsilon/\mu$ by the mean-value theorem. For $C_f=2(R/Re_b)^2$, two such solutions differ in log friction by at most $4\epsilon/\mu$. This conversion avoids silently matching friction Reynolds numbers instead of bulk Reynolds numbers.

The predicted agreement fails when extension or concentration caps $m$ too early, degradation or shear thinning changes inner matching, Reynolds number leaves no shared overlap, or $E/K$ stays large in a different elastic regime. Equal means alone cannot identify the dynamics. The script checks both area weights using an explicit matched profile and verifies the friction comparison.

## A sharp common-slope falsification test

The common value of $a/c$ within the chosen tolerance is an **unproven input** across polymer species, concentrations and sizes. The effective viscosity momentum and energy balances including the two dissipative terms and $W=c^2 K$ are adapted from [Benzi et al. (2005), Eqs. (7), (8), (10)](https://arxiv.org/abs/nlin/0505010), as is the marginal-state selection mechanism. The finite-residual envelope, the two bulk averaging weights and the matched bulk Reynolds number comparison are the extensions here.

For a collection of overlap measurements let $q_i=y_i S_i/\sqrt{t_i}>0$. Write $l=(1-\delta)^2$, $u=(1+\delta)^{3/2}$. The envelope implies the necessary interval
$$
 \max_i q_i/u\le A\le \min_i q_i/l.
$$
Thus $q_{\max}/q_{\min}>u/l$ rejects the postulated tolerance regardless of a fitted common slope. The smallest tolerance allowed by these inequalities alone is the unique root in $[0,1)$ of $(1+\delta)^{3/2}/(1-\delta)^2=q_{\max}/q_{\min}$ by strict monotonicity. Passing this necessary test does not establish the microscopic closure. If independent residual measurements give $e_i$ and $W_i/t_i$, correct $q_i$ by dividing by $\sqrt{(1-W_i/t_i)(1+e_i)}$. For these corrected positive ratios $r_i$ the exact minimal relative tolerance on a common $A$ is $(r_{\max}-r_{\min})/(r_{\max}+r_{\min})$, attained at the arithmetic midpoint of the two extremes. Hence measured residuals can separate a failure of the slope assumption from a failure of small residuals.
