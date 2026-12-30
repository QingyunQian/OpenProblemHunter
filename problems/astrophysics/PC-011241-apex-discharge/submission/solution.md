# PC-11241 · Path-dependent multiplication thresholds in a one-zone magnetar cascade

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can magnetic pair supply limit a quasi-steady magnetar twist?](https://openrsi.foundation/openrsi-physics/commons/p/PC-011241/)

**Partial result**

For 50% recycling and a 5×10¹⁴ G polar field the effective condition is ηNY ≈ 1. Extending the conversion path from 0.15 to 2 stellar radii at resonant length 0.03 R moves the numerical root from 0.561 to 1.196 rad. Changing the resonant length from 0.01 to 0.30 R at conversion length 0.25 R moves it from 0.562 to 1.021 rad.

This is a parametric multiplication test on one self-similar flux tube. Neither length is predicted. There is no appreciable feedback of the demanded current on the supply in this closure. A physical twist limit remains open.

## Magnetic sequence

Use flat spacetime, radius $R=10^6$ cm and the self-similar sequence of the cited opacity study. Fix the north footpoint $\sin^2\theta_f=.2$ and polar normalization $B_p=5\,10^{14}$ G. The surface profile elsewhere changes with the sequence. Write $\mu=\cos\theta$, use radii in $R$ and solve
$$
 (1-\mu^2)F''+p(p+1)F+C F^{1+2/p}=0,\quad
 F'(0)=0,\quad F(1)=0,\quad F'(1)=-2 .
$$
$C$ is determined by this boundary problem. In units $B_p/(2r^{p+2})$ the components are
$(-F',pF/\sin\theta,\sqrt{Cp/(p+1)} F^{1+1/p}/\sin\theta)$.
Thus the apex radius and footpoint displacement are
$$
 r=(F(0)/F(\mu_f))^{1/p},\quad
 \psi=2\sqrt{C/[p(p+1)]}\int_0^{\mu_f}\frac{F^{1/p}}{1-\mu^2}\,d\mu.
$$
Let $F_0=F(0)$ and $b_2$ be the sum of the two squared transverse components in these units at the apex. Let $B=B_p\sqrt{b_2}/(2r^{p+2}B_Q)$ where $B_Q=4.414\,10^{13}$ G. From the radial component of the field-line acceleration, the curvature radius is $\rho=r/[1-p F_0 F''(0)/b_2]$. Taking the curl gives the current requirement in equivalent density units
$$
 n_d=|j|/(ec)=\sqrt{C(p+1)/p}\,F_0^{1/p}\, B B_Q/(4\pi e R r).
$$

## Closing the discharge

Specify a hot surface $T=.5$ keV. Approximate the incoming soft photons by a radial beam perpendicular to the charge at the apex with blackbody dilution $W=(1-\sqrt{1-r^{-2}})/2$. Use electron rest energy units, fine structure constant $\alpha$ and reduced Compton length $\lambda$. For a charge maintained at $\gamma$ through $.03 R$, use a delta resonance of area $2\pi^2\alpha\lambda^2$ in rest-frame dimensionless energy. Its expected hard photon count is
$$
 N=.03R\frac{2\pi^2\alpha\lambda^2}{\gamma}
 \frac{W(B/\gamma)^2}{\pi^2\lambda^3[\exp(511 B/(\gamma T))-1]} .
$$
Launch tangent photons of energy $E=\gamma B/(1+2B)$ in a representative recoil approximation. For a path $\ell R$ freeze the apex field strength and use $v=B\sin(s/\rho)$ at distance $sR$. Adopt weak-field asymptotic rates per cm as a model
$$
 u=.23(\alpha/\lambda)v e^{-8/(3Ev)}1_{Ev\ge 2B},\qquad
 d=\frac{\alpha^3(26/315)^2}{60\pi^2\lambda} v^6 E^5 .
$$
Half the photons only convert. The rest have competing hazards $u,d$. A split produces two nonsplitting daughters at $E/2$ traveling along the original ray. The program integrates survival times the first-event densities with midpoint cells, multiplying the split contribution by twice the daughter conversion probability over the remaining path. Denote expected pairs per photon by $Y$. At the reference multiplication threshold $B=.03235$ and the apex estimate $\ell/\rho=.123$ is small. These are simplified rates and polarizations, not exact threshold QED.

Use a five-second seed flux expressed as $n_s=B B_Q/(5 e c)$ in Gaussian units. This is a prescribed injection scale. If each pair returns on average $\eta$ useful charges, each traversal regenerates $\eta NY$ traversals, so the subcritical available density is $n_s/(1-\eta NY)$; in the supercritical case assume screening at demand. The criterion is $\eta NY+n_s/n_d\ge1$. Select the most productive voltage over $100\le\gamma\le5000$ by log scan and scalar refinement. A finite test of a steady capacity is intended, without time-resolved gap electrodynamics.

## Check

For $h=.03$ and $\ell=.25$, optimized $NY$ falls from 5.01 at $p=.95$ to .926 at .90 and .136 at .85. In those same cases $n_d/10^{13}$ is 3.24, 3.25 and 2.71 cm$^{-3}$. For $\eta=.5$ the crossing is at $p=.921995$, $r=5.957$, $\gamma=1106$, $N=2.051$, $Y=.9747$ and $n_d=3.36\,10^{13}$ cm$^{-3}$. Doubling path cells from 2048 to 4096 shifts the angle by less than $10^{-6}$ rad. The unsplit angle is .751345. Changing $\eta$ to .25 or 1 gives .640 or .845, respectively. The decline is mainly the cost of raising the resonant charge energy to keep pair conversion effective as the apex moves out. Other pair sources, larger angles along real rays, nonlocal seed feedback or a fixed surface flux distribution could change the conclusion.

## Additional checks and scope

The two length scales are free inputs. Write $hR$ for the resonant length, replacing .03 by $h$ in $N$, and $\ell R$ for the ray horizon. The computed root solves $\eta\max_\gamma[N(h)Y(\ell)]+n_s/n_d=1$. At fixed geometry the optimum product scales linearly with $h$. Thus, wherever the maximum is positive, the critical $h$ is $.03(1-n_s/n_d)/[\eta\max N(.03)Y(\ell)]$ for $n_s<n_d$.

|fixed input|varied values in R|root angles (rad)|
|---|---|---|
|h = 0.03|ℓ = .15, .25, .35, 1, 2|.561, .751, .849, 1.083, 1.196|
|ℓ = 0.25|h = .01, .015, .03, .10, .30|.562, .640, .751, .906, 1.021|

The columns in control.txt are ℓ, h, p, angle, angle omitting the seed term, and seed ratio at the root. At (.25,.03), $n_s/n_d=0.0005911$ and removing it changes 0.751315 to 0.751228 rad. Omitting the ratio tests unit gain, without asserting spontaneous ignition with no seeds. Long rays test extrapolation of this closure. A physical ray escape criterion, voltage feedback and transport between flux surfaces would be needed to select the lengths.



## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011241/)

[Twisted magnetosphere geometry and opacity background](https://arxiv.org/pdf/2210.00104).


For the extra tests run python3 control.py at the root of this problem directory. Compare control.txt. Parameters and column order are explicit in the script.
