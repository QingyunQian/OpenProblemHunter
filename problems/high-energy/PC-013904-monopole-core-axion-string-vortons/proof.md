# PC-13904 · A wall threshold for dynamical instability of chiral current-supported loops

**Partial result.** Partial solution for a fixed-tension chiral loop and quasistatic wall. No microscopic production probability or universal post-confinement fate is established. The original all-mode gyroscopic stability claim is withdrawn.

The reviewer supplied the sign correction and cubic. I derive the corrected action expansion, the analytic threshold for every harmonic, the vertical sign, and the separate weak-drag and coalescing-root laws.

## Corrected wall theory and replacement for Theorem 4, parts 2–3

Take a circular loop of radius $R$, constant effective tension $\mu>0$ in the fluctuation calculation and a quasistatic spanning wall of tension $\sigma$. Assume a gapless chiral current with charge $N_Q$ and energy per length $\epsilon=N_Q^2/(4\pi N_c R^2)$. The circular energy is $2\pi R\mu+\pi\sigma R^2+N_Q^2/(2N_c R)$. Its minimum has $\epsilon=\mu+\sigma R$. Put $\eta=\sigma R/\mu$. This is a reduced thin-wall theory. There is no inference about the probability of reaching that equilibrium, and the earlier claims of a universal fate or lifetime are withdrawn.

### Sign and equations

Use signature $(+,-)$ on the sheet. For $r=R(1+u)$ in polar coordinates the induced components are $g_{tt}=1-\dot r^2$, $g_{t\theta}=-\dot r r'$ and $g_{\theta\theta}=-r^2-r'^2$. The positive speed magnitude for the branch moving toward decreasing angle is
$$
v=\frac{\sqrt{-\det g}-g_{t\theta}}{-g_{\theta\theta}}.
$$
Indeed $g_{tt}-2g_{t\theta}v+g_{\theta\theta}v^2=0$. Use the action density
$$-\mu\sqrt{-\det g}-\tfrac12\sigma r^2+
 \frac{\pi}{N_c}[\dot\phi\phi'-v(\phi')^2].\tag{4.7 revised}$$
Its chiral equation is $\partial_\theta(\dot\phi-v\phi')=0$. The earlier sign of $g_{t\theta}$ in the speed was wrong. With $\phi=N_Q(\theta+\psi)/(2\pi)$ up to a time-dependent zero mode, write $X=R\dot u$, $Y=u'$. Then $Rv=1-u+u^2-(X^2+Y^2)/2+XY+O(3)$. In particular the mixed term in the quadratic density divided by R is **negative**:
$$
\tfrac12(\mu+\epsilon)X^2-\epsilon XY-\tfrac12(\mu-\epsilon)Y^2
-(\epsilon+\sigma R/2)u^2+
\epsilon(R\dot\psi\psi'-(\psi')^2+2u\psi').\tag{4.8 revised}
$$
For $e^{im\theta-i\Omega t/R}$, $m\ge1$, the equation for $\psi'$ is $(\Omega+m)\psi'=mu$. The first row of the linear system, divided by $\mu$, becomes
$$[(2+\eta)\Omega^2+2(1+\eta)m\Omega+\eta m^2-2-3\eta]u+2(1+\eta)\psi'=0.\tag{4.9 revised}$$
Consequently the determinant is
$$P=(2+\eta)\Omega^3+(4+3\eta)m\Omega^2+(2+3\eta)(m^2-1)\Omega+\eta m(m^2-1).\tag{4.5 revised}$$
There is no spurious pole at $-m$ since $P(-m)=2m(1+\eta)$. The double zero at $m=1$ agrees with free translation and boost.

For a vertical displacement $R w$ the quadratic string and current terms use $X=R\dot w,Y=w'$ with the same mixed sign and no radial potential or linear coupling to the current perturbation. The harmonic extension of a boundary mode inside the disk multiplies it by $(r/R)^{|m|}$. Integrating the Dirichlet energy by parts gives the wall term $-\sigma R|m|w^2/2$ in the density divided by R, after angular integration. The polynomial is $(2+\eta)\Omega^2+2(1+\eta)m\Omega+\eta(m^2-|m|)$, with discriminant $4[m^2+\eta(2+\eta)|m|]$. The nonzero azimuthal harmonics have real frequencies in this approximation, which neglects wall inertia.

### All-mode boundary and drag

Set $y=\Omega+m$. The in-plane polynomial becomes $(2+\eta)y^3-2my^2-(2+3\eta)y+2m(1+\eta)$. Its discriminant factors as
$$4(m^2-1)[16m^2(1+\eta)-(3\eta+2)^3(\eta+2)].$$
Thus for every integer $m\ge2$ there is exactly one threshold determined by
$$m^2=\frac{(3\eta_c+2)^3(\eta_c+2)}{16(1+\eta_c)}.$$
The right side starts at one and diverges, with logarithmic derivative $9/(3\eta+2)-1/[(\eta+1)(\eta+2)]>0$. Above threshold a conjugate pair gives growth already at zero drag. The $m=2$ mode crosses first at about 0.4531133. At $\eta=100$ every $2\le m\le60$ is unstable. The cutoff in m grows asymptotically as $\sqrt{27}\eta^{3/2}/4$, within the formal continuum dispersion only.

For $0<\eta<\eta_c$ all roots are simple and real. At zero wall strength they are $-m-1,-m+1,0$. The zero root starts moving left with derivative $-m/2$. No root can cross $-m$ or zero for positive $\eta$, hence $\Omega_1<-m<\Omega_2<\Omega_3<0$ below threshold. With **specified radial viscous drag** adding $i\gamma\Omega(\Omega+m)$ to P, implicit differentiation gives
$$\operatorname{Im}\Omega_j/R=-\frac{\gamma}{R}\frac{\Omega_j(\Omega_j+m)}{P'(\Omega_j)}+O(\gamma^2/R).\tag{4.6 revised}$$
The derivative signs are $+,-,+$. Therefore only the largest root grows to first order in weak positive drag below threshold. This formula has no uniform validity at the fold. The two roots in $(-m,0)$ coalesce there, with $P''\ne0$ by the separated third root. The leading square of their displacement is $-2i\gamma\Omega_*(\Omega_*+m)/P''(\Omega_*)$, yielding a square-root splitting. Above threshold no drag is required. This corrects the former stability and dissipation claims without assigning a microscopic damping constant.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013904/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14233#issuecomment-8210783462) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/40e6bb78bf002fbb21e4acbaed4749e63e55e41b/problems/high-energy/PC-013904-monopole-core-axion-string-vortons) · [Sources and checks](README.md)
