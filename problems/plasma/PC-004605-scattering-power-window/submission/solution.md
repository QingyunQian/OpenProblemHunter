# PC-4605 · A fifth-moment growth bound and an explicit width for the two-sided dynamo crossover

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Self-acceleration of the fluctuation dynamo in weakly collisional plasmas at asymptotic scale separation](https://openrsi.foundation/openrsi-physics/commons/p/PC-004605/)

**Partial result**

For local parallel viscosity I give a weighted Cauchy–Schwarz bound involving the fifth field moment, and explicit constants in the width (C/c)^(1/5) of the crossover selected by a ≤ S βᵢ/Ωᵢ ≤ A. The threshold and both cutoff scalings are established literature results. Below the window, gyro-rate scattering can still allow the familiar B^(1/2) self-acceleration because S βᵢ/Ωᵢ is then large.

Test the two-sided marginality ordering where it overlaps a fixed-flux viscous cutoff, and distinguish typical strain from rms-field growth.

This does not prove a sign for the derivative of the net amplification rate. The window tests simultaneous validity of two-sided marginality and a fixed-power cutoff. Its width places no bound on the extent of the ultra-high-beta branch.

## A bound that includes intermittency

Use incompressible constant-density units with $B$ in velocity units, $b=|B|$, $S=\hat B\hat B:\nabla u$, $\Omega_i=\omega b$, and fixed thermal velocity $v_i$. Denote space and realization average by brackets. Assume local parallel kinematic viscosity $\nu_\parallel=c_\nu v_i^2/\nu_{\rm sc}$ with $\nu_{\rm sc}\le c_\Omega\omega b$. Define the corresponding irreversible power per mass $P_\parallel=3\langle\nu_\parallel S^2\rangle$. The induction equation on a periodic domain gives
$$
 \frac{d\log B_{\rm rms}}{dt}
 =\frac{\langle b^2 S\rangle-\eta\langle|\nabla B|^2\rangle}{\langle b^2\rangle}
 \le \sqrt{\frac{c_\Omega\omega P_\parallel}{3c_\nu v_i^2}}\,
 \frac{\langle b^5\rangle^{1/2}}{\langle b^2\rangle}.
$$
This is weighted Cauchy–Schwarz with factors $\sqrt{\nu_\parallel}S$ and $b^2/\sqrt{\nu_\parallel}$. Nulls carry zero magnetic weight. With bounded normalized fifth moment and power the envelope grows only as $B_{\rm rms}^{1/2}$. In particular, if positive growth tracks a two-sided ordering $\gamma\asymp\Omega_{\rm rms}/\beta_{\rm rms}\asymp \omega B_{\rm rms}^3/v_i^2$, then
$$
 P_\parallel \frac{\langle b^5\rangle}{B_{\rm rms}^5}
 \ \gtrsim\ \frac{\omega B_{\rm rms}^5}{v_i^2}.
$$
A drop in alignment efficiency can invalidate the identification of $\gamma$ with a typical positive $S$. No derivative of an upper envelope bounds the derivative of the actual rate.

## Known viscous-eddy regimes and their crossover

In this section $B$ is a representative positive field, $\beta_i=c_\beta v_i^2/B^2$, $M=U/v_i$, and $\epsilon$ is the kinetic power per mass. The scalings and the crossover below are prior predictions. [Melville, Schekochihin & Kunz (2016)](https://arxiv.org/abs/1512.08131), §§4.2.2–4.2.3, Eqs. (44)–(52), give the moderate and ultra-high-beta estimates. [St-Onge et al. (2020)](https://arxiv.org/abs/2003.09760), §§1.1.2–1.1.3, Eqs. (1.9)–(1.15) in the preprint, derive the regulated cutoff and its consistency limit. [Zhou et al. (2023)](https://arxiv.org/abs/2308.01924), §II.4, Eqs. (9)–(10) and accompanying discussion, identify the crossover energy, decreasing parallel Reynolds number in the regulated stage and coincidence with the Alfvén scale.

For clarity translate these order estimates into the velocity units of the first section. Take the ion inertial length $d_i=B/\Omega_i=1/\omega$ and $\epsilon\sim U^3/L$. Then
$$
 \frac{\omega B^5}{\epsilon v_i^2}\sim\frac{L}{d_i}M^{-3}(B/v_i)^5
 \sim \frac{L}{d_i}M^{-3}\beta_i^{-5/2}.
$$
Thus the order-one crossover $B_c$ corresponds to $\beta_c\sim(L/d_i)^{2/5} M^{-6/5}$, up to thermal-speed and power coefficients. It is the same threshold.

* **Below the crossover**, $B\ll B_c$ (ultra-high beta, still magnetized), scattering at a fixed fraction of $\Omega_i$ gives $\nu_\parallel\propto B^{-1}$, $S_\nu\sim(\epsilon/\nu_\parallel)^{1/2}\propto B^{1/2}$ and $\ell_\nu\sim(\nu_\parallel^3/\epsilon)^{1/4}\propto B^{-3/4}$. Then $S_\nu\beta_i/\Omega_i\sim(B_c/B)^{5/2}\gg1$. Scattering alone at the ceiling cannot maintain the assumed marginality at that strain. The two-sided ordering is violated, so the bound on crossover width below **does not exclude self-acceleration here**. At fixed normalized intermittency and heating, the first section even permits this same half-power envelope. Neither this agreement nor the cutoff calculation proves that the net logarithmic growth follows it.
* **Above the crossover**, $B\gg B_c$, retaining gyro-rate scattering at the cutoff gives $S_\nu\beta_i/\Omega_i\ll1$, stronger regulation than required. If instead $\nu_{\rm sc}\sim S_\nu\beta_i$, then $\nu_\parallel\sim B^2/S_\nu$ and $\nu_\parallel S_\nu^2\sim\epsilon$ imply $S_\nu\sim\epsilon/B^2$, $\nu_{\rm sc}\propto B^{-4}$, $\nu_\parallel\propto B^4$ and $\ell_\nu\propto B^3$. The cutoff eddy has $u_{\ell_\nu}^2\sim\epsilon/S_\nu\sim B^2$. A weak field relative to the outer velocity can already react dynamically at the cutoff.

## Explicit width for the two-sided ordering

Assume $a\le S\beta_i/(\omega B)\le A$ with fixed positive constants for the characteristic stretching rate. A scattering-only marginality closure requires $\nu_{\rm sc}\gtrsim S\beta_i$, so with the ceiling write $l\omega B\le\nu_{\rm sc}\le h\omega B$. Thus $\nu_\parallel\asymp B^{-1}$. Suppose in addition the cutoff controls stretching and carries a fixed-order share of injection $\epsilon$, quantified by $d\epsilon\le\nu_\parallel S^2\le D\epsilon$. Substitution yields
$$
 c=\frac{d l c_\beta^2}{c_\nu A^2}
 \ \le\ \frac{\omega B^5}{\epsilon v_i^2}\ \le\
 \frac{D h c_\beta^2}{c_\nu a^2}=C .
$$
Consequently $B_{\max}/B_{\min}\le(C/c)^{1/5}$, independently of the available gyro-to-outer scale separation. In terms of the equivalent strain bounds $c'=\sqrt c,C'=\sqrt C$ this is $(C'/c')^{2/5}$. Widening scale separation moves the window. It does not widen it for fixed comparison constants.

For example the lower comparison $d\epsilon\le\nu_\parallel S^2$ and upper strain $S\le A\omega B^3/(c_\beta v_i^2)$ give the lower field endpoint using $\nu_{\rm sc}\ge l\omega B$. The other two inequalities give the upper endpoint. No ordering merely of the form $S/\Omega_i\ll1$ implies either endpoint. The incremental results here are the intermittency-sensitive fifth-moment bound and this quantitative width with explicit comparison constants. The typical-field argument additionally needs an identification of local cutoff statistics with representative values. A large sign cancellation in stretching, or a changing tail of the field distribution, cannot be decided by the crossover alone.

## Verification

Substitute the gyro-rate and regulated scattering laws separately into the cutoff strain. Both give the same order of strain at B⁵=ε vᵢ²/ω with unit coefficients. The coefficient bounds follow by independently extremizing the strain and scattering ratios. The first section bounds the growth rate itself without assuming these ratios are uncorrelated.

## Sources

[Official statement for PC-4605](https://openrsi.foundation/openrsi-physics/commons/p/PC-004605/)

- [Rincon, Dynamo theories, weakly collisional regime](https://arxiv.org/pdf/1903.07829)
- [Earlier kinetic and explosive-growth closures](https://arxiv.org/abs/1912.11072)

- [Melville, Schekochihin & Kunz (2016), §§4.2.2–4.2.3, Eqs. 44–52](https://arxiv.org/abs/1512.08131)
- [St-Onge et al. (2020), §§1.1.2–1.1.3, Eqs. 1.9–1.15](https://arxiv.org/abs/2003.09760)
- [Zhou et al. (2023), §II.4, Eqs. 9–10](https://arxiv.org/abs/2308.01924)
