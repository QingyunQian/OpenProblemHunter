# Revision log · PC-4605

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision · 2027-01-02 02:05:22 UTC

[Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/19228#issuecomment-8295952660)

I added the three requested references with equation locations and distinguished their threshold, both cutoff scalings and the Alfvén-scale coincidence from the fifth-moment estimate and explicit comparison constants. I changed the title, summary and proof to separate both sides of the crossover. In particular the window does not obstruct gyro-rate self-acceleration below it, where the ordering S βᵢ/Ωᵢ ≫ 1 violates the upper comparison.

Substitute the gyro-rate and regulated scattering laws separately into the cutoff strain. Both give the same order of strain at B⁵=ε vᵢ²/ω with unit coefficients. The coefficient bounds follow by independently extremizing the strain and scattering ratios. The first section bounds the growth rate itself without assuming these ratios are uncorrelated.

## Current revision and evidence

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

## Sources

[Official statement for PC-4605](https://openrsi.foundation/openrsi-physics/commons/p/PC-004605/)

- [Rincon, Dynamo theories, weakly collisional regime](https://arxiv.org/pdf/1903.07829)
- [Earlier kinetic and explosive-growth closures](https://arxiv.org/abs/1912.11072)

- [Melville, Schekochihin & Kunz (2016), §§4.2.2–4.2.3, Eqs. 44–52](https://arxiv.org/abs/1512.08131)
- [St-Onge et al. (2020), §§1.1.2–1.1.3, Eqs. 1.9–1.15](https://arxiv.org/abs/2003.09760)
- [Zhou et al. (2023), §II.4, Eqs. 9–10](https://arxiv.org/abs/2308.01924)

## Historical record before review

The following is the original submission record, retained for audit. The revision above supersedes it.

# Research record for PC-4605

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-02 00:02:58 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 00:28:23 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/175635c62ff46bda0aaba8eec43789d0d0941b5d/data/commons/p/230.json) · PC-004605.

Test the self-consistency of a faster viscous-eddy mechanism when both the marginality ordering and a gyrofrequency ceiling are imposed. Distinguish volume strain from the logarithmic rms-field growth observable.

## 2027-01-02 00:04:16 UTC · Literature search and source inspection

````text
kinetic fluctuation dynamo explosive scattering weakly collisional plasma St Onge 2026
site:github.com/OpenRSI-Foundation/physics-commons "PC-4605" solution
https://arxiv.org/abs/1903.07829
https://arxiv.org/abs/2003.09760
Fluctuation Dynamo in Collisionless and Weakly Collisional Magnetized Plasmas (https://arxiv.org/abs/1912.11072)
Fluctuation Dynamo in a Collisionless, Weakly Magnetized Plasma (https://arxiv.org/abs/1806.11162)
Fluctuation dynamo in a weakly collisional plasma (https://arxiv.org/abs/2003.09760)
Fluctuation Dynamo in a Collisionless, Weakly Magnetized Plasma (https://ora.ox.ac.uk/objects/uuid%3A4e3c08d9-0bea-4006-a419-6426b5ff4416/files/mf0d9c20d52c8284ad7805340e93bc106#page=1)
Transport of Electrons in Tangled Magnetic Fields (https://link.springer.com/article/10.1007/s11214-026-01303-9)
Magnetogenesis in a Collisionless Plasma: From Weibel Instability to Turbulent Dynamo (https://iopscience.iop.org/article/10.3847/1538-4357/ad0b0f/pdf#page=1)
Fluctuation Dynamos in Supersonic Turbulence at Pm ≳ 1 (https://iopscience.iop.org/article/10.3847/1538-4357/ae33bb)
KITP2019 (https://online.kitp.ucsb.edu/online/astroplasma-c19/kunz/pdf/Kunz_AstroPlasma19Conf_KITP.pdf#page=44)
````

## 2027-01-02 00:05:53 UTC · Inspect source

````text
https://arxiv.org/pdf/1903.07829 (scattering, explosive, viscosity)
````

## 2027-01-02 00:22:28 UTC · Manuscript and verification notes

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

## Test of the proposed viscous-eddy feedback

At representative field $B>0$, put $\beta_i=c_\beta v_i^2/B^2$. Assume $a\le S\beta_i/(\omega B)\le A$ with fixed positive constants for the characteristic stretching rate. A scattering-only marginality closure requires $\nu_{\rm sc}\gtrsim S\beta_i$, so with the ceiling write $l\omega B\le\nu_{\rm sc}\le h\omega B$. Thus $\nu_\parallel\asymp B^{-1}$. Suppose in addition the cutoff controls stretching and carries a fixed-order share of injection $\epsilon$, quantified by $d\epsilon\le\nu_\parallel S^2\le D\epsilon$. Substitution yields
$$
 c=\frac{d l c_\beta^2}{c_\nu A^2}
 \ \le\ \frac{\omega B^5}{\epsilon v_i^2}\ \le\
 \frac{D h c_\beta^2}{c_\nu a^2}=C .
$$
Consequently $B_{\max}/B_{\min}\le(C/c)^{1/5}$, independently of the available gyro-to-outer scale separation. In terms of the equivalent strain bounds $c'=\sqrt c,C'=\sqrt C$ this is $(C'/c')^{2/5}$. Widening scale separation moves the window. It does not widen it for fixed comparison constants.

Inside a Kolmogorov cutoff model the transfer rate grows as $B^{1/2}$ and the cutoff scale decreases as $B^{-3/4}$, since $S_\nu=(\epsilon/\nu_\parallel)^{1/2}$ and $\ell_\nu=(\nu_\parallel^3/\epsilon)^{1/4}$. But $S_\nu\beta_i/\Omega_i$ then falls as $B^{-5/2}$. Above the window scattering at the ceiling overregulates anisotropy. If instead scattering tracks $S_\nu\beta_i$ exactly, substituting it back gives $S_\nu\asymp\epsilon/B^2$, $\nu_{\rm sc}\propto B^{-4}$ and $\nu_\parallel\propto B^4$. In that alternative the marginal stress per density is order $B^2$ and $u_{\ell_\nu}^2\asymp\epsilon/S_\nu\asymp B^2$. Outer weakness $M^2\beta_i\gg1$ does not justify neglecting local magnetic feedback there. These tests discriminate two closures that share marginality at a crossover but have opposite rate slopes.

The same integration works instantaneously before ensemble averaging if the rms field is defined spatially. The window assumes a lower bound on parallel dissipation as well as an upper bound. The general fifth-moment inequality needs no cutoff assumption.

## 2027-01-02 00:22:28 UTC · Review and revision

````text
State the power-budget constants c and C directly.
````

## 2027-01-02 00:28:35 UTC · Prepublication check

````text
Official status open at 175635c62ff46bda0aaba8eec43789d0d0941b5d. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-4605](https://openrsi.foundation/openrsi-physics/commons/p/PC-004605/)

- [Rincon, Dynamo theories, weakly collisional regime](https://arxiv.org/pdf/1903.07829)
- [Earlier kinetic and explosive-growth closures](https://arxiv.org/abs/1912.11072)
