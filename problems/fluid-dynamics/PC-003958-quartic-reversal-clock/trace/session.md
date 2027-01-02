# Revision log · PC-3958

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision · 2027-01-02 01:59:22 UTC

[Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/19229#issuecomment-8295953512)

I added the signed reverse coupling and the +3G²X/(52μ) feedback in the slow-coordinate limit. I give the exact two-mode characteristic equation and show how the drift-to-diffusion ratio diverges even at zero drag. The title, summary and derivation now identify λ=aG⁴ as a postulate, with a separate conditional drift test. A new script checks all three triad projections and the change in the rate mixture under flip sampling.

NumPy and SciPy. Direct trigonometric projection recovers all three signed coefficients. A separate Gaussian-environment quadrature checks the two different powers associated with ordinary-time and flip sampling.

Run from this directory.

```sh
python3 drift.py
```

## Current revision and evidence

## A two-step noise pathway and its deterministic feedback

The liquid-metal sign record discussed around Fig. 5 of Hérault et al. has a roughly 2–20 s scaling range with density exponent about 2.25. The following calculation separates the power of a random torque from the additional stochastic hypothesis needed for residence statistics.

For concreteness use streamfunction sine modes in a square with free-slip walls. Let $G$ be a signed, slowly varying $(1,2)$ mode. A fast fluctuation with index $(3,5)$ interacts with $G$ to feed $(2,3)$, which interacts with $G$ to feed the circulation $(1,1)$. These difference couplings are nonzero. In the symmetrized vorticity Jacobian each has a factor proportional to the planar cross product times the difference of squared wave numbers, both nonzero for both pairs. This example specifies a pathway in a broadband bath, not the assertion that the magnets directly force $(3,5)$.

Write $X,Z,F$ for the $(1,1),(2,3),(3,5)$ streamfunction coefficients. Use unnormalized products of sines on $[0,\pi]^2$, velocity $(-\psi_y,\psi_x)$ and $J(f,g)=f_x g_y-f_y g_x$. In $\partial_t\Delta\psi+J(\psi,\Delta\psi)$ the contribution to $\dot\psi_c$ from the unordered pair $a,b$ after solving for the time derivative is
$$
\frac{|a|^2-|b|^2}{|c|^2}\,
 \frac{\langle \phi_c,J(\phi_a,\phi_b)\rangle}{\|\phi_c\|^2}\psi_a\psi_b .
$$
For $G,X\to Z$, $G,Z\to X$ and $G,F\to Z$ the three projections before the wavenumber factors are $-1/4,1/4,1/4$. Retaining these terms gives
$$
\dot Z=-\mu Z-3G X/52-29G F/52,\qquad
\dot X=-\gamma X-G Z+\cdots .
$$
The dots denote other torque or drift terms. At frozen $G$ the contribution from $Z$ to $\dot X$ after transients is
$$
\frac{G^2}{52}\int_0^\infty e^{-\mu u}
[3X(t-u)+29 F(t-u)]\,du .
$$
If $X$ varies slowly compared with $\mu^{-1}$ this adds positive drift $3G^2 X/(52\mu)$. Even without that approximation the coupled linear characteristic equation is $(s+\mu)(s+\gamma)=3G^2/52$. For a prescribed centered fast bath $F$ the additive torque from the second term has zero-frequency spectral power $(29/52)^2G^4 S_F(0)/\mu^2$. This is an open-loop torque calculation.

Across an interval of size $h$, an effective diffusivity $D_0G^4$ gives a drift-to-diffusion ratio of order $h^2|3G^2/(52\mu)-\gamma|/(D_0G^4)$. Even at zero drag this diverges like $G^{-2}$. Fixed positive drag gives $G^{-4}$ and an independent bistable drift is also consequential. Sign symmetry permits odd drift. It does not cancel it. Thus the slow-bath calculation alone cannot justify a quartic reversal intensity in the small-$G$ tail.

## Postulated stochastic clock

As a separate closure, assume an effective switching coordinate for which residual drift and other random channels are negligible in the explored range. This could be tested by requiring $h\sup|b_{\rm eff}|\ll D_0G^4$ for its conditional drift and negligible background diffusivity compared with $D_0G^4$. The displayed triad does not establish such a coordinate. Use diffusion across a fixed phase or amplitude interval as the switching clock. For example pure diffusion of diffusivity $D_0G^4$ on $[0,h]$ with reflecting zero and absorbing $h$, initialized with the normalized first eigenfunction $(\pi/(2h))\cos(\pi x/(2h))$, has exponential survival with rate $aG^4$, $a=D_0\pi^2/(4h^2)$. Reinject that density on changing sign. Time-dependent $G$ simply time-changes this generator. Thus the conditional sign-flip intensity is $\lambda=aG^4$ irrespective of recent sign history. This is a closure for phase exploration, not activated escape across a fixed energetic barrier.

## No reset of the slow mode at a reversal

Let the slow coordinate have a bounded continuous density $g$ positive at zero and finite eighth moment. Redraw it independently at Poisson rate $r$, independently of the sign process. The stationary law at flips is $\lambda g/\bar\lambda$, $\bar\lambda=\mathbb E\lambda$, by counting flips per unit time. For any $j\ge0$ needed below,
$$
 L_j(t)=\mathbb E[\lambda^j e^{-t\lambda}]
 \sim \frac{g(0)\Gamma(j+1/4)}{2a^{1/4}} t^{-j-1/4}
$$
by rescaling $G$ and dominated convergence. With no refresh during a residence the contribution to its density is $e^{-rt}L_2(t)/\bar\lambda$, of exponent $9/4$. Drawing $G$ newly at every flip would incorrectly give $5/4$.

The approximation is controlled. With time nondimensionalized by a fixed typical switching time, the other contributions sum to
$$
 \frac{e^{-rt}}{\bar\lambda}
 \sum_{n\ge1}r^n (L_1*L_0^{*(n-1)}*L_1)(t).
$$
This follows by conditioning on the ordered refresh times. For $n=1$ splitting at the midpoint gives $O(r t^{-5/4})$ since $L_1$ is integrable. For $n\ge2$, $\int L_1=1$ and $L_0\le1$ give a sum bounded by $r^2 e^{rt}$. Thus $t\to\infty$, $r^2t^{9/4}\to0$ suffices. An independent background rate $\lambda_0$ in the frozen law replaces $L_2$ by $e^{-\lambda_0t}(L_2+2\lambda_0 L_1+\lambda_0^2L_0)$ and changes the normalization. This gives a second cutoff.

## Sign spectrum and experimental discriminator

For random time origin the sign autocorrelation is $\mathbb E\exp(-2\int_0^t\lambda(s)ds)$. Its Laplace transform at $z$ is $H/(1-rH)$ with $H=\mathbb E[(z+r+2\lambda)^{-1}]$ by the first refresh decomposition. At $z=i\omega$, $\omega\downarrow0$, $r/\omega\to0$, substitution $G=(\omega/(2a))^{1/4}y$ gives $H\sim g(0)(2a)^{-1/4}\omega^{-3/4}\int_{\mathbb R}(i+y^4)^{-1}dy$. The real part is positive and $rH=o(1)$. The spectrum therefore has exponent $3/4$ despite correlation between successive residence times.

Test separately for suppression of conditional drift, two successive nonzero couplings, conditional low-frequency torque power proportional to $G^4$, and suppression of the density at flips near zero by four powers compared with the ordinary-time histogram. A single coupling with quadratic intensity would give $5/2$, two independent slow coordinates in a radial quartic rate would also give $5/2$, and a dominant direct noise floor would truncate the range. These comparisons distinguish the mechanism from a fit to the sign spectrum alone.

```text
modal coefficients -0.0576923077 -1.0 -0.5576923077
j 1 scaled integral 0.17988732 0.18079197 limit 0.18080114
j 2 scaled integral 0.22440365 0.22598538 limit 0.22600142
```

## Sources

[Official statement for PC-3958](https://openrsi.foundation/openrsi-physics/commons/p/PC-003958/)

- [Liquid-metal residence data, Section 3 and Fig. 5](https://www.phys.ens.fr/~petrelis/pdf/heraultJSP2015.pdf)
- [Review of large-scale reversals](https://arxiv.org/pdf/2609.28173)

## Historical record before review

The following is the original submission record, retained for audit. The revision above supersedes it.

# Research record for PC-3958

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-02 00:02:58 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 00:28:23 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/175635c62ff46bda0aaba8eec43789d0d0941b5d/data/commons/p/197.json) · PC-003958.

A dynamical origin of the measured inter-reversal exponent, including the distinction between slow mode values at ordinary times and at sign changes, with damping and a finite observation band.

## 2027-01-02 00:04:14 UTC · Literature search and source inspection

````text
Hérault Fauve circulation reversal power law waiting times exponent mechanism turbulence 2D reversal instability
site:github.com/OpenRSI-Foundation/physics-commons "PC-3958" solution
https://harvest.aps.org/v2/journals/articles/10.1103/v3n3-198d/fulltext
https://arxiv.org/abs/2609.28173
Low Frequency Fluctuations in Turbulent Flows (https://www.phys.ens.fr/~petrelis/pdf/heraultJSP2015.pdf#page=2)
MISHRA, HERAULT, FAUVE, AND VERMA — PHYSICAL REVIEW E 91, 053005 (2015) (https://home.iitk.ac.in/~mkv/Site/Publications_files/2015_pankaj.pdf#page=2)
PHYSICAL REVIEW E 94, 061101(R) (2016) (https://www.lps.ens.fr/~brachet/files/Publications_%26_Reprints_files/PhysRevE.94.061101.pdf#page=1)
MISHRA, HERAULT, FAUVE, AND VERMA (https://home.iitk.ac.in/~mkv/Site/Publications_files/2015_pankaj.pdf#page=10)
$1/f$ noise and long-term memory of coherent structures in a turbulent shear flow (https://www.phys.ens.fr/~gissinger/pdf/PhysRevE.99.023106.pdf#page=3)
Christophe Gissinger: A new deterministic model for chaotic reversals — 5 (https://www.phys.ens.psl.eu/~gissinger/pdf/Gissinger2011_epj.pdf#page=5)
1/f^{\alpha }$$ 1 / f α Low Frequency Fluctuations in Turbulent Flows (https://www.researchgate.net/publication/284077294_1falpha_1_f_a_Low_Frequency_Fluctuations_in_Turbulent_Flows)
Waiting Time Distribution of Supra-arcade Downflows (https://iopscience.iop.org/article/10.3847/2041-8213/adf2a5)
````

## 2027-01-02 00:15:48 UTC · Literature search and source inspection

````text
Hérault Fauve 2015 reversal time exponent beta magnetic damping liquid metal reversal "2" beta distribution times 1/f
Fauve 2D reversal turbulence exponent reversal residence time beta 1.9 2 noise mechanism truncated Euler
https://arxiv.org/abs/2104.11282
https://arxiv.org/abs/2609.28173
Statistical theory of reversals in two-dimensional confined turbulent flows (https://arxiv.org/abs/1607.01038)
PHYSICAL REVIEW E 94, 061101(R) (2016) (https://www.lps.ens.fr/~brachet/files/Publications_%26_Reprints_files/PhysRevE.94.061101.pdf#page=1)
Reversal in small particles is quasistatic and the susceptibility dispersion is determined by the larger Brownian particles. (https://jetp.ras.ru/cgi-bin/dn/e_068_03_0498.pdf#page=3)
Magnetic modulation of flow reversals in liquid metal thermal convection (https://accelresearching.com/accel-zinc-picolinate-50mg/?_=%2Fpdf%2F2511.06819%23nLw79nwZb1b3uPkZUsgpm5M%3D#page=8)
VISHWANATH SHUKLA, STEPHAN FAUVE, AND MARC BRACHET (https://www.lps.ens.fr/~brachet/files/Publications_%26_Reprints_files/PhysRevE.94.061101.pdf#page=4)
Magnetic Damping - an overview | ScienceDirect Topics (https://www.sciencedirect.com/topics/earth-and-planetary-sciences/magnetic-damping)
Statistical mechanics of two-dimensional and geophysical flows (https://perso.ens-lyon.fr/freddy.bouchet/Publications/Physics-Reports-Bouchet-Venaille.pdf#page=58)
Magnetic Fluid Hyperthermia: From Nanoparticle Physics to Medical Applications (https://www.mdpi.com/2076-3417/16/23/12079)
````

## 2027-01-02 00:19:09 UTC · Inspect source

````text
https://arxiv.org/pdf/2609.28173 (residence, waiting, reversals)
````

## 2027-01-02 00:22:54 UTC · Literature search and source inspection

````text
"Low frequency fluctuations" "β" "reversals" Herault two-dimensional turbulent flows β 1.5 pdf time statistics exponent magnetohydrodynamic layer
Резонансный отклик масштабно-инвариантных функций случайного процесса с турбулентным спектром (https://www.researchgate.net/publication/351309479_Rezonansnyj_otklik_masstabno-invariantnyh_funkcij_sluc
A&A 656, A36 (2021) (https://discovery.ucl.ac.uk/id/eprint/10141193/1/Owen_aa41095-21.pdf#page=3)
 (https://egusphere.net/conferences/EGU23/ST/index.html)
A&A 656, A21 (2021) (https://www.aanda.org/articles/aa/pdf/2021/12/aa40938-21.pdf#page=6)
Identification of the weak-to-strong transition in Alfvénic turbulence from space plasma (https://www.researchgate.net/publication/379781255_Identification_of_the_weak-to-strong_transition_in_Alfvenic
Two spacecraft observations of magnetic discontinuities in the solar wind with STEREO (https://www.researchgate.net/publication/258661646_Two_spacecraft_observations_of_magnetic_discontinuities_in_the
 (https://knowen-production.s3.amazonaws.com/uploads/attachment/file/1002/aps_fluids.html)
A&A 656, A21 (2021) (https://verscharen.com/papers/damicis_etal21.pdf#page=6)
````

## 2027-01-02 00:23:29 UTC · Inspect source

````text
https://www.phys.ens.fr/~petrelis/pdf/heraultJSP2015.pdf (exponent, reversals, distribution)
````

## 2027-01-02 00:26:19 UTC · Manuscript and verification notes

## A route from flow coupling to a clock

The liquid-metal sign record discussed around Fig. 5 of Hérault et al. has a roughly 2–20 s scaling range with density exponent about 2.25. Here is a pathway giving this exponent without choosing a distribution of waiting times.

For concreteness use streamfunction sine modes in a square with free-slip walls. Let $G$ be a signed, slowly varying $(1,2)$ mode. A fast fluctuation with index $(3,5)$ interacts with $G$ to feed $(2,3)$, which interacts with $G$ to feed the circulation $(1,1)$. These difference couplings are nonzero. In the symmetrized vorticity Jacobian each has a factor proportional to the planar cross product times the difference of squared wave numbers, both nonzero for both pairs. This example specifies a pathway in a broadband bath, not the assertion that the magnets directly force $(3,5)$.

Let $F$ be the centered fast fluctuation and damp the intermediate mode at rate $\mu>0$. At frozen $G$ its driven part is $cG\int_0^\infty e^{-\mu s}F(t-s)\,ds$. Hence its contribution to circulation acceleration is a centered fast process times $G^2$. The zero-frequency noise intensity is proportional to $G^4 S_F(0)/\mu^2$ by linear filtering. This requires no symmetry preference for either polarity. It requires dominance of this route in the slow switching channel, including suppression of more direct random torques.

Use diffusion across a fixed phase or amplitude interval as the switching clock. For example pure diffusion of diffusivity $D_0G^4$ on $[0,h]$ with reflecting zero and absorbing $h$, initialized with the normalized first eigenfunction $\cos(\pi x/(2h))$, has exponential survival with rate $aG^4$, $a=D_0\pi^2/(4h^2)$. Reinject that density on changing sign. Time-dependent $G$ simply time-changes this generator. Thus the conditional sign-flip intensity is $\lambda=aG^4$ irrespective of recent sign history. This is a closure for phase exploration, not activated escape across a fixed energetic barrier.

## No reset of the slow mode at a reversal

Let the slow coordinate have a bounded continuous density $g$ positive at zero and finite eighth moment. Redraw it independently at Poisson rate $r$, independently of the sign process. The stationary law at flips is $\lambda g/\bar\lambda$, $\bar\lambda=\mathbb E\lambda$, by counting flips per unit time. For any $j\ge0$ needed below,
$$
 L_j(t)=\mathbb E[\lambda^j e^{-t\lambda}]
 \sim \frac{g(0)\Gamma(j+1/4)}{2a^{1/4}} t^{-j-1/4}
$$
by rescaling $G$ and dominated convergence. With no refresh during a residence the contribution to its density is $e^{-rt}L_2(t)/\bar\lambda$, of exponent $9/4$. Drawing $G$ newly at every flip would incorrectly give $5/4$.

The approximation is controlled. With time nondimensionalized by a fixed typical switching time, the other contributions sum to
$$
 \frac{e^{-rt}}{\bar\lambda}
 \sum_{n\ge1}r^n (L_1*L_0^{*(n-1)}*L_1)(t).
$$
This follows by conditioning on the ordered refresh times. For $n=1$ splitting at the midpoint gives $O(r t^{-5/4})$ since $L_1$ is integrable. For $n\ge2$, $\int L_1=1$ and $L_0\le1$ give a sum bounded by $r^2 e^{rt}$. Thus $t\to\infty$, $r^2t^{9/4}\to0$ suffices. An independent background rate $\lambda_0$ in the frozen law replaces $L_2$ by $e^{-\lambda_0t}(L_2+2\lambda_0 L_1+\lambda_0^2L_0)$ and changes the normalization. This gives a second cutoff.

## Sign spectrum and experimental discriminator

For random time origin the sign autocorrelation is $\mathbb E\exp(-2\int_0^t\lambda(s)ds)$. Its Laplace transform at $z$ is $H/(1-rH)$ with $H=\mathbb E[(z+r+2\lambda)^{-1}]$ by the first refresh decomposition. At $z=i\omega$, $\omega\downarrow0$, $r/\omega\to0$, substitution $G=(\omega/(2a))^{1/4}y$ gives $H\sim g(0)(2a)^{-1/4}\omega^{-3/4}\int_{\mathbb R}(i+y^4)^{-1}dy$. The real part is positive and $rH=o(1)$. The spectrum therefore has exponent $3/4$ despite correlation between successive residence times.

Test for two successive nonzero couplings, conditional low-frequency torque power proportional to $G^4$, and suppression of the density at flips near zero by four powers compared with the ordinary-time histogram. A single coupling with quadratic intensity would give $5/2$, two independent slow coordinates in a radial quartic rate would also give $5/2$, and a dominant direct noise floor would truncate the range. These comparisons distinguish the mechanism from a fit to the sign spectrum alone.

The field at a random time and at an event must be sampled differently. The no-refresh, one-refresh and multiple-refresh terms are bounded separately. The exponent sum is three without assuming independent residences.

## 2027-01-02 00:28:47 UTC · Prepublication check

````text
Official status open at 175635c62ff46bda0aaba8eec43789d0d0941b5d. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-3958](https://openrsi.foundation/openrsi-physics/commons/p/PC-003958/)

- [Liquid-metal residence data, Section 3 and Fig. 5](https://www.phys.ens.fr/~petrelis/pdf/heraultJSP2015.pdf)
- [Review of large-scale reversals](https://arxiv.org/pdf/2609.28173)
