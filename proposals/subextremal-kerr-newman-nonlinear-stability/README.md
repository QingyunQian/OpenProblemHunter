# Global Nonlinear Stability of Subextremal Kerr–Newman Black Holes under the Asymptotically Flat Einstein–Maxwell Equations

This proposal formalizes the central open problem in asymptotically flat ($\Lambda = 0$) charged mathematical general relativity: whether every subextremal Kerr–Newman black hole $(M_0, a_0, Q_0)$ ($M_0 > 0, Q_0 \neq 0, a_0^2 + Q_0^2 < M_0^2$)—including the non-rotating charged Reissner–Nordström subfamily ($a_0 = 0, 0 < |Q_0| < M_0$)—is globally nonlinearly asymptotically stable under smooth, small asymptotically flat perturbations of the coupled $(3+1)$-dimensional Einstein–Maxwell equations. Building directly on the 2025–2026 frontier—Fang–Giorgi–Wan's Mass-Centered GCM gauge (`arXiv:2510.10811`, `2510.10814`), Hintz's separation and real-axis mode stability (`arXiv:2609.33661`, Sep 2026), and Xu–Sang–Dai's completion of closed-upper-half-plane linear mode stability (`arXiv:2612.14297`, Dec 9, 2026)—global nonlinear stability in electrovacuum ($\Lambda = 0$) remains completely open.

## Contents

- `title.txt` — Proposal issue title.
- `verify.py` — Geometric-PDE calibration and negative-control suite verifying the subextremal Kerr–Newman Smarr formula and Christodoulou–Ruffini first law, direct $(3+1)$ tensor residuals of $G_{\mu\nu} - 2 T_{\mu\nu}(F) = 0$, $R = 0$, $\nabla_\mu F^{\mu\nu} = 0$, and Gauss flux $= Q$ to $< 10^{-10}$, strict positivity of the decoupled Reissner–Nordström Regge–Wheeler–Zerilli potentials $V_\pm^{(\ell)}(r)$, Kerr–Newman prograde/retrograde equatorial photon spheres and superradiant band, and extremal/superextremal negative controls (`~ 0.013 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```

## Revised research question

### Statement

Consider the $(3+1)$-dimensional asymptotically flat ($\Lambda = 0$) **Einstein–Maxwell equations** for a Lorentzian metric $g$ and electromagnetic Faraday $2$-form $F$ (in geometric units $G = c = 1$):
$$\operatorname{Ric}(g)_{\mu\nu} = 2\, T(F)_{\mu\nu}, \qquad T(F)_{\mu\nu} := F_{\mu\alpha} F_\nu{}^\alpha - \frac{1}{4} g_{\mu\nu} F_{\alpha\beta} F^{\alpha\beta},$$
$$dF = 0, \qquad \nabla^\mu F_{\mu\nu} = 0.$$
Notice that $\operatorname{tr}_g T(F) = 0$ in four spacetime dimensions, so $R(g) = 0$ identically. For every parameter triple $(M, a, Q) \in \mathbb{R}^3$ satisfying the **subextremality** condition
$$M > 0, \qquad a^2 + Q^2 < M^2,$$
the stationary electrovacuum **Kerr–Newman** family $(g_{M, a, Q}, F_{M, a, Q})$ solves the Einstein–Maxwell system. In Boyer–Lindquist coordinates $(t, r, \theta, \phi)$ on the exterior region $r > r_+ := M + \sqrt{M^2 - a^2 - Q^2}$,
$$g_{M, a, Q} = -\frac{\Delta}{\Sigma}\bigl(dt - a\sin^2\theta\, d\phi\bigr)^2 + \frac{\Sigma}{\Delta} dr^2 + \Sigma\, d\theta^2 + \frac{\sin^2\theta}{\Sigma}\bigl((r^2 + a^2) d\phi - a\, dt\bigr)^2,$$
$$F_{M, a, Q} = dA_{M, a, Q}, \qquad A_{M, a, Q} = -\frac{Q r}{\Sigma}\bigl(dt - a\sin^2\theta\, d\phi\bigr),$$
where $\Sigma := r^2 + a^2 \cos^2\theta$ and $\Delta := r^2 - 2Mr + a^2 + Q^2 = (r - r_+)(r - r_-)$ has distinct simple roots $r_- < r_+$ and strictly positive surface gravity $\kappa_+ = \frac{r_+ - r_-}{2(r_+^2 + a^2)} > 0$. Setting $a = 0, 0 < |Q| < M$ yields the spherically symmetric charged **Reissner–Nordström** subfamily; setting $Q = 0, |a| < M$ yields the vacuum Kerr subfamily.

**Question.** Fix any charged subextremal reference with $M_0>0$, $0<|Q_0|$ and $a_0^2+Q_0^2<M_0^2$. Measure lengths in units of $M_0$. Use a smooth two-ended bridge $\Sigma\simeq\mathbb R\times S^2$ in the globally hyperbolic block, bent to cross the future outer horizons transversely above the bifurcation sphere and staying away from the inner horizons. Fix one such reference slice, asymptotically stationary at both ends. Ask about the future exterior of the **right** end. For smooth source-free constraint data on this identified slice impose $\int_{S^2} F=0$ on a right exterior sphere. By the constraints this eliminates magnetic charge on every homologous sphere. Let $Q_*=(4\pi)^{-1}\int_{S^2}{}^\star F$ with outward orientation at that end. Both fluxes are conserved.

Write $h$ for the difference of the spatial metrics and $U$ for the differences of the second fundamental form and both electromagnetic fields, all compared with reference data. Let $D,dV$ and the positive tensor norms be those of the reference spatial metric. Fix a smooth weight $w\ge1$ equal to the area radius asymptotically in both ends. Require
$$\sum_{j=0}^{20}\int_\Sigma w^{2j-3/2}|D^jh|^2 dV+
\sum_{j=0}^{19}\int_\Sigma w^{2j+1/2}|D^j U|^2 dV <\epsilon^2.$$
The weights admit $1/r$ metric and $1/r^2$ field tails. Do there exist $\epsilon_0,C,\sigma>0$ depending on the reference such that for every $0<\epsilon<\epsilon_0$ the future development has both properties below?
1. **Global exterior existence and completeness:** Future null infinity $\mathscr{I}^+$ is complete, and the domain of outer communications $J^-(\mathscr{I}^+) \cap J^+(\Sigma_0)$ is bounded to the future by a regular future event horizon $\mathcal{H}^+$ (with no exterior naked singularities or trapped-surface breakdown); and
2. **Decay to the final exterior.** There are $M_f,a_f$ with $|M_f-M_0|+|a_f-a_0|+|Q_*-Q_0|\le C\epsilon$ and $a_f^2+Q_*^2<M_f^2$. Allow a final choice of rest frame and spin axis. Require a single smooth identification from a late-time final Kerr–Newman exterior onto a future exterior neighborhood, extending regularly through the outer horizon and mapping horizons to horizons. Use ingoing coordinates with $\tau=v-r$ and regular angular charts on the final exterior. Write $b$ for the positive metric obtained by flipping the sign along the unit normal to the $\tau$ slices of the final metric. For each fixed $R>r_{+,f}$, on $r_{+,f}\le r\le R$ require
$$\sum_{j=0}^2\sup|\nabla_b^j(g-g_f)|_b+\sum_{j=0}^1\sup|\nabla_b^j(F-F_f)|_b\le C_R\epsilon(1+\tau)^{-\sigma}$$
for all sufficiently late $\tau$, with the fields pulled back by that same identification. Here $C_R$ is independent of the data and the final field has electric charge $Q_*$ and zero magnetic charge. This is compact-exterior decay including the horizon. Completeness at infinity is a separate condition.

*(Scope note: This asks for small-data **electrovacuum** Einstein–Maxwell nonlinear asymptotic stability in asymptotically flat spacetime ($\Lambda = 0$). It is strictly distinct from cosmological $\Lambda > 0$ Kerr–Newman–de Sitter stability (Hintz 2018), vacuum $Q = 0$ Kerr stability, and large-data charged scalar gravitational collapse (`PC-3483`). Even establishing the case $a_0 = 0, 0 < |Q_0| < M_0$ (nonlinear stability of subextremal Reissner–Nordström under pure Einstein–Maxwell perturbations without symmetry assumptions) would constitute a major partial breakthrough.)*

### Best known result

Remarkable breakthroughs in 2018–2026 have resolved the cosmological ($\Lambda > 0$) charged case, the uncharged ($Q = 0$) vacuum Kerr case, linear stability of Reissner–Nordström, and—in September–December 2026—full linear mode stability of subextremal Kerr–Newman, leaving full **nonlinear** stability in asymptotically flat ($\Lambda = 0$) electrovacuum wide open:

- **Cosmological $\Lambda > 0$ charged black holes (Hintz 2018):** Proved global nonlinear stability of slowly rotating **Kerr–Newman–de Sitter** black holes under the Einstein–Maxwell equations with positive cosmological constant $\Lambda > 0$ (`Ann. PDE` **4**(1), 11, 2018; `arXiv:1612.04489`), where exponential decay driven by the cosmological horizon replaces the delicate polynomial Price's-law tails of $\Lambda = 0$.
- **Linear stability of subextremal Reissner–Nordström (Giorgi 2020):** Established full linear stability of the non-rotating charged Reissner–Nordström family under coupled linearized Einstein–Maxwell perturbations, first for small charge (`Ann. PDE` **6**, 8, 2020; `arXiv:1904.04926`) and then across the **full subextremal range** $|Q| < M$ (`Commun. Math. Phys.` **380**(3), 1313–1360, 2020; `arXiv:1910.05630`), using decoupled gauge-invariant Regge–Wheeler–Zerilli systems.
- **Vacuum ($Q = 0$) Kerr nonlinear stability (Klainerman–Szeftel 2021/2023; Giorgi–Klainerman–Szeftel 2024; Hintz Jun 2026):** Proved global nonlinear stability of slowly rotating vacuum Kerr black holes ($|a| \ll M$, $Q = 0$) via Generally Covariant Modulated (GCM) hypersurfaces and Teukolsky wave estimates (`arXiv:2104.11857`; `Pure Appl. Math. Q.` **20**(7), 2865–3849, 2024, `arXiv:2205.14808`), and in June 2026 Hintz announced a proof covering the full subextremal vacuum Kerr range $|a| < M$ (`arXiv:2606.28253`, Jun 2026). None of these handles the coupled gravito-electromagnetic Einstein–Maxwell system at $Q \neq 0$.
- **Gravito-electromagnetic Teukolsky system and Mass-Centered GCM gauge for Kerr–Newman (Giorgi 2022; Fang–Giorgi–Wan Oct 2025):** Giorgi derived the coupled Teukolsky and Regge–Wheeler equations for Einstein–Maxwell perturbations of Kerr–Newman (`J. Hyperbolic Differ. Equ.` **19**(1), 1–139, 2022; `arXiv:2002.07228`). In October 2025, Fang, Giorgi, and Wan (`arXiv:2510.10811`, `arXiv:2510.10814`) resolved the $\ell = 1$ center-of-mass gauge breakdown induced by electromagnetic–gravitational coupling by constructing a **Mass-Centered GCM** framework explicitly aimed at the nonlinear stability of Reissner–Nordström and Kerr–Newman spacetimes.
- **Separation and full closed-upper-half-plane linear mode stability on subextremal Kerr–Newman (Hintz Sep 2026; Xu–Sang–Dai Dec 2026):** In September 2026, Hintz (`arXiv:2609.33661`, Sep 27, 2026) overcame Chandrasekhar's decades-old coupling obstruction between spin-$1$ and spin-$2$ radiative modes on full subextremal Kerr–Newman ($a^2 + Q^2 < M^2$) using a matrix integrating factor and proved **real-axis mode stability** ($\omega \in \mathbb{R}$). On December 9, 2026, Xu, Sang, and Dai (`arXiv:2612.14297`) excluded outgoing modes in the open upper half-plane $\operatorname{Im}\omega > 0$, proved a Wald-type reconstruction theorem for $\omega \neq 0$, and classified stationary modes including the magnetic-charge direction in the field-strength formulation (Theorem 3.3), removed here by the flux constraint, completing **closed-upper-half-plane linear mode stability** ($\operatorname{Im}\omega \ge 0$).
- **What remains open:** Upgrading the newly completed December 2026 linear mode stability to (i) uniform integrated local energy decay (Morawetz) and time-domain pointwise linear stability across all subextremal Kerr–Newman parameters, and (ii) **full global nonlinear asymptotic stability** under the coupled $(3+1)$-dimensional asymptotically flat Einstein–Maxwell PDEs—even for non-rotating Reissner–Nordström ($a = 0, 0 < |Q| < M$) and for full subextremal Kerr–Newman ($a^2 + Q^2 < M^2$).

### How an answer can be checked

Prove both conclusions for the stated smallness class at each fixed subextremal reference, with fluxes fixed as above. Alternatively disprove the quantified assertion for one reference by rigorous failure for arbitrarily small allowed data. A change of coordinates alone or a constant duality rotation introducing magnetic flux is not such a counterexample. The calibration checks stationary formulas only.

### Sources

- P. Hintz, *Non-linear Stability of the Kerr–Newman–de Sitter Family of Charged Black Holes*, Ann. PDE **4**(1), 11 (2018), https://doi.org/10.1007/s40818-018-0047-y, https://arxiv.org/abs/1612.04489.
- E. Giorgi, *The Linear Stability of Reissner–Nordström Spacetime for Small Charge*, Ann. PDE **6**, 8 (2020), https://doi.org/10.1007/s40818-020-00082-y, https://arxiv.org/abs/1904.04926.
- E. Giorgi, *The Linear Stability of Reissner–Nordström Spacetime: The Full Subextremal Range $|Q| < M$*, Commun. Math. Phys. **380**(3), 1313–1360 (2020), https://doi.org/10.1007/s00220-020-03893-z, https://arxiv.org/abs/1910.05630.
- E. Giorgi, *Electromagnetic-gravitational perturbations of Kerr–Newman spacetime: The Teukolsky and Regge–Wheeler equations*, J. Hyperbolic Differ. Equ. **19**(1), 1–139 (2022), https://doi.org/10.1142/S0219891622500011, https://arxiv.org/abs/2002.07228.
- S. Klainerman and J. Szeftel, *Kerr stability for small angular momentum*, arXiv:2104.11857 (2021), https://arxiv.org/abs/2104.11857.
- E. Giorgi, S. Klainerman, and J. Szeftel, *Wave equations estimates and the nonlinear stability of slowly rotating Kerr black holes*, Pure Appl. Math. Q. **20**(7), 2865–3849 (2024), https://doi.org/10.4310/PAMQ.241128023033, https://arxiv.org/abs/2205.14808.
- A. J. Fang, E. Giorgi, and J. Wan, *Mass-Centered GCM Framework in Perturbations of Kerr(-Newman)*, arXiv:2510.10811 (Oct 2025), https://arxiv.org/abs/2510.10811; and *Einstein-Maxwell Equations on Mass-Centered GCM Hypersurfaces*, arXiv:2510.10814 (Oct 2025), https://arxiv.org/abs/2510.10814.
- P. Hintz, *Nonlinear stability of subextremal Kerr black holes*, arXiv:2606.28253 (Jun 2026), https://arxiv.org/abs/2606.28253.
- P. Hintz, *Perturbations of Kerr-Newman black holes: separation and mode stability*, arXiv:2609.33661 (Sep 2026), https://arxiv.org/abs/2609.33661.
- Y. Xu, H. Sang, and B. Dai, *Closed-Upper-Half-Plane Mode Stability for the Linearized Einstein--Maxwell Equations on Subextremal Kerr--Newman Black Holes*, arXiv:2612.14297 (Dec 2026), https://doi.org/10.48550/arXiv.2612.14297, https://arxiv.org/abs/2612.14297.
