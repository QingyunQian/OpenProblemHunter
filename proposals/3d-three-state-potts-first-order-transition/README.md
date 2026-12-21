# First-Order Phase Transition of the Three-Dimensional Ferromagnetic Three-State Potts Model

This proposal formalizes the longstanding rigorous statistical-mechanics open problem asking whether the nearest-neighbor ferromagnetic **$3$-state Potts model** on the simple cubic lattice $\mathbb{Z}^3$ undergoes a **strictly first-order (discontinuous) phase transition** at its critical inverse temperature $\beta_c(3, 3)$—equivalently, whether its infinite-volume pressure exhibits a strictly positive latent heat $\Delta e > 0$, whether the wired and free Fortuin–Kasteleyn random-cluster measures strictly disagree at criticality ($\phi_{p_c, 3}^1 \neq \phi_{p_c, 3}^0$), and whether the spontaneous magnetization jumps discontinuously ($m^*(\beta_c^+) > 0$). Despite complete resolution of the $2\mathrm{D}$ dichotomy ($q \le 4$ continuous vs. $q > 4$ discontinuous), rigorous $3\mathrm{D}$ Ising ($q = 2$) continuity, rigorous large-$q$ and spread-out finite-range proofs in $d = 3$, and overwhelming numerical evidence of a weakly first-order transition, a rigorous proof for nearest-neighbor $q = 3$ on $\mathbb{Z}^3$ remains open.

## Contents

- `title.txt` — Proposal issue title.
- `verify.py` — Quantitative calibration and negative-control suite verifying the exact Fortuin–Kasteleyn identity on the $2 \times 2 \times 2$ cube ($3^8$ spin states vs. $2^{12}$ bond subsets) at $q = 3$, the exact Curie–Weiss mean-field continuous-vs.-first-order dichotomy ($q = 2$ vs. $q = 3$), Baxter's exact $2\mathrm{D}$ latent-heat benchmark, the exact $3\mathrm{D}$ simple-cubic Watson integral $I_{\mathrm{SC}} \approx 0.50546202$, and a deterministic $6^3$ Swendsen–Wang calibration across $\beta_c \approx 0.550565$ (`~ 1.44 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```

## Revised research question

### Statement

Consider the nearest-neighbor ferromagnetic **$q$-state Potts model** on the three-dimensional simple cubic lattice $\mathbb{Z}^3$ at $q = 3$. For any finite box $\Lambda_L = \{-L, \dots, L\}^3 \subset \mathbb{Z}^3$ with nearest-neighbor edge set $E(\Lambda_L)$ and boundary condition $\eta \in \{\mathrm{free}, 1\}$ (where $\eta = 1$ fixes all boundary spins to state $1$), the finite-volume Gibbs probability distribution on spin configurations $\sigma \in \{1, 2, 3\}^{\Lambda_L}$ at inverse temperature $\beta > 0$ is
$$\mu_{\Lambda_L, \beta, 3}^{\eta}(\sigma) := \frac{1}{Z_{\Lambda_L}^{\eta}(\beta, 3)} \exp\!\left(\beta \sum_{\{x, y\} \in E(\Lambda_L)} \mathbf{1}_{\sigma_x = \sigma_y}\right).$$
Via the Edwards–Sokal / **Fortuin–Kasteleyn (FK)** coupling (Fortuin and Kasteleyn 1972) with edge parameter $p = 1 - e^{-\beta} \in (0, 1)$, this spin system is exactly dual to the $3$-state **random-cluster model** $\phi_{\Lambda_L, p, 3}^{\xi}$ ($\xi \in \{0, 1\}$ for free and wired boundary conditions), with finite-volume weights proportional to $p^{|\omega|} (1 - p)^{|E(\Lambda_L)| - |\omega|} 3^{k^{\xi}(\omega)}$ where $k^{\xi}(\omega)$ counts connected components. Let
$$f(\beta) := \lim_{L \to \infty} \frac{1}{|\Lambda_L|} \ln Z_{\Lambda_L}^{\mathrm{free}}(\beta, 3)$$
denote the infinite-volume pressure (convex in $\beta$), and let $\phi_{p, 3}^0$ and $\phi_{p, 3}^1$ denote the infinite-volume free and wired random-cluster measures on $\mathbb{Z}^3$, which undergo a sharp order–disorder phase transition at a unique critical point $\beta_c(3, 3) \in (0, \infty)$ (equivalently $p_c(3, 3) = 1 - e^{-\beta_c(3, 3)}$, numerically $\beta_c(3, 3) \approx 0.550565$).

By standard Fortuin–Kasteleyn monotonicity and convexity theory, the phase transition at $\beta_c(3, 3)$ is **strictly first-order (discontinuous)** if and only if any (and hence all) of the following equivalent conditions hold:
1. **Strictly positive latent heat:** The right and left derivatives of the pressure strictly disagree at $\beta_c(3, 3)$:
   $$\Delta e := \partial_\beta^+ f\bigl(\beta_c(3, 3)\bigr) - \partial_\beta^- f\bigl(\beta_c(3, 3)\bigr) > 0.$$
2. **Coexistence of distinct infinite-volume random-cluster measures at criticality:** $\phi_{p_c, 3}^1 \neq \phi_{p_c, 3}^0$ (equivalently, $\phi_{p_c, 3}^1(e \text{ open}) > \phi_{p_c, 3}^0(e \text{ open})$ for a nearest-neighbor edge $e$).
3. **A gap between the two critical percolation densities.** Put $\theta^b=\phi^b_{p_c,3}(0\leftrightarrow\infty)$ for $b=0,1$. The criterion is $\theta^1>\theta^0$. Here one uses the free/wired uniqueness criterion on the lattice (Grimmett, The Random-Cluster Model, §5.3) together with stochastic domination and the pressure derivative identities. By the Edwards–Sokal coupling the plus magnetization tests the wired density. Positivity alone leaves the possibility of equal positive densities unless critical free percolation is excluded.

**Question.** For the nearest-neighbor three-state model on the cubic lattice, is $\Delta e>0$, equivalently $\phi^1_{p_c,3}\ne\phi^0_{p_c,3}$ or $\theta^1>\theta^0$?

*(Scope note: This asks for a **rigorous mathematical proof or disproof** for the short-range nearest-neighbor ferromagnetic $q = 3$ Potts model on $\mathbb{Z}^3$—distinct from antiferromagnetic Potts models (`PC-656`, `PC-932`, `PC-1537`), two-dimensional planar Potts models (`PC-653`, `PC-5688`, `PC-6885`), and Kac/long-range or sufficiently-large-$q$ limits.)*

### Best known result

While the two-dimensional Potts dichotomy is completely proved and three-dimensional Ising ($q = 2$) continuity and large-$q$ discontinuity are established rigorously, the physical $d = 3, q = 3$ case remains a celebrated open problem in mathematical statistical mechanics:

- **Complete $2\mathrm{D}$ dichotomy ($d = 2$):** On $\mathbb{Z}^2$, the critical point is exact ($e^{\beta_c(2, q)} = 1 + \sqrt{q}$) and the phase transition is rigorously proved to be **continuous** for $1 \le q \le 4$ (Duminil-Copin, Sidoravicius, and Tassion, `Commun. Math. Phys.` **349**, 47–107, 2017) and **first-order (discontinuous)** for every $q > 4$ (Duminil-Copin, Gagnebin, Harel, Manolescu, and Tassion, `Ann. Sci. Éc. Norm. Supér.` **54**(6), 1363–1413, 2021; `arXiv:1611.09877`).
- **Rigorous $3\mathrm{D}$ Ising ($q = 2$) continuity:** On $\mathbb{Z}^d$ for every $d \ge 3$, the $q = 2$ (Ising) ferromagnetic phase transition is rigorously **continuous** ($m^*(\beta_c^+) = 0$; Aizenman, Duminil-Copin, and Sidoravicius, `Commun. Math. Phys.` **334**(2), 719–742, 2015; `arXiv:1311.1937`), with polynomial critical one-arm decay in $d \ge 3$ proved in December 2026 (Pei, `arXiv:2612.12311`).
- **Rigorous large-$q$ first-order transitions in $d \ge 3$:** Kotecký and Shlosman (`Commun. Math. Phys.` **83**(4), 493–515, 1982) proved using Pirogov–Sinai contour expansions that the nearest-neighbor $q$-state Potts model on $\mathbb{Z}^d$ ($d \ge 2$) undergoes a first-order phase transition whenever $q \ge q_0(d)$ is sufficiently large. Biskup and Chayes (`Commun. Math. Phys.` **238**(1), 53–93, 2003) developed reflection-positivity and infrared-bound comparisons to prove first-order transitions for $q \ge 3$ in sufficiently high dimensions $d \ge d_0(q)$ and for moderate-to-large $q$ in $d = 3$, and Gobron and Merola (`J. Stat. Phys.` **126**(3), 507–583, 2007) extended rigorous first-order proofs down to $q = 3$ in $d = 3$ only for **sufficiently spread-out finite-range (Kac-type)** interactions—not for the nearest-neighbor lattice $\mathbb{Z}^3$.
- **Overwhelming numerical physics consensus for weakly first-order behavior:** High-precision multicanonical and cluster Monte Carlo simulations on $\mathbb{Z}^3$ (Janke and Villanova, `Nucl. Phys. B` **489**(3), 679–696, 1997; Bazavov, Berg, and Dubey, `Nucl. Phys. B` **802**, 421–434, 2008) consistently measure a clean double-peak energy histogram, $\beta_c \approx 0.550565$, a small but strictly positive latent heat ($\Delta e_{\mathrm{bond}} \approx 0.054$ per bond, i.e., $\Delta e_{\mathrm{site}} \approx 0.161$ per site), and a large but finite correlation length at coexistence ($\xi \approx 10$–$15$ lattice spacings). Recent 2026 quench studies (Pelissetto, Rossini, and Vicari, `J. Stat. Mech.` **2026**, 063206, `arXiv:2604.25351`) continue to treat the $3\mathrm{D}$ $q \ge 3$ Potts transition as weakly first-order, yet **no rigorous mathematical proof** exists for nearest-neighbor $q = 3$ on $\mathbb{Z}^3$.

### How an answer can be checked

- **Yes.** Prove a positive latent heat, distinct critical FK measures, or a strict critical density gap. A proof via positive wired density must also establish a gap, for example by ruling out an infinite free cluster.
- **No.** Prove zero latent heat, equality of the critical FK measures, or equality of the two critical percolation densities. Vanishing of both densities is sufficient but is not an additional requirement.
- **Quantitative baseline checks:** The accompanying `verify.py` verifies the exact Fortuin–Kasteleyn partition and two-point correlation identities on the $2 \times 2 \times 2$ cube at $q = 3$ ($3^8 = 6561$ spin states vs. $2^{12} = 4096$ bond subsets) to $< 10^{-13}$; verifies the exact mean-field (Curie–Weiss) dichotomy between continuous $q = 2$ and strictly first-order $q = 3$ ($\beta_c^{\mathrm{MF}} = 4\ln 2$, $m_+ = 1/2$, $\Delta u = 1/12$); verifies Baxter's exact $2\mathrm{D}$ latent heat dichotomy ($\Delta e_{2\mathrm{D}} = 0$ for $q \le 4$ vs. $> 0$ for $q \ge 5$); evaluates the exact $3\mathrm{D}$ simple-cubic Watson integral $I_{\mathrm{SC}} \approx 0.50546202$ quantifying the infrared fluctuation obstruction to naive reflection positivity at $q = 3$; and runs a deterministic $6^3$ Swendsen–Wang calibration across $\beta_c \approx 0.550565$.

### Sources

- C. M. Fortuin and P. W. Kasteleyn, *On the random-cluster model. I. Introduction and relation to other models*, Physica **57**(4), 536–564 (1972), https://doi.org/10.1016/0031-8914(72)90045-6.
- R. Kotecký and S. B. Shlosman, *First-order phase transitions in large entropy lattice models*, Commun. Math. Phys. **83**(4), 493–515 (1982), https://doi.org/10.1007/BF01208713.
- W. Janke and R. Villanova, *Three-dimensional 3-state Potts model revisited with new techniques*, Nucl. Phys. B **489**(3), 679–696 (1997), https://doi.org/10.1016/S0550-3213(96)00710-9.
- M. Biskup and L. Chayes, *Rigorous Analysis of Discontinuous Phase Transitions via Mean-Field Bounds*, Commun. Math. Phys. **238**(1), 53–93 (2003), https://doi.org/10.1007/s00220-003-0828-2.
- T. Gobron and I. Merola, *First-Order Phase Transition in Potts Models with Finite-Range Interactions*, J. Stat. Phys. **126**(3), 507–583 (2007), https://doi.org/10.1007/s10955-006-9230-8.
- A. Bazavov, B. A. Berg, and S. Dubey, *Phase transition properties of 3D Potts models*, Nucl. Phys. B **802**(3), 421–434 (2008), https://doi.org/10.1016/j.nuclphysb.2008.04.020.
- M. Aizenman, H. Duminil-Copin, and V. Sidoravicius, *Random Currents and Continuity of Ising Model's Spontaneous Magnetization*, Commun. Math. Phys. **334**(2), 719–742 (2015), https://doi.org/10.1007/s00220-014-2093-y, https://arxiv.org/abs/1311.1937.
- H. Duminil-Copin, V. Sidoravicius, and V. Tassion, *Continuity of the Phase Transition for Planar Random-Cluster and Potts Models with $1 \le q \le 4$*, Commun. Math. Phys. **349**(1), 47–107 (2017), https://doi.org/10.1007/s00220-016-2759-8.
- H. Duminil-Copin, M. Gagnebin, M. Harel, I. Manolescu, and V. Tassion, *Discontinuity of the phase transition for the planar random-cluster and Potts models with $q > 4$*, Ann. Sci. Éc. Norm. Supér. **54**(6), 1363–1413 (2021), https://doi.org/10.24033/asens.2485, https://arxiv.org/abs/1611.09877.
- A. Pelissetto, D. Rossini, and E. Vicari, *Spinodal-like scaling behavior after a temperature quench across the first-order phase transition in three-dimensional $q$-state Potts models*, J. Stat. Mech. **2026**(6), 063206 (2026), https://doi.org/10.1088/1742-5468/ae7bda, https://arxiv.org/abs/2604.25351.
- Y. R. Pei, *Polynomial one-arm decay for the critical Ising model in dimension three*, arXiv:2612.12311 (Dec 2026), https://doi.org/10.48550/arXiv.2612.12311, https://arxiv.org/abs/2612.12311.
- G. Grimmett, The Random-Cluster Model, Springer (2006), §5.3, uniqueness of random-cluster measures.
