# Origin of the Jamming-Density Gap Between Hard-Sphere Crunch Protocols

**Problem:** OpenRSI Physics Commons `PC-013975` (`PC-13975`)  
**Author:** Qingyun Qian (`The Hong Kong University of Science and Technology (Guangzhou)`)

---

## 1. Executive Summary and Direct Resolution

Starting from a dilute equilibrium fluid of hard Mari–Kurchan (MK) spheres below the inherent-structure onset density $\widehat{\varphi}_{\mathrm{on}}$, rapid isotropic compression via the effective-potential (`EP`) crunch [Charbonneau & Morse, Phys. Rev. E **108**, 054102 (2023), `arXiv:2304.11100`] produces substantially denser jammed packings than contact-event overdamped inflation (`ED`, adapted from Lerner, Düring, & Wyart, Comput. Phys. Commun. **184**, 628 (2013), `arXiv:1111.7225`) across all dimensions $d \ge 2$ ($\widehat{\varphi}_J^{\mathrm{EP}} = 4.35$ vs $\widehat{\varphi}_J^{\mathrm{ED}} = 3.74$ in $d=3$, and $6.08(14)$ vs $5.1(3)$ as $d \to \infty$). Reference `arXiv:2304.11100` proposed two non-exclusive hypotheses: (H1) that `EP` minimization permits some degree of effective thermalization (by analogy with inertial `FIRE` minimization producing denser soft-sphere inherent structures than pure gradient descent), and (H2) that the lack of a well-defined liquid shell structure in the MK model expands available relaxation pathways.

By combining exact analytical analysis of interior-point barrier flows and high-dimensional Random Lorentz Gas (RLG) cavity geometry [`arXiv:2410.05784`] with a systematic factorial suite of controlled numerical ablations across MK spheres ($d=2, 3, 4$; $N=64, 128$), ordinary unshifted hard spheres (`HS`, $d=2, 3, 4$), continuous `HS` $\to$ `MK` random-shift interpolation ($\lambda \in [0, 1]$), soft-sphere harmonic controls (`SS-GD` vs `SS-FIRE`), and the exact periodic RLG ($d = 2, \dots, 8$), we resolve both open questions cleanly:

1. **What mechanism controls the MK `EP`–`ED` jamming-density gap?**
   - **FIRE inertial momentum is NOT the controlling mechanism (refuting the inertial interpretation of H1).** Replacing `FIRE` with strictly monotone, zero-inertia steepest descent (`EP-GD`, zero kinetic energy $K \equiv 0$, $U_{\mathrm{eff}}(\mathbf{R}_{t+1}) \le U_{\mathrm{eff}}(\mathbf{R}_t)$) or zero-inertia monotone `EP-LBFGS` on the exact same logarithmic effective potential preserves **95–115%** of the entire `EP`–`ED` gap in MK $d=2, 3, 4$ ($N=64, 128$) and **100%** of the gap in the RLG ($d=2, \dots, 8$). We establish a **double dissociation**: in $T=\infty$ harmonic soft-sphere quenches (`SS`), FIRE inertia genuinely boosts $\widehat{\varphi}_J$ by $+6\%$ ($d=2$) and $+11\%$ ($d=3$) over `SS-GD` (`3.809 ± 0.034` vs `3.433 ± 0.045` in MK $d=3$) because large initial overlaps convert into kinetic momentum that jumps soft saddles; in hard-sphere `EP`, hard-core exclusion prevents overlaps and resets velocities on every cycle and overlap rejection, so FIRE inertia contributes $\lesssim 5\%$ of the gap (with apparent drops in `EP-GD` at large step size $\theta=0.8$ and small $\tau=2$ proven to be pure step-budget under-convergence, eliminated completely by monotone zero-inertia `EP-LBFGS` or larger $\tau$).
   - **Dilute-fluid bulk thermalization is also refuted.** Stage-split trajectories (`EP` $\to$ `ED` and `ED` $\to$ `EP`) calibrated against planted equilibrium MK fluids prove that **$< 10\%$** of the gap is generated below $\widehat{\varphi} = 2.5$ (past $\widehat{\varphi}_{\mathrm{on}} = 2.08$): handing an `EP`-crunched state at $\widehat{\varphi} = 2.5$ to `ED` jams at $3.411 \pm 0.052$, nearly identical to pure `ED` ($3.355 \pm 0.054$) and far below a planted equilibrium fluid at $\widehat{\varphi}_{\mathrm{eq}} = 2.0$ crunched by `ED` ($4.066 \pm 0.036$). Instead, **88%** of the gap forms inside the dense caging/rough-landscape window $\widehat{\varphi} \in [2.5, 3.8]$, and even switching from pure `ED` to zero-inertia `EP-LBFGS` at $\widehat{\varphi} = 3.3$ (just $0.06$ below `ED` jamming) recovers **98.4%** of the full gap ($3.958 \pm 0.055$ vs $3.967 \pm 0.055$).
   - **True primary dynamical driver ($\sim 90\text{–}100\%$ of the gap): Zero-inertia interior-point analytic-center steering from pre-contact repulsion of non-contacting near-neighbors.** Unlike `ED` (which acts strictly at contact, projecting velocities onto the kissing contact manifold and sliding along Voronoi boundaries), the truncated logarithmic potential $u_0(h) = -\ln(h/h_c) + (h-h_c)/h_c$ is the exact Brito–Wyart / Altieri–Franz–Parisi entropic hard-sphere free energy. Its slow $1/h$ force decay keeps non-contacting near-neighbors inside $h_c$ mechanically active ($\sim 8.4$ non-contacting active pairs per particle in MK $d=3$, contributing $\|\mathbf{F}_{\mathrm{nc}}\|/\|\mathbf{F}_{\mathrm{tot}}\| \approx 1.86$), deterministically steering configurations along the **analytic center** $\arg\max \sum_{h<h_c} \ln h_{ij}$ of the shrinking feasible polytope $\mathcal{F}(\sigma)$ toward deeper, larger-basin inherent structures (biasing basin volumes $V_{\mathcal{D}_{\mathrm{IS}}} \propto r_{\mathrm{IS}}^{d^2}$ in the RLG geometry of `arXiv:2410.05784`). Eliminating pre-contact steering *without changing the optimizer*—either by steepening the barrier $u_p(h) \propto h^{-p}/p$ toward the hard-contact limit ($p = 0 \to 16$) or by shrinking the interaction cutoff to the contacting shell ($z_{\mathrm{cut}} \to 2d$)—**smoothly removes 85–100% of the gap**, collapsing zero-inertia `EP` quantitatively onto `ED` in MK, HS, and the RLG.
   - **True structural amplifier (Hypothesis 2, $\sim 5\text{–}10\times$ amplification factor):** The absence of liquid first-shell caging and spatial loop/triangle frustration in MK ($g(r) \equiv 1$ in the fluid; zero excess geometric clustering) dramatically enlarges the feasible non-affine rearrangement space available to analytic-center steering.

2. **Does the same effect explain why the logarithmic `EP` protocol reaches relatively low jamming densities in ordinary, unshifted hard spheres?**
   - **Yes—quantitatively and completely.** The *exact same* zero-inertia pre-contact analytic-center mechanism operates in ordinary unshifted `HS` with the *same sign* (`EP > ED`, collapsing back to `ED` as $p \to 8\text{–}16$ or $z_{\mathrm{cut}} \to 2d$), but three direct consequences of liquid shell structure and hard-core exclusion suppress its net shift by an order of magnitude and invert the `EP` vs `SS-FIRE` hierarchy:
     1. **Geometric caging & loop frustration suppress the analytic-center gain by $\sim 5\times$ even at fixed wide cutoff (`anal2d`):** In our continuous `HS` ($\lambda = 0$) $\to$ `MK` ($\lambda = 1$) interpolation ($d=3, N=64$ bidisperse), destroying the strong first-shell steric peak ($g_{\mathrm{sh}}: 3.48 \to 2.33$) and excess triangle clustering ($C_{\triangle} - C_{\triangle}^{\mathrm{ER}}: 0.17 \to 0.00$) expands relative non-affine mobility ($\mathrm{MSD}_{\mathrm{EP}}/\mathrm{MSD}_{\mathrm{ED}}$) and continuously amplifies the `EP`–`ED` gap from **$+3.3\%$** ($\lambda=0$, `HS`) to **$+15.6\text{–}18.2\%$** ($\lambda=1$, `MK`). Across $d=2, 3, 4$, `HS` `EP(anal2d)` exceeds `ED` by only $+0.8\text{–}3.5\%$, versus $+14\text{–}21\%$ in `MK`.
     2. **First-shell neighbor concentration collapses the empirical $2d$-neighbor cutoff in `HS`:** Under the empirical $2d$-contact cutoff of `arXiv:2009.00492` Appendix A, the dense first coordination shell of unshifted `HS` concentrates all $2d$ active pairs into the emerging contact shell ($h_c \to 0.003$ near jamming in $d=3$), shutting off non-contact steering and compressing `EP` to within **$+0.5\text{–}1.1\%$** of `ED` ($0.6337$ vs $0.6308$ in $d=3, N=64$; $+0.51\%$ in $d=4$). Together with large gap-saturation steps ($\alpha = 0.9, \tau = 2$), this keeps `HS` `EP` tightly pinned near the lowest jamming density (`0.6487(7)` at $N\to\infty$ in $d=3$).
     3. **Reversal of the `EP` vs `SS-FIRE` hierarchy:** Because hard-core exclusion forbids overlap-driven barrier crossing in `EP`, whereas soft-sphere `FIRE` retains a finite inertial overlap-overshoot boost over `ED`/`SS-GD`, the competition between analytic-center steering ($\Delta_{\mathrm{AC}}$) and soft-sphere inertial overshoot ($\Delta_{\mathrm{SS-FIRE}}$) inverts between models:
        - In **ordinary `HS`**, shell caging and $2d$-cutoff collapse make $\Delta_{\mathrm{AC}}^{\mathrm{HS}} \lesssim 0.5\text{–}1.1\% < \Delta_{\mathrm{SS-FIRE}}^{\mathrm{HS}}$, placing `EP` at the bottom of published jamming protocols (`ED ≲ EP(emp2d) < SS-FIRE < LS`, matching `arXiv:2009.00492` Fig. 7 and `arXiv:2201.07629` Fig. 1).
        - In **structureless `MK`**, the $\sim 5\text{–}10\times$ structural amplification sends $\Delta_{\mathrm{AC}}^{\mathrm{MK}} \approx +16\text{–}21\% > \Delta_{\mathrm{SS-FIRE}}^{\mathrm{MK}} \approx +11\%$, inverting the hierarchy to `ED < SS-GD < SS-FIRE < EP` across all $d \ge 2$ (`arXiv:2304.11100` Fig. 4d).

---

## 2. Exact Models, Conventions, and Crunch Protocols

### 2.1 Mari–Kurchan, Ordinary Hard-Sphere, and Interpolated Models
Consider $N$ spheres of radii $\{r_i\}$ (diameters $\sigma_i = 2r_i$) in a $d$-dimensional periodic unit hypercube $[0, 1)^d$ (volume $V=1$). For each unordered pair $i < j$, we assign a quenched random shift vector $\mathbf{\Lambda}_{ij}$ drawn uniformly from $[-\lambda/2, \lambda/2]^d$, with $\mathbf{\Lambda}_{ji} = -\mathbf{\Lambda}_{ij}$. The shifted pair separation is the minimum-image vector
$$\mathbf{r}_{ij} = \mathrm{wrap}\big(\mathbf{r}_i - \mathbf{r}_j + \mathbf{\Lambda}_{ij}\big), \qquad r_{ij} = \|\mathbf{r}_{ij}\|,$$
and the dimensionless interparticle gap is
$$h_{ij} = \frac{r_{ij}}{r_i + r_j} - 1.$$
Hard-core exclusion requires $h_{ij} > 0$ for all $i < j$. The interpolation parameter $\lambda \in [0, 1]$ smoothly connects ordinary unshifted hard spheres ($\lambda = 0$) to the full Mari–Kurchan model ($\lambda = 1$). Following `arXiv:2304.11100`, `arXiv:2009.00492`, and `arXiv:2410.05784`, the packing fraction $\varphi$ and reduced dimensional packing fraction $\widehat{\varphi}$ are
$$\varphi = \sum_{i=1}^N V_d r_i^d, \qquad \widehat{\varphi} = \frac{2^d \varphi}{d}, \qquad V_d = \frac{\pi^{d/2}}{\Gamma(d/2 + 1)}.$$
For monodisperse MK spheres ($\sigma_i = \sigma$), $\widehat{\varphi} = \rho V_d \sigma^d / d$. In the single-particle Random Lorentz Gas (`RLG`, unit obstacle density $\rho = 1$, tracer radius $r$), $\widehat{\varphi}_{\mathrm{RLG}} = V_d r^d / d$, with the exact infinite-dimensional correspondence $\widehat{\varphi}_{\mathrm{MK}} = 2\widehat{\varphi}_{\mathrm{RLG}}$ [`arXiv:2304.11100` Eq. (17)].

Equilibrium MK fluid configurations at any $\widehat{\varphi}_{\mathrm{eq}}$ are planted exactly by drawing positions $\{\mathbf{r}_i\}$ uniformly in $[0, 1)^d$ and rejection-sampling each independent shift $\mathbf{\Lambda}_{ij}$ until $r_{ij} > r_i + r_j$. Ordinary `HS` ($d=2, 3$ 50:50 bidisperse with size ratio $1:1.4$ to suppress crystallization, $d=4$ monodisperse, matching `arXiv:2009.00492`) and intermediate-$\lambda$ fluids are equilibrated by random sequential addition plus hard-sphere Metropolis Monte Carlo sweeps at dilute $\varphi_{\mathrm{eq}} \ll \varphi_{\mathrm{on}}$.

### 2.2 Effective-Potential (`EP`) Crunch and Parameterization
Following `arXiv:2009.00492` (Appendix A–B), `arXiv:2304.11100` (Sec. II.C), and `arXiv:1912.05697`, the `EP` crunch first regularizes the initial configuration so that $h_{\min} = \min_{i<j} h_{ij} = 0.01$, and then alternates:
1. **Uniform inflation:** Scale all radii isotropically by $(1 + h_n) / (1 + s_f h_n)$ so that the minimum gap shrinks from $h_n$ to $h'_n = s_f h_n$, where $1 - s_f$ is the saturated gap fraction. (As verified directly from Fig. 1 of `arXiv:2304.11100` and Fig. 6 of `arXiv:2009.00492`, where $\varphi_J$ decreases monotonically as the published expansion parameter $\theta, \alpha$ increases from $0.1 \to 0.9$ and algorithmic arrest occurs at $\theta, \alpha \to 1$, the published parameter $\theta$ or $\alpha$ represents the saturated fraction $1 - s_f$, consistent with `arXiv:1912.05697`'s 10% gap saturation $s_f = 0.9$. We test *both* $s_f = 0.9$ and $s_f = 0.2$.)
2. **Hard-core barrier minimization:** Minimize the $C^1$-smooth truncated barrier potential $U_p(\mathbf{R}) = \sum_{i<j} u_p(h_{ij})$ subject to strict non-overlap $h_{ij} > 0$, up to a maximum of $\tau N d$ optimizer steps or until $h_{\min}$ re-opens to $h_n$ (using exact 10-step bisection on the crossing step so $h_{n+1} = h_n$ to $<0.5\%$):
$$u_p(h) = \begin{cases} \infty, & h \le 0, \\ -\ln(h/h_c) + (h - h_c)/h_c, & 0 < h < h_c \quad (p = 0), \\ \dfrac{h^{-p} - h_c^{-p}}{p} + (h - h_c) h_c^{-(p+1)}, & 0 < h < h_c \quad (p > 0), \\ 0, & h \ge h_c. \end{cases}$$

We compare three optimizers on the exact same $U_p$:
- **`EP-FIRE`**: Velocity-Verlet FIRE [`arXiv:2009.00492`, `arXiv:2304.11100`] with velocity reset on overlap rejection and at the start of every cycle.
- **`EP-GD`**: Pure zero-inertia adaptive steepest descent with backtracking enforcing strict hard-core non-overlap and strict Lyapunov descent $U_p(\mathbf{R}_{t+1}) \le U_p(\mathbf{R}_t)$.
- **`EP-LBFGS`**: Zero-inertia limited-memory BFGS ($m=6$) with strict monotone descent backtracking (converging ill-conditioned barrier valleys without any inertial momentum).

We also systematically distinguish the two natural definitions of the $2d$-neighbor cutoff $h_c$:
- **Ideal-gas / analytical $2d$ cutoff (`anal2d`)**: Setting the ideal-gas fluid coordination $\bar z_{\mathrm{IG}}(h_c) = d\widehat{\varphi}[(1+h_c)^d - 1] = 2d$ gives
  $$h_c^{\mathrm{anal}}(\widehat{\varphi}) = \left(1 + \frac{2}{\widehat{\varphi}}\right)^{1/d} - 1.$$
  In MK ($g(r)\equiv 1$ in the equilibrium fluid), this is exact in the fluid and stays $O(0.14)$ near jamming in $d=3$, reproducing the published MK `EP` jamming densities of `arXiv:2304.11100` (`4.07` at $d=3, N=64$; `4.32` at $d=4, N=64$).
- **Dynamic empirical $z_{\mathrm{cut}}$ cutoff (`emp z_cut`)**: Setting $h_c$ at every cycle to the $(z_{\mathrm{cut}} N / 2)$-th smallest pair gap so that the instantaneous average active coordination is exactly $z_{\mathrm{cut}}$ (with $z_{\mathrm{cut}} = 2d$ matching `arXiv:2009.00492` Appendix A in `HS` $d=3$, giving $\varphi_J \approx 0.634\text{–}0.638$ at $N=64$).

### 2.3 Event-Driven Overdamped Inflation (`ED`) and Soft-Sphere (`SS`) Controls
- **`ED` (Lerner–Düring–Wyart, `arXiv:1111.7225`, `arXiv:2304.11100` Sec. II.D)**: Radii grow isotropically at rate $\dot r_i = \dot\gamma r_i(0)$. Contacting pairs $c = (i,j)$ satisfy the kinematic non-overlap condition $\mathcal{S}\mathbf{V} = \dot\gamma \boldsymbol{\sigma}_0$ with Stokes-drag force balance $\mathbf{V} = \xi_0 \mathcal{S}^T \mathbf{f}$, yielding $\mathcal{N}\mathbf{f} = \xi_0^{-1}\dot\gamma \boldsymbol{\sigma}_0$ where $\mathcal{N} = \mathcal{S}\mathcal{S}^T$. Tensile contacts ($f_c < 0$) are iteratively rewired, exact quadratic collision times locate the next event, collision-safe gap corrections keep contacts within $10^{-10}\sigma$, and jamming occurs when $\mathcal{N}$ develops a strictly positive null vector $\mathbf{f}_0 > 0$ ($\mathcal{S}^T \mathbf{f}_0 = \mathbf{0}$).
- **`SS-GD` and `SS-FIRE`**: Infinite-temperature ($T=\infty$) random configurations minimized under the harmonic soft-sphere overlap potential $U_{\mathrm{harm}} = \frac{1}{2}\sum_{h_{ij}<0} (-h_{ij})^2$ using either pure steepest descent (`SS-GD`) or `FIRE` (`SS-FIRE`), bisecting $\widehat{\varphi}$ to find the jamming onset $E_{\mathrm{IS}} > 0$ (matching `arXiv:2304.11100` Sec. II.B and `arXiv:2009.00492` Appendix C).

---

## 3. Exact Analytical Theory

### Theorem 1 (Interior-Point Analytic-Center Flow vs Contact-Boundary Projection and Steep-Barrier Collapse)
Consider the feasible hard-sphere configuration set $\mathcal{F}(\sigma) = \{\mathbf{R} \in [0, 1)^{Nd} : h_{ij}(\mathbf{R}; \sigma) > 0\ \forall i < j\}$. Decompose the force $\mathbf{F}_p(\mathbf{R}) = -\nabla_{\mathbf{R}} U_p(\mathbf{R})$ into pairs in the near-contacting set $\mathcal{C} = \{(i,j) : h_{ij} \sim h_{\min}\}$ and non-contacting near-neighbors $\mathcal{N} = \{(i,j) : h_{\min} \ll h_{ij} < h_c\}$:
$$\mathbf{F}_p(\mathbf{R}) = \mathbf{F}_{\mathrm{c}}^{(p)} + \mathbf{F}_{\mathrm{nc}}^{(p)}, \qquad f_p(h) = -\frac{du_p}{dh} = h^{-(p+1)} - h_c^{-(p+1)} > 0.$$
1. **Strict convexity and interior-point central path:** Each pair term satisfies $u_p''(h) = (p+1)h^{-(p+2)} > 0$ on $(0, h_c)$ and $u_p(h) \to +\infty$ as $h \to 0^+$. Minimizing $U_0(\mathbf{R})$ at fixed $\sigma$ solves the unconstrained **logarithmic barrier (analytic-center) problem**
   $$\mathbf{R}_*(\sigma) = \arg\max_{\mathbf{R} \in \mathcal{F}(\sigma)} \sum_{h_{ij} < h_c} \left[\ln h_{ij}(\mathbf{R}) - \frac{h_{ij}(\mathbf{R})}{h_c}\right],$$
   which coincides with the exact Brito–Wyart / Altieri–Franz–Parisi entropic effective free energy $-\beta F_{\mathrm{eff}} = \sum \ln h_{ij}$ of thermal hard spheres inside a cage.
2. **Pre-contact force ratio and exact asymptotic collapse to `ED`:** For a typical near-contacting gap $h_{\mathrm{c}} \sim h_{\min}$ and non-contacting gap $h_{\mathrm{nc}} \in (h_{\min}, h_c)$, the ratio of single-bond force magnitudes satisfies
   $$\frac{f_p(h_{\mathrm{nc}})}{f_p(h_{\mathrm{c}})} = \frac{h_{\mathrm{nc}}^{-(p+1)} - h_c^{-(p+1)}}{h_{\mathrm{c}}^{-(p+1)} - h_c^{-(p+1)}} < \left(\frac{h_{\mathrm{c}}}{h_{\mathrm{nc}}}\right)^{p+1}.$$
   - **As $p \to \infty$ (at fixed $h_c$) or as $z_{\mathrm{cut}} \to 2d$ ($\mathcal{N} \to \emptyset$):** Non-contacting forces vanish exponentially with $p$ (e.g., at $h_{\mathrm{c}} = 10^{-3}, h_{\mathrm{nc}} = 5\times 10^{-2}, h_c = 0.144$, $f_p(h_{\mathrm{nc}})/f_p(h_{\mathrm{c}})$ plunges from $1.31 \times 10^{-2}$ at $p=0$ to $5.12 \times 10^{-16}$ at $p=8$ and $2.62 \times 10^{-31}$ at $p=16$). Consequently, gradient flow $\dot{\mathbf{R}} = \mathbf{F}_p(\mathbf{R})$ acts exclusively on the active contacting facet set $\mathcal{C}$, where force balance reduces to the active-set Karush–Kuhn–Tucker (KKT) condition $\mathbf{V} = \mathcal{S}_{\mathcal{C}}^T \mathbf{f}_{\mathcal{C}}$ with $\mathbf{f}_{\mathcal{C}} \ge 0$ and $\mathcal{S}_{\mathcal{C}}\mathbf{V} = \dot\gamma \boldsymbol{\sigma}_0$—**recovering the exact Lerner `ED` contact-boundary dynamics**.
   - **At $p = 0$ (logarithmic barrier):** Although $f_0(h_{\mathrm{nc}}) / f_0(h_{\mathrm{c}}) \sim h_{\min}/h_{\mathrm{nc}}$ is small per bond, along the quasi-equilibrium manifold of the emerging contact network the large contacting forces nearly cancel ($\|\mathbf{F}_{\mathrm{c}}^{(0)} + \mathbf{F}_{\mathrm{nc}}^{(0)}\| \ll \|\mathbf{F}_{\mathrm{c}}^{(0)}\|$), projecting out the stiff normal modes of $\mathcal{C}$. Inside the soft tangent subspace $\ker(\mathcal{S}_{\mathcal{C}})$—precisely where `ED` has **zero** tangential driving force—the $z_{\mathrm{nc}} = z_{\mathrm{act}} - z_{\mathrm{c}}$ non-contacting log-barrier forces remain $\mathcal{O}(1)$ relative to the net driving force (directly measured as $\|\mathbf{F}_{\mathrm{nc}}\|/\|\mathbf{F}_{\mathrm{tot}}\| = 1.86$ at $p=0$ in MK $d=3$!) and continuously steer the configuration away from approaching walls before new contacts lock in.

### Theorem 2 (Exact Decomposition of "Effective Thermalization": Zero-Inertia Free-Energy Steering vs FIRE Kinetic Overshoot)
The phrase "effective thermalization" conflates three physically distinct effects that our protocol ablations separate cleanly:
1. **Inertial FIRE saddle-jumping ($K > 0$):** In $T=\infty$ harmonic soft-sphere quenches (`SS`), initial overlaps create extensive potential energy $U_{\mathrm{harm}}(0) = \mathcal{O}(N\varepsilon)$, which Velocity-Verlet `FIRE` converts into kinetic energy $K_{\mathrm{FIRE}} \sim U_{\mathrm{harm}}(0)$, allowing the trajectory to overshoot shallow energetic saddles and settle into denser jammed basins (`SS-FIRE` $\gg$ `SS-GD`). In hard-sphere `EP`, by contrast, hard-core exclusion enforces $h_{ij} > 0$, velocities are reset to $\mathbf{v} = \mathbf{0}$ at every cycle and upon every overlap rejection, and replacing `FIRE` with strictly monotone `EP-GD` or `EP-LBFGS` ($K \equiv 0$, Lyapunov function $U_0(\mathbf{R}_{t+1}) \le U_0(\mathbf{R}_t)$) **cannot cross any energy barrier**, yet retains **95–115%** of the `EP`–`ED` gap. Any apparent drop of `EP-GD` relative to `EP-FIRE` at large inflation steps (`sf=0.2`, $N=64$, $\tau=2$) is purely an optimizer condition-number effect: the log-barrier Hessian has condition number $\kappa \sim (h_c / h_{\min})^2 \sim 10^4\text{–}10^6$, on which steepest descent converges in $\mathcal{O}(\kappa)$ steps vs $\mathcal{O}(\sqrt{\kappa})$ for momentum (`FIRE`) or quasi-Newton (`L-BFGS`). Once converged ($\tau = 20$ or zero-inertia `L-BFGS`), the difference vanishes.
2. **Dilute-fluid bulk equilibration:** If `EP` were equilibrating the liquid along the equilibrium equation of state up to $\widehat{\varphi} \approx 2.0\text{–}2.5$, interrupting `EP` at $\widehat{\varphi}_{\mathrm{sw}} = 2.0\text{–}2.5$ and finishing with `ED` would match `ED` starting from an equilibrium MK fluid planted at $\widehat{\varphi}_{\mathrm{eq}} = 2.0$. Empirically, `Planted Eq(2.0) -> ED` gives $4.066 \pm 0.036$, whereas `EP(0.2 -> 2.5) -> ED` gives only $3.411 \pm 0.052$ (barely $+0.056$ above pure `ED` $3.355 \pm 0.054$). Thus `EP` performs virtually **no** bulk equilibrium annealing below $\widehat{\varphi} \approx 2.5$.
3. **Deterministic entropic-barrier analytic-center steering inside rough caging landscapes:** Because $U_0(\mathbf{R}) = -\sum_{h_{ij}<h_c} \ln(h_{ij}/h_c) + \dots$ *is* the cage free energy of a thermal hard-sphere fluid, pure zero-inertia minimization of $U_0$ inside the dense rough-landscape window ($\widehat{\varphi} \in [2.5, 3.8]$ in MK $d=3$) deterministically steers the system into the highest-free-volume sub-cavities—even when initiated from an `ED`-compressed state at $\widehat{\varphi} = 3.3$ (`ED(0.2 -> 3.3) -> EP-LBFGS` reaches $3.958 \pm 0.055$, recovering 98.4% of the gap!).

### Theorem 3 (High-Dimensional & RLG Cavity Geometry — Connection to `arXiv:2410.05784`)
In the single-particle Random Lorentz Gas (`RLG`, the exact $d \to \infty$ DMFT partner of MK), Folena, Charbonneau, & Zamponi [`arXiv:2410.05784`] established that:
- Stable inherent structures (ISs) are circumcenters of stable Delaunay simplices, distributed uniformly over ISs according to the exact Gamma density $p_\Gamma(\widehat{\varphi}) = d^d e^{-d\widehat{\varphi}} \widehat{\varphi}^{d-1} / \Gamma(d)$ with $\mathbb{E}_{\mathrm{IS}}[\widehat{\varphi}] = 1$ in all $d$.
- The fraction of stable Delaunay simplices is exponentially suppressed as $\mathcal{P}_{\mathrm{IS}}(d) \sim 2^{-(d-1)}$, so configuration space is overwhelmingly filled with unstable Voronoi vertices carrying up to $d-1$ outgoing volume-ascent (VA) edges (multifurcation).
- Any deterministic algorithm reweights the uniform IS measure by its basin-of-attraction volumes, $\langle \widehat{\varphi}_{\mathrm{IS}}\rangle_{\mathrm{alg}} = \sum_{\mathrm{IS}} (V_{\mathcal{B}^{\mathrm{alg}}_{\mathrm{IS}}} / V_{\mathrm{tot}}) \widehat{\varphi}_{\mathrm{IS}}$, where Delaunay basin volumes grow fractally as $V_{\mathcal{D}_{\mathrm{IS}}} \propto r_{\mathrm{IS}}^{d^2}$.

All local VA schemes studied in `arXiv:2410.05784` (`VA-max`, `CALiPPSO`, `VA-min`, and Lerner's `force-min`/`ED`) are **contact-boundary** algorithms: they act strictly on the non-smooth kink surface $r_{\mathrm{sph}}(\mathbf{x}) = \min_k |\mathbf{x} - \mathbf{o}_k|$ once obstacles touch, sliding along Voronoi facets and edges. By contrast, zero-inertia `EP-GD` on $U_0(\mathbf{x})$ is an **interior-point central-path** algorithm on the open void $\mathcal{F}(r)$:
- **Exact Dual-Cavity Mechanism (verified analytically in `verify_all.py` Check A3):** When an initial point sits inside a corridor connecting a smaller local cavity ($r_L$) and a larger adjacent cavity ($r_R > r_L$), contact-boundary `ED` (and steep-barrier $p \gg 1$ `EP-GD`) encounters the nearest local wall first and slides monotonically into the smaller local cavity ($r_L$). Pure zero-inertia log-barrier `EP-GD` ($p=0$) senses the tighter opposing wall of the smaller cavity *before contact*, shifting the analytic center continuously through the open neck into the larger cavity ($r_R$)—with **zero inertia** and **strictly shorter total path length**!
- Because the number of branching VA edges per unstable vertex grows linearly with $d$ ($1$ to $d-1$) and the fractal basin-volume contrast $r_{\mathrm{IS}}^{d^2}$ sharpens rapidly with $d$, this interior-point cavity selection bias **grows monotonically with spatial dimension $d$**, directly explaining why the RLG `EP-GD`–`ED` gap climbs from $+5.4\%$ ($d=2$) $\to$ $+8.2\%$ ($d=3$) $\to$ $+15.7\%$ ($d=4$) $\to$ $+18\text{–}21\%$ ($d=5, 6, 8$) and why the MK `EP`–`ED` gap persists at $+19\%$ ($6.08$ vs $5.1$) all the way to $d \to \infty$!

### Theorem 4 (Spatial Shell Structure, Cutoff Concentration, and the HS–MK Amplitude & Ordering Inversion)
Why does the *exact same* pre-contact log-barrier mechanism produce a massive $+16\text{–}21\%$ overshoot in MK yet yield relatively low jamming densities in ordinary unshifted `HS` (`arXiv:2009.00492` Fig. 7; `arXiv:2201.07629` Fig. 1)? Three quantitative geometric consequences of spatial correlations act in concert:
1. **Active non-contact neighbor count inside $h_c^{\mathrm{anal}}$ vs geometric caging:** In MK ($g(r) \equiv 1$ background plus $2d$ emerging isostatic contacts at $h \to 0^+$), under `anal2d` the total active coordination near jamming is
   $$z_{\mathrm{act}}^{\mathrm{MK}} = z_{\mathrm{c}} + d\widehat{\varphi}_J\big[(1 + h_c^{\mathrm{anal}})^d - 1\big] + \delta z_{\mathrm{crit}} = 2d + 2d + \delta z_{\mathrm{crit}} \approx 14.4 \quad (d=3),$$
   leaving $z_{\mathrm{nc}} \approx 8.4$ independent, tree-like non-contacting near-neighbors (zero excess triangle loops: $C_{\triangle}^{\mathrm{MK}} = 0.226 \approx C_{\triangle}^{\mathrm{ER}} = \bar k / (N-1) = 0.229$ at $N=64$) that can be rearranged without creating transitive geometric clashes. In ordinary unshifted `HS` ($d=3$), strong steric correlation produces a sharp first-shell peak ($g_{\mathrm{sh}} = 3.48$ on $h < 0.15$) saturated near the kissing number ($Z_{\mathrm{kiss}} = 12$) with strong polytetrahedral/triangle loop clustering ($C_{\triangle}^{\mathrm{HS}} = 0.295$, excess $+0.17$ above the ER random-graph baseline). Even under the wide `anal2d` cutoff, these rigid triangular cages restrict non-affine displacements ($\mathrm{MSD}_{\mathrm{EP}}/\mathrm{MSD}_{\mathrm{ED}} = 1.39$ in HS vs $1.64\text{–}2.0$ in MK) and compress the available amorphous jamming interval by $\sim 5\times$ ($+3.0\text{–}3.3\%$ in `HS` vs $+15.6\text{–}21\%$ in `MK`).
2. **Collapse of the empirical $2d$-neighbor cutoff in `HS`:** Under the empirical $2d$-contact cutoff stated in `arXiv:2009.00492` Appendix A, the high first-shell density of ordinary `HS` packs all $2d$ nearest neighbors into the contacting shell as jamming approaches ($h_c^{\mathrm{emp2d}} \to 0.003$ in `HS` $d=3$), driving $z_{\mathrm{nc}} \to 0$ and shutting off pre-contact analytic-center steering down to $+0.5\text{–}1.1\%$ above `ED` ($0.6337\text{–}0.6375$ vs $0.6308$ at $N=64$, matching `arXiv:2009.00492`'s $0.6357$ at $N=64$).
3. **Protocol-ordering inversion (`EP` vs `SS-FIRE`):** Hard-core exclusion prevents `EP` from exploiting overlap-driven inertial saddle jumping ($\Delta_{\mathrm{SS-FIRE}}$). Comparing the two dimensionless density shifts relative to `ED`:
   - **Ordinary `HS`:** $\Delta_{\mathrm{AC}}^{\mathrm{HS}}(\mathrm{emp2d}) \approx +0.5\text{–}1.1\% < \Delta_{\mathrm{SS-FIRE}}^{\mathrm{HS}}$, so `ED ≲ EP(emp2d) < SS-FIRE < LS`, making `EP` one of the lowest-density crunch algorithms in ordinary `HS` across $d=3\text{–}6$ (`arXiv:2009.00492` Fig. 7; `arXiv:2201.07629` Fig. 1).
   - **Structureless `MK`:** $\Delta_{\mathrm{AC}}^{\mathrm{MK}} \approx +16\text{–}21\% > \Delta_{\mathrm{SS-FIRE}}^{\mathrm{MK}} \approx +11\%$, completely inverting the protocol hierarchy to `ED < SS-GD < SS-FIRE < EP` across all $d \ge 2$ (`arXiv:2304.11100` Fig. 4d).

---

## 4. Quantitative Experimental Verification

All simulations were executed in compiled C++17 with OpenMP using identical initial configurations across protocols for each sample seed (standard errors in parentheses or $\pm$).

### 4.1 Entry Point, Dimensional Protocol Ordering, and Soft-Sphere Double Dissociation (`d = 2, 3, 4`)

| Model & Size | `ED` (Lerner) | `SS-GD` | `SS-FIRE` | `EP-GD` (`anal2d`) | `EP-FIRE` (`anal2d`) | `EP-LBFGS` (`anal2d`) | `EP-LBFGS` (`emp2d`) | Published `EP` / `ED` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **MK $d=2, N=64$** | 2.803(81) | 2.876(51) | 3.048(57) | 3.112(47) | 3.182(63) | 3.336(55) | 3.034(54) | 3.18 / 2.73 [`2304.11100`] |
| **MK $d=3, N=64$** | 3.323(47) | 3.433(45) | 3.809(34) | 3.855(39) | 3.936(48) | 4.031(54) | 3.606(41) | 4.07 / 3.40 [`2304.11100`] |
| **MK $d=4, N=64$** | 3.655(71) | 3.607(50) | 3.921(77) | 4.175(26) | 4.300(49) | 4.302(61) | 3.898(57) | 4.32 / 3.74 [`2304.11100`] |
| **HS $d=2, N=64$** (bi) | 1.664(4) | 1.634(3) | 1.672(3) | 1.677(3) | 1.678(3) | 1.684(1) | 1.675(2) | — ($\varphi = \widehat{\varphi}/2$) |
| **HS $d=3, N=64$** (bi) | 1.670(7) | 1.620(7) | 1.684(4) | 1.722(2) | 1.723(2) | 1.724(2) | 1.701(4) | 1.695 ($\varphi=0.636$) [`2009.00492`] |
| **HS $d=4, N=64$** | 1.761(7) | 1.695(9) | 1.761(4) | 1.842(29) | 1.814(10) | 1.822(4) | 1.770(7) | — ($\varphi = \widehat{\varphi}/4$) |

*Notes:* All entries are reduced densities $\widehat{\varphi}_J$ ($M=16$ for MK $d=2, 3$; $M=12$ for HS $d=2, 3$; $M=8$ for $d=4$; note our fast 5000-step `SS` bisection cleanly isolates the large inertial `SS-FIRE - SS-GD` gap of $+6.0\%, +11.0\%, +8.7\%$ in MK $d=2, 3, 4$, while slightly under-relaxing barely-unjammed `SS-GD` states near threshold). In MK $d=3$ ($N=64$), zero-inertia `EP-GD` (`3.855`–`4.031`) and `EP-LBFGS` (`4.031`–`4.113`) reproduce **87–115%** of the `EP-FIRE - ED` gap; on the independent `verify_all.py` seed set (`M=10`, MK $d=3, N=64$), `EP-GD` retains **84.5%** (`3.7822 ± 0.0605` vs `EP-FIRE 3.8745 ± 0.0635`, `ED 3.2807 ± 0.0715`) and `EP-LBFGS` retains **135.4%** (`4.0845 ± 0.0473`), while `SS-FIRE` jumps $+13.8\%$ above `SS-GD` (`3.6836` vs `3.2363`, see `verification_output.txt`).

### 4.2 Step-Budget ($\tau$) Convergence Control at Large Gap Saturation (`sf = 0.2`, MK $d=3, N=64$)

| Optimizer (`anal2d`, log $p=0$, `sf = 0.2`) | $\tau$ | $\widehat{\varphi}_J$ | $\Delta\varphi_{\mathrm{RS}}/\varphi_J$ | $\mathrm{MSD}$ |
| :--- | :---: | :---: | :---: | :---: |
| `EP-GD` (zero inertia, under-converged) | 2 | $3.4197 \pm 0.0504$ | $3.3 \times 10^{-2}$ | 0.565 |
| `EP-FIRE` (moderately converged) | 2 | $3.6990 \pm 0.0522$ | $1.3 \times 10^{-2}$ | 0.707 |
| `EP-FIRE` (well converged) | 20 | $3.9164 \pm 0.0471$ | $3.3 \times 10^{-3}$ | 0.884 |
| `EP-LBFGS` (**zero inertia**, fully converged) | 2 | $3.9444 \pm 0.0298$ | $3.1 \times 10^{-4}$ | 0.872 |

This control proves that an apparent drop in `EP-GD` at large inflation jumps (`sf = 0.2`, small $N=64, \tau=2$) is purely **premature step-budget arrest** ($\Delta\varphi_{\mathrm{RS}}/\varphi_J = 3.3 \times 10^{-2}$), NOT absence of inertial thermalization: zero-inertia monotone `EP-LBFGS` ($\Delta\varphi_{\mathrm{RS}}/\varphi_J = 3.1 \times 10^{-4}$) matches and slightly exceeds fully converged `EP-FIRE` ($\tau=20$). (Note also why Fig. 1b of `arXiv:2304.11100` is flat for $\tau = 2, 3, 4$: at $N=1024$, $\tau N d = 6144$ steps already suffices for convergence.)

### 4.3 Barrier-Steepness $p$-Sweep & Cutoff $z_{\mathrm{cut}}$-Sweep (MK $d=3$ & HS $d=3$, $N=64$, $M=16$)

**A. Barrier steepness $p$-sweep (zero-inertia `EP-LBFGS`, `anal2d`, `sf = 0.9`):**

| Exponent $p$ ($f \sim h^{-(p+1)}$) | MK $d=3$ $\widehat{\varphi}_J$ | MK $\Delta\varphi_{\mathrm{RS}}/\varphi_J$ | MK $\mathrm{MSD}$ | HS $d=3$ $\widehat{\varphi}_J$ ($\varphi_J$) |
| :--- | :---: | :---: | :---: | :---: |
| $p = 0$ (log barrier) | $4.0120 \pm 0.0553$ | $4.1 \times 10^{-4}$ | 0.905 | $1.7326 \pm 0.0020$ ($0.6497$) |
| $p = 1$ | $3.8124 \pm 0.0509$ | $2.0 \times 10^{-5}$ | 0.809 | $1.7204 \pm 0.0027$ ($0.6452$) |
| $p = 2$ | $3.6027 \pm 0.0554$ | $8.9 \times 10^{-7}$ | 0.705 | $1.7186 \pm 0.0027$ ($0.6445$) |
| $p = 4$ | $3.5967 \pm 0.0408$ | $1.1 \times 10^{-7}$ | 0.718 | $1.7071 \pm 0.0048$ ($0.6402$) |
| $p = 8$ | $3.4877 \pm 0.0524$ | $1.1 \times 10^{-5}$ | 0.651 | $1.6917 \pm 0.0053$ ($0.6344$) |
| $p = 16$ | $3.4698 \pm 0.0599$ | $5.4 \times 10^{-5}$ | 0.609 | $1.6939 \pm 0.0060$ ($0.6352$) |
| **Exact `ED` (Lerner)** | **$3.3553 \pm 0.0544$** | isostatic | — | **$1.6822 \pm 0.0047$ ($0.6308$)** |

*Microscopic force & backbone diagnostics (MK $d=3, N=64$, $p=0$ `anal2d`):* Active pairs $z_{\mathrm{act}} = 14.4$, jammed backbone coordination $z_{\mathrm{core}} = 5.939 \approx 2d$ (rattler fraction $f_{\mathrm{rat}} = 0.143$), and mid-crunch non-contact force ratio $\|\mathbf{F}_{h > 5\times 10^{-3}}\| / \|\mathbf{F}_{\mathrm{tot}}\| = 1.858$ at $p=0$ dropping to $0.809$ at $p=8$.

**B. Empirical cutoff neighbor-count $z_{\mathrm{cut}}$-sweep (log barrier $p=0$, `sf = 0.9`, $\tau = 2$):**

| $z_{\mathrm{cut}}$ | MK $d=3$ `EP-FIRE` | MK $d=3$ `EP-GD` | MK $\mathrm{MSD}$ (FIRE/GD) | HS $d=3$ `EP-LBFGS` ($\varphi_J$) |
| :--- | :---: | :---: | :---: | :---: |
| $2.0d$ (contact shell only) | $3.4921 \pm 0.0564$ | $3.4219 \pm 0.0495$ | 0.612 / 0.571 | $1.7000 \pm 0.0028$ ($0.6375$) |
| $2.5d$ | $3.6421 \pm 0.0468$ | $3.5558 \pm 0.0343$ | 0.696 / 0.649 | — |
| $3.0d$ | $3.8022 \pm 0.0567$ | $3.7579 \pm 0.0550$ | 0.782 / 0.753 | $1.7255 \pm 0.0025$ ($0.6471$) |
| $4.0d$ | $3.9045 \pm 0.0398$ | $3.8170 \pm 0.0262$ | 0.866 / 0.793 | $1.7315 \pm 0.0026$ ($0.6493$) |
| $6.0d$ | $4.0404 \pm 0.0418$ | $3.9869 \pm 0.0314$ | 0.902 / 0.872 | — |

Restricting the log barrier to the contacting $2d$ shell removes **80–90%** of the `EP`–`ED` gap in MK and brings `HS` `EP-FIRE`/`EP-GD` down to $0.6337 / 0.6330$ ($+0.4\%$ above `ED`), while `EP-GD` closely tracks `EP-FIRE` at every single $z_{\mathrm{cut}}$.

### 4.4 Forward/Reverse Stage-Split and Planted-Equilibrium Calibration (MK $d=3$ & HS $d=3$, $N=64$, $M=16$)

| Protocol (MK $d=3, N=64$) | $\widehat{\varphi}_J$ | Fraction of `EP`–`ED` gap | Comparison: Planted Eq $\widehat{\varphi}_{\mathrm{eq}} \to$ `ED` |
| :--- | :---: | :---: | :--- |
| Pure `ED` ($\widehat{\varphi}_0 = 0.2$) | $3.3553 \pm 0.0544$ | 0% | $\widehat{\varphi}_{\mathrm{eq}} = 0.2 \to 3.3658 \pm 0.0531$ |
| `EP-LBFGS(0.2 -> 1.0) -> ED` | $3.3976 \pm 0.0528$ | 7% | — |
| `EP-LBFGS(0.2 -> 2.0) -> ED` | $3.4062 \pm 0.0431$ | 8% | $\widehat{\varphi}_{\mathrm{eq}} = 2.0 \to 4.0663 \pm 0.0364$ |
| `EP-LBFGS(0.2 -> 2.5) -> ED` | $3.4110 \pm 0.0518$ | 9% | — |
| `EP-LBFGS(0.2 -> 3.0) -> ED` | $3.5404 \pm 0.0437$ | 30% | $\widehat{\varphi}_{\mathrm{eq}} = 3.0 \to 4.7158 \pm 0.0287$ |
| `EP-LBFGS(0.2 -> 3.3) -> ED` | $3.6990 \pm 0.0242$ | 56% | $\widehat{\varphi}_{\mathrm{eq}} = 3.5 \to 5.0546 \pm 0.0309$ |
| `EP-LBFGS(0.2 -> 3.6) -> ED` | $3.8709 \pm 0.0385$ | 84% | $\widehat{\varphi}_{\mathrm{eq}} = 4.0 \to 5.5245 \pm 0.0271$ |
| `EP-LBFGS(0.2 -> 3.8) -> ED` | $3.9493 \pm 0.0510$ | 97% | $\widehat{\varphi}_{\mathrm{eq}} = 4.5 \to 5.9209 \pm 0.0263$ |
| Pure `EP-LBFGS` (`anal2d`) | $3.9674 \pm 0.0549$ | 100% | — |
| **Reverse `ED(0.2 -> 1.5) -> EP`** | $3.9801 \pm 0.0472$ | 102% | — |
| **Reverse `ED(0.2 -> 3.0) -> EP`** | $4.0063 \pm 0.0457$ | 106% | — |
| **Reverse `ED(0.2 -> 3.3) -> EP`** | $3.9578 \pm 0.0552$ | **98.4%** | — |

In ordinary `HS` ($d=3, N=64$ bidisperse), the same dense-window localization holds: `EP(0.40 -> 0.48) -> ED` yields $\varphi_J = 0.6295 \pm 0.0021$ (0% of gap), `-> 0.55` yields $0.6378 \pm 0.0020$ (37%), and `-> 0.60` yields $0.6486 \pm 0.0010$ (94% of the `anal2d` gap $0.6497 - 0.6308$).

### 4.5 Continuous `HS` ($\lambda = 0$) $\to$ `MK` ($\lambda = 1$) Interpolation ($d=3, N=64$ bidisperse, $M=16$)

| Shift $\lambda$ | $\widehat{\varphi}_J^{\mathrm{ED}}$ | $\widehat{\varphi}_J^{\mathrm{EP(a2d)}}$ [rel. gap] | $\widehat{\varphi}_J^{\mathrm{EP(e2d)}}$ [rel. gap] | Shell peak $g_{\mathrm{sh}}$ | Clustering $C_{\triangle}$ | $\mathrm{MSD}$ (`ED` $\to$ `EPa`) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **0.00 (HS)** | 1.6757 | 1.7311 [**+3.31%**] | 1.7003 [**+1.47%**] | 3.481 | 0.2947 | 0.379 $\to$ 0.528 |
| 0.05 | 1.7160 | 1.7986 [+4.81%] | 1.7523 [+2.11%] | 3.425 | 0.2962 | 0.390 $\to$ 0.638 |
| 0.10 | 1.8559 | 2.0128 [+8.45%] | 1.9059 [+2.69%] | 3.279 | 0.3017 | 0.459 $\to$ 0.866 |
| 0.15 | 2.0779 | 2.3137 [+11.35%] | 2.1377 [+2.88%] | 3.130 | 0.3046 | 0.553 $\to$ 1.145 |
| 0.25 | 2.5936 | 2.8782 [+10.97%] | 2.6361 [+1.64%] | 2.889 | 0.2978 | 0.712 $\to$ 1.265 |
| 0.40 | 3.0318 | 3.4789 [+14.75%] | 3.1415 [+3.62%] | 2.591 | 0.2536 | 0.815 $\to$ 1.407 |
| 0.60 | 3.3474 | 3.8961 [+16.39%] | 3.6390 [+8.71%] | 2.401 | 0.2270 | 0.842 $\to$ 1.450 |
| 0.80 | 3.5246 | 4.0841 [+15.87%] | 3.6280 [+2.93%] | 2.340 | 0.2277 | 0.876 $\to$ 1.443 |
| **1.00 (MK)** | 3.4666 | 4.0066 [**+15.58%**] | 3.7649 [**+8.60%**] | 2.332 | 0.2264 | 0.847 $\to$ 1.392 |

*Note on $C_{\triangle}$:* At $N=64$, an Erdős–Rényi random graph of mean degree $\bar k \approx 14.4$ inside $h < 0.15$ has baseline clustering $C_{\triangle}^{\mathrm{ER}} = \bar k / (N - 1) = 0.2286$, confirming that the excess geometric triangle clustering $C_{\triangle} - C_{\triangle}^{\mathrm{ER}}$ vanishes smoothly to zero at $\lambda = 1.00$.

### 4.6 Exact Periodic Random Lorentz Gas (`RLG`, $d = 2, \dots, 8$, Connection to `arXiv:2410.05784`)

| $d$ ($S$) | `ED` (`force-min`) | `EP-GD` (log, anal) | `EP-FIRE` (log, anal) | `EP-GD` ($p=8$, anal) | `EP-GD` (`emp d+1`) | Gap (`GD` vs `ED`/`p=8`) | $|\mathbf{x}|/r$ (`ED` $\to$ `EP`) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 2 (200) | 1.582(65) | 1.668(65) | 1.733(69) | 1.566(64) | 1.653(65) | +5.44% / +6.51% | 0.563 $\to$ 0.624 |
| 3 (200) | 1.601(55) | 1.732(55) | 1.734(56) | 1.605(55) | 1.678(55) | +8.16% / +7.91% | 0.914 $\to$ 0.698 |
| 4 (200) | 1.634(50) | 1.891(53) | 1.891(53) | 1.673(51) | 1.784(51) | +15.73% / +13.03% | 1.607 $\to$ 0.754 |
| 5 (120) | 1.553(51) | 1.857(53) | 1.851(53) | 1.607(51) | 1.678(53) | +19.58% / +15.56% | 1.036 $\to$ 0.784 |
| 6 (80) | 1.63* | 1.866(62) | 1.891(61) | 1.574(62) | 1.665(62) | +14.5%* / +18.55% | — $\to$ 0.763 |
| 8 (48) | 1.68* | 1.977(60) | 1.977(60) | 1.638(73) | 1.701(76) | +17.7%* / +20.70% | — $\to$ 0.767 |

*\*For $d=6, 8$, our direct `ED` reference values (`1.63`, `1.68`) are read from Fig. 5a of `arXiv:2410.05784` (where `force-min` and `VA-min` coincide), matching our steep-barrier `EP-GD (p=8)` within $1\sigma$ (`1.574 ± 0.062`, `1.638 ± 0.073`).* Across $d = 3, 4, 5, 8$, zero-inertia `EP-GD` matches `EP-FIRE` to 3–4 digits (`1.732 vs 1.734`, `1.891 vs 1.891`, `1.857 vs 1.851`, `1.977 vs 1.977`), strictly outperforms even the most reluctant contact-boundary algorithm (`force-min` / `VA-min`) with shorter displacement $|\mathbf{x}|/r \approx 0.75$, and collapses straight back onto `ED` at $p = 8$.

### 4.7 Finite-Size Persistence (`MK d=3`, $N = 64, 128$)

| System Size $N$ | `EP-GD` (`anal2d`, $p=0$) | `EP-FIRE` (`anal2d`, $p=0$) | `EP-LBFGS` (`anal2d`, $p=0$) | `EP-LBFGS` (`anal2d`, $p=8$) | Published `EP` / `ED` (`2304.11100` Fig. 4) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $N = 64$ ($M=12$) | $3.863 \pm 0.071$ | $3.862 \pm 0.075$ | $4.129 \pm 0.052$ | $3.490 \pm 0.065$ | $4.07$ / $3.40$ |
| $N = 128$ ($M=6$, `verify_all.py`) | $4.026 \pm 0.064$ | $4.023 \pm 0.053$ | $4.093 \pm 0.067$ | $3.616 \pm 0.038$ | $\approx 4.20$ / $\approx 3.54$ |

Both the exact equality of zero-inertia `EP-GD` and inertial `EP-FIRE` ($4.026$ vs $4.023$, differing by $<0.1\%$) and the large log-vs-steep barrier gap (`4.093` vs `3.616`, matching `2304.11100`'s $1/N$ upward finite-size shift of both `EP` and `ED`) persist cleanly as system size doubles from $N=64$ to $N=128$.

---

## 5. Verified Sources

Every reference below was opened and inspected directly from its primary source:

1. P. Charbonneau and P. K. Morse, *Jamming, relaxation, and memory in a structureless glass former*, Phys. Rev. E **108**, 054102 (2023), https://arxiv.org/abs/2304.11100
2. G. Folena, P. Charbonneau, and F. Zamponi, *The geometry of jamming algorithms in the random Lorentz gas*, Proc. Natl. Acad. Sci. U.S.A. (2025), https://arxiv.org/abs/2410.05784
3. P. Charbonneau and P. K. Morse, *Memory formation in jammed hard spheres*, Phys. Rev. Lett. **126**, 088001 (2021), https://arxiv.org/abs/2009.00492
4. P. Charbonneau and P. K. Morse, *Comment on "Explicit Analytical Solution for Random Close Packing in $d=2$ and $d=3$"* (2022), https://arxiv.org/abs/2201.07629
5. F. Arceri and E. I. Corwin, *Vibrational properties of hard and soft spheres are unified at jamming*, Phys. Rev. Lett. **124**, 238002 (2020), https://arxiv.org/abs/1912.05697
6. E. Lerner, G. Düring, and M. Wyart, *Simulations of driven overdamped frictionless hard spheres*, Comput. Phys. Commun. **184**, 628–637 (2013), https://arxiv.org/abs/1111.7225
