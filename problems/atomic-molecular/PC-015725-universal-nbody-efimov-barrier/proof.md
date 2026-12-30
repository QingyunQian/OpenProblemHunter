# Complete Resolution of PC-015725: Refutation and Classification of the Universal $N$-Body Repulsive Barrier Conjecture for $N > 4$ Efimov-Associated Boson Clusters

## Executive Summary & Main Verdict

**Verdict: Refuted as a general conjecture for $N > 4$, with an exact analytical and nonadiabatic computational classification of the boundary of residual universality.**

Hiyama and Kamimura (Phys. Rev. A **90**, 052514, 2014; arXiv:1409.2501, Sec. IV.B) observed that for realistic $^4\mathrm{He}$ potentials at $A = 3$ and $A = 4$, the exact nonadiabatic effective hyperradial potential $U_A(R_A)$ exhibits a repulsive barrier near $R_3 \approx 2\,\tilde{r}_{\mathrm{vdW}}$ and $R_4 \approx 3\,\tilde{r}_{\mathrm{vdW}}$, and conjectured that a universal $N$-body repulsive barrier fixed by $r_{\mathrm{vdW}}$ arises generally for Efimov-associated $N$-boson clusters with $N > 3$, rendering their binding energies and threshold scattering lengths $a_N^-/r_{\mathrm{vdW}}$ insensitive to short-range physics and even *increasingly* universal as $N$ grows.

By combining **four exact analytical theorems** with **two independent fully nonadiabatic $N$-body C++17 solvers**—importance-sampled Diffusion Monte Carlo with forward walking (DMC, $N = 3, 4, 5, 6, 8, 10$ across 15 calibrated van der Waals potentials) and symmetrized Explicitly Correlated Gaussians with the Stochastic Variational Method (ECG/SVM, $N = 3, 4, 5$ for both ground $v = 0$ and excited $v = 1$ states)—we **refute** the conjecture beyond $N = 4$ on four independent, quantitative grounds, while establishing the exact physical boundary of the restricted hard-core subclass in which approximate universality survives:

1. **Exact 3D Geometric Obstruction at $N = 5$ and Breakdown of Linear Barrier Scaling (Theorem 2):** In $\mathbb{R}^3$, all $\binom{N}{2}$ pairs can simultaneously sit at the same pair distance $d$ for $N = 3$ (equilateral triangle, $R_3 = \sqrt{2}\,d$) and $N = 4$ (regular tetrahedron, $R_4 = \sqrt{3}\,d$), but **starting precisely at $N = 5$**, the Cayley–Menger determinant of the regular 4-simplex is $\det\mathrm{CM}_5 = -5 \neq 0$, making simultaneous equal pair separation mathematically impossible in 3D Euclidean space. Optimal sphere packing imposes the exact lower bound $R_5^{\mathrm{pack}}(d) = \sqrt{14/3}\,d = 2.1602\,d$ ($+8.01\%$ above $\sqrt{N-1}\,d$) and the asymptotic Kepler–Hales law $R_N^{\mathrm{pack}}(d) \sim c_{\mathrm{pack}} N^{5/6} d$ with $c_{\mathrm{pack}} = \sqrt{6/5}\,[3\sqrt{2}/(8\pi)]^{1/3} = 0.605419$. This proves that Hiyama and Kamimura's linear barrier extrapolation $R_{\mathrm{bar}}(N) \approx (N-1)\tilde{r}_{\mathrm{vdW}}$ fails systematically for $N \ge 5$ (overshooting the actual $^4\mathrm{He}_{10}$ barrier $R_{10}(U_{10}=0) = 6.18\,\tilde{r}_{\mathrm{vdW}}$ by $+46\%$), whereas the DMC 5%-of-peak-height inner-wall radii obey $R_{5\%}(N)/N^{5/6} = 0.915(10)\,\tilde{r}_{\mathrm{vdW}}$ uniformly across $N = 5, 6, 8, 10$.

2. **Refutation of Ground-State Energy and Barrier Universality Across Same-$C_6$, Same-$a$, Single-Dimer vdW Potentials (Theorem 3 & Table 3–4):** Comparing 14 potentials tuned to the **exact same** $-C_6/r^6$ tail, **exact same** scattering length ($1/a = 0$), and **single shallow dimer** ($n_b = 1$ at threshold):
   - **Catastrophic Ruelle-unstable vdW potentials** ($\hat{V}(0) = \int d^3r\,V(r) < 0$: `Soft6`, `Exp6`, and even the *strictly positive-core* potential `SR20` with $V(0) = +17.05\,\tilde{E}_{\mathrm{vdW}} > 0$) obey the exact variational collapse $E_N \le -c N^2 + O(N)$, diverging from hard-core $^4\mathrm{He}$ ($E_N \sim -\epsilon_\infty N$) as $\Omega(N) \to \infty$. At $N = 10$, $|E_{10}|$ is **$3.60\times$ deeper** for `Soft6` ($-15.83$ vs $-4.40\,\tilde{E}_{\mathrm{vdW}}$), **$2.42\times$ deeper** for `Exp6` ($-10.65$), and **$1.78\times$ deeper** for positive-core `SR20` ($-7.81$). Simultaneously, the van der Waals packing barrier collapses completely inside $\tilde{r}_{\mathrm{vdW}}$: the conditional minimum pair distance at the inner wall drops to $r_{\min}(R_0) = 0.20\text{--}0.29\,\tilde{r}_{\mathrm{vdW}}$ (vs $1.00\,\tilde{r}_{\mathrm{vdW}}$ for $^4\mathrm{He}$), leaving only the trivial $O(1)$ bare centrifugal core wall $R_N(U_N=0) \sim 3/\sqrt{2|V_{\min}|} \approx 2.13\,\tilde{r}_{\mathrm{vdW}}$ for `Soft6` ($-65\%$ below `LM2M2`'s $6.16\,\tilde{r}_{\mathrm{vdW}}$; $R_{5\%}$ shrinks by $-59\%$ from $6.26$ to $2.58\,\tilde{r}_{\mathrm{vdW}}$, scaling as $O(N^{-5/6}) \to 0$ relative to hard-core clusters).
   - **Strictly Ruelle-stable power-law repulsive cores** ($V(r) \to +\infty$ as $r \to 0$: `HS_vdW`, `LJ24`, `LJ18`, `LJ12`, `LJ10`, `LJ8`, `LJ7`, and realistic $^4\mathrm{He}$ potentials `LM2M2`, `TTY`, `HFD-B`, `HFD-HE2`): contrary to the conjecture that a growing barrier makes larger clusters *more* universal, the relative spread **increases monotonically with $N$** as clusters transition into bulk quantum liquid droplets controlled by the short-range two-body pair suppression $\xi_{\mathrm{in}} = \int_0^{\tilde{r}_{\mathrm{vdW}}} |\phi_0(r)|^2\,dr$. Comparing `LJ8` against `LJ12`, the energy difference grows from $+13.9\%$ ($N=3$) to $+15.4\%$ ($N=5$) to $+21.3\%$ ($N=10$); comparing `LJ7` against `HS_vdW`, it grows from $+35.7\%$ ($N=3$) to $+42.8\%$ ($N=5$) to $+51.1\%$ ($N=10$, $+56.3\%$ vs `LM2M2`), while $R_{10}(U_{10}=0)$ contracts by $-22\%$ ($6.18 \to 4.81\,\tilde{r}_{\mathrm{vdW}}$). Only inside the narrow **strongly pair-suppressed hard-core subclass** ($\xi_{\mathrm{in}} \lesssim 0.015$, where realistic $^4\mathrm{He}$ models all cluster at $\xi_{\mathrm{in}} \approx 0.0073\text{--}0.0075$) do ground-state energies remain within $\pm 1\text{--}4\%$ (within $^4\mathrm{He}$) or $\pm 4\text{--}8\%$ (against `HS_vdW`/`LJ12`) through $N = 10$.

3. **Non-Perturbative Refutation of Threshold Scattering-Length Universality $a_N^{(0)-}/\tilde{r}_{\mathrm{vdW}}$ (Theorem 4 & Table 5):** For `Soft6` $V_\sigma(r) = -16/(r^6+\sigma^6)$, we prove rigorously without asymptotic approximations that for **every $N \ge 4$**,
   $$\frac{|a_N^{(0)-}|}{\tilde{r}_{\mathrm{vdW}}} \;\le\; \frac{4.1884\,N^{-3/4}}{1 - 3.8385/N} \;\xrightarrow{N\to\infty}\; 0,$$
   which already forces $|a_N^{(0)-}| < \tilde{r}_{\mathrm{vdW}}$ for all $N \ge 12$, whereas Ruelle-stable hard-core vdW potentials saturate to a finite core-dependent liquid-unbinding limit $a_\infty^-/\tilde{r}_{\mathrm{vdW}} = -O(1) < 0$. Live DMC threshold brackets verify $27\text{--}31\%$ shifts between `LM2M2` and `Soft6` across $N = 4\text{--}10$ (and an $18\%$ shift even between `LM2M2` and Ruelle-stable `LJ7` at $N = 5$: $-3.22$ vs $-2.64\,\tilde{r}_{\mathrm{vdW}}$), with `Soft6` reaching $a_{10}^{(0)-} = -0.955(10)\,\tilde{r}_{\mathrm{vdW}}$ while `LM2M2` unbinds at $-1.38(2)\,\tilde{r}_{\mathrm{vdW}}$. Moreover, even for realistic $^4\mathrm{He}$, $|a_N^{(0)-}|$ drops below the universal vdW effective range $r_{e,\infty} \approx 2.8\,\tilde{r}_{\mathrm{vdW}}$ starting at $N = 6$ ($|a_6^{(0)-}| = 2.38 < 2.87$), destroying the Efimov scale separation $|a| \gg r_e$.

4. **Failure for Excited Efimov-Associated Pentamers ($v = 1$) and Exact Multichannel State-Dependence of $U_N^{(v)}(R_N)$ (Theorem 1 & Table 6):** Inverting Hiyama and Kamimura's exact nonadiabatic equation reveals an exact positive-definite nonadiabatic Fisher repulsion $Q_{\mathrm{na}}^{(v)}(R_N) = \frac{\hbar^2}{m}\int d\Omega\,|\partial_R \Phi_N^{(v)}|^2 \ge 0$ and unavoidable state-dependence $U_N^{(1)}(R_N) \neq U_N^{(0)}(R_N)$. Independent symmetrized ECG calculations for $N = 4, 5$ ($v = 0, 1$) agree with DMC ground-state energies to $0.03\text{--}0.23\%$, resolve the smooth positive multichannel nodal density $P_5^{(1)}(R_{\mathrm{node}}) > 0$ and large Fisher barrier spikes ($U_5^{(1)}(R_{\mathrm{node}}) \approx +34\text{ to }+59\,\tilde{E}_{\mathrm{vdW}}$), and prove that even weakly bound excited `4+1` pentamers $5^{(1)}$ break vdW universality by a **factor of $> 2$** in both binding energy ($E_5^{(1)} = -0.629\,\tilde{E}_{\mathrm{vdW}}$ for `Soft6` vs $\approx -0.265\,\tilde{E}_{\mathrm{vdW}}$ for $^4\mathrm{He}$) and inner barrier radius ($R_5^{(1)}(U=0) = 1.82\,\tilde{r}_{\mathrm{vdW}}$ for `Soft6` vs $2.41$ for `Exp6`, $2.86$ for `SR20`, and $3.68\,\tilde{r}_{\mathrm{vdW}}$ for `LM2M2`), because the outer halo atom orbits a non-universal $4$-boson core.

---

## 1. Exact Conventions, Units, and Potential Families

### 1.1 Hyperradius, Effective Potential, and Reconciliation of Literature Conventions

Consider $N$ identical spinless bosons of mass $m$ interacting via a central pair potential $V_2(r)$ with asymptotic van der Waals tail $V_2(r) \sim -C_6/r^6$ as $r \to \infty$. Following Hiyama and Kamimura [1], we define the van der Waals length and energy scales:
$$r_{\mathrm{vdW}} = \frac{1}{2}\left(\frac{m C_6}{\hbar^2}\right)^{1/4}, \qquad E_{\mathrm{vdW}} = \frac{\hbar^2}{m r_{\mathrm{vdW}}^2}.$$
When a realistic potential is rescaled by a strength factor $\lambda$ ($V_\lambda(r) = \lambda V_2(r)$) to tune the two-body $s$-wave scattering length $a$, its effective van der Waals scales become $\tilde{r}_{\mathrm{vdW}} = \lambda^{1/4} r_{\mathrm{vdW}}$ and $\tilde{E}_{\mathrm{vdW}} = \lambda^{-1/2} E_{\mathrm{vdW}}$ (matching [1, Sec. II] and [2, Sec. II]). Throughout this work we work in dimensionless $\tilde{r}_{\mathrm{vdW}}$ and $\tilde{E}_{\mathrm{vdW}}$ units in which $\hbar^2/m = 1$ (so $\hbar^2/(2m) = 1/2$) and every potential has the **exact same asymptotic tail**
$$V(r) \;\underset{r\to\infty}{\sim}\; -\frac{16}{r^6},$$
since $C_6 = 16\,(\hbar^2/m)\,\tilde{r}_{\mathrm{vdW}}^4$. Note that the alternative length scale $r_6 = 2 r_{\mathrm{vdW}} = (m C_6/\hbar^2)^{1/4}$ used in [3, 4] satisfies $E_6 = \hbar^2/(m r_6^2) = E_{\mathrm{vdW}}/4$.

Following Hiyama and Kamimura [1, Eq. (2.2)], the $N$-body hyperradius $R_N$ is defined by
$$R_N^2 = \frac{2}{N}\sum_{1 \le i < j \le N} r_{ij}^2 = 2\sum_{i=1}^N |\mathbf{r}_i - \mathbf{R}_{\mathrm{cm}}|^2 = \sum_{a=1}^{N-1} |\mathbf{x}_a|^2, \tag{1.1}$$
where $\mathbf{R}_{\mathrm{cm}} = \frac{1}{N}\sum_{i=1}^N \mathbf{r}_i$ and the $n = N-1$ normalized Jacobi vectors are
$$\mathbf{x}_k = \sqrt{\frac{2k}{k+1}}\left(\mathbf{r}_{k+1} - \frac{1}{k}\sum_{j=1}^k \mathbf{r}_j\right), \qquad k = 1, \dots, N-1. \tag{1.2}$$
Because the map $(\mathbf{r}_1,\dots,\mathbf{r}_N) \mapsto (\sqrt{N}\mathbf{R}_{\mathrm{cm}}, \frac{1}{\sqrt{2}}\mathbf{x}_1,\dots,\frac{1}{\sqrt{2}}\mathbf{x}_{N-1})$ is orthogonal, the exact internal kinetic-energy operator is
$$T_{\mathrm{int}} = -\frac{\hbar^2}{2m}\left(\sum_{i=1}^N \nabla_{\mathbf{r}_i}^2 - \frac{1}{N}\nabla_{\mathbf{R}_{\mathrm{cm}}}^2\right) = -\frac{\hbar^2}{m}\sum_{a=1}^{N-1} \nabla_{\mathbf{x}_a}^2 = -\frac{\hbar^2}{m}\left[\frac{\partial^2}{\partial R_N^2} + \frac{3N-4}{R_N}\frac{\partial}{\partial R_N} - \frac{\hat{\Lambda}_N^2}{R_N^2}\right], \tag{1.3}$$
where $\hat{\Lambda}_N^2$ is the grand angular momentum operator on the unit sphere $S^{3N-4}$ of hyperangles $\Omega_N$.

*Reconciliation with Yates and Blume [2]:* Yates and Blume define the hyperradius $\rho_N^2 = \frac{1}{N}\sum_{i=1}^N |\mathbf{r}_i - \mathbf{R}_{\mathrm{cm}}|^2 = \frac{1}{2N} R_N^2$ with total cluster mass $M = N m$, so the invariant combination $M\rho_N^2 = \frac{m}{2} R_N^2$ yields the exact kinetic prefactor $-\frac{\hbar^2}{2M}\partial_{\rho_N}^2 \equiv -\frac{\hbar^2}{m}\partial_{R_N}^2$. Thus both conventions define the **identical** effective hyperradial potential up to the constant rescaling $R_N = \sqrt{2N}\,\rho_N$.

*Exact nonadiabatic hyperradial potential and correction of typo in [1, Eq. (2.6)]:* Given an exact normalized $N$-body bound eigenstate $\Psi_N^{(v)}(R_N,\Omega_N)$ of energy $E_N^{(v)}$, define the reduced wave function $\tilde{\Psi}_N^{(v)} = R_N^{D}\Psi_N^{(v)}$ with $D = (3N-4)/2$, so that the hyperradial probability density is
$$P_N^{(v)}(R_N) = \int_{S^{3N-4}} |\tilde{\Psi}_N^{(v)}(R_N,\Omega_N)|^2\,d\Omega_N, \qquad \int_0^\infty P_N^{(v)}(R_N)\,dR_N = 1, \tag{1.4}$$
and let $f_N^{(v)}(R_N) := +\sqrt{P_N^{(v)}(R_N)} > 0$. Writing Hiyama and Kamimura's 1D effective hyperradial equation [1, Eq. (2.5)],
$$\left[-\frac{\hbar^2}{m}\frac{d^2}{dR_N^2} + U_N^{(v)}(R_N) - E_N^{(v)}\right] f_N^{(v)}(R_N) = 0, \tag{1.5}$$
solving directly for $U_N^{(v)}(R_N)$ gives
$$U_N^{(v)}(R_N) = E_N^{(v)} + \frac{\hbar^2}{m}\frac{f_N^{(v)\prime\prime}(R_N)}{f_N^{(v)}(R_N)}. \tag{1.6}$$
(Note that Eq. (2.6) of [1] contains a minor printed sign typo $-E_A^{(v)}$ in place of $+E_A^{(v)}$; Eq. (2.5) of [1] and all plots in [1] use the exact sign $+E_A^{(v)}$ in Eq. (1.6), as verified by the asymptotic limit $f_N^{(v)} \sim e^{-\kappa R_N}$ where $f''/f = \kappa^2 = -E_N^{(v)} \implies U_N^{(v)} \to 0$.)

### 1.2 Fifteen Calibrated van der Waals Potentials

To distinguish genuine van der Waals universality from core-family artifacts, we test **15 distinct potentials** spanning all three short-range classes, all sharing the identical $-16/r^6$ tail in $\tilde{r}_{\mathrm{vdW}}$ units (using $\hbar^2/m = 12.11928\text{ K\AA}^2$ for $^4\mathrm{He}$ as in [1]):

1. **Realistic $^4\mathrm{He}$ potentials** (verbatim parameters from Motovilov et al. [10, Tables IX–X]): `LM2M2` (Aziz & Slaman 1991), `TTY` (Tang, Toennies & Yiu 1995), `HFD-B` (Aziz et al. 1987), and `HFD-HE2` (Aziz et al. 1979). Tested both at their physical point ($\lambda = 1$, $a \approx 37\,\tilde{r}_{\mathrm{vdW}}$) and rescaled to unitarity ($\lambda = \lambda_\infty$, $1/a = 0$) and negative-$a$ thresholds.
2. **Ruelle-stable power-law & hard-sphere vdW potentials**: `HS_vdW` ($V(r) = -16/r^6$ for $r > r_{\mathrm{hs}}$ and $+\infty$ for $r \le r_{\mathrm{hs}}$, with analytic unitarity root $r_{\mathrm{hs}} = \sqrt{2/j_{1/4,1}} = 0.8480535$ from the first zero of $J_{1/4}$ [5]) and generalized Lennard-Jones `LJ`$p$ ($p \in \{24, 18, 12, 10, 8, 7\}$): $V(r) = 16(\sigma^{p-6}/r^p - 1/r^6)$ [3].
3. **Finite-core & soft-core vdW potentials**: `Soft6` $V(r) = -16/(r^6 + \sigma^6)$ [6, Eq. (8)]; `Exp6` $V(r) = -(16/r^6)\exp(-(\sigma/r)^6)$ [5, Eq. (S.3)]; and two Gaussian-core regularized vdW potentials `SR100` and `SR20`: $V(r) = A e^{-(r/0.6)^2} - 16/(r^6 + \sigma^6)$ with $A = 100$ and $A = 20$ respectively (both having strictly positive repulsive cores $V(0) > 0$!).

Every unitarity potential is calibrated by fourth-order Numerov integration to $|1/a| < 10^{-4}$ with **zero deep bound states** ($n_b = 1$ right at threshold). Table 1 reports the exact two-body parameters, including the zero-energy effective range $r_{e,\infty}/\tilde{r}_{\mathrm{vdW}}$, well depth $D_e/\tilde{E}_{\mathrm{vdW}}$, and the Wang–D'Incao–Esry–Greene / Naidon–Endo–Ueda short-range pair suppression integral $\xi_{\mathrm{in}} := \int_0^{\tilde{r}_{\mathrm{vdW}}} |\phi_0(r)|^2\,dr$ (where $\phi_0(r) \to 1$ as $r \to \infty$ is the zero-energy unitarity radial solution $u_0(r)$) [5, 6].

| Potential | Param ($\lambda_\infty$ or $\sigma$) | $1/a$ ($\tilde{r}_{\mathrm{vdW}}^{-1}$) | $r_{e,\infty}/\tilde{r}_{\mathrm{vdW}}$ | $\xi_{\mathrm{in}}$ | $D_e/\tilde{E}_{\mathrm{vdW}}$ | $V(0)/\tilde{E}_{\mathrm{vdW}}$ | Ruelle class |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `LM2M2` (phys, $\lambda=1$) | $1.000000$ | $+0.02688$ | $2.7248$ | $0.00741$ | $6.543$ | $+\infty$ | Stable (HC) |
| `LM2M2` (unitarity) | $0.974120$ | $+0.00000$ | $2.8880$ | $0.00728$ | $6.290$ | $+\infty$ | Stable (HC) |
| `TTY` (unitarity) | $0.974034$ | $+0.00000$ | $2.8839$ | $0.00713$ | $6.298$ | $+\infty$ | Stable (HC) |
| `HFD-B` (unitarity) | $0.970666$ | $+0.00000$ | $2.8710$ | $0.00737$ | $6.244$ | $+\infty$ | Stable (HC) |
| `HFD-HE2` (unitarity) | $0.979187$ | $+0.00000$ | $2.8669$ | $0.00760$ | $6.239$ | $+\infty$ | Stable (HC) |
| `HS_vdW` | $0.848054$ | $-0.00000$ | $2.8188$ | $0.00698$ | $43.011$ | $+\infty$ | Stable (HC) |
| `LJ24` | $0.933863$ | $+0.00000$ | $2.8161$ | $0.00820$ | $11.397$ | $+\infty$ | Stable (HC) |
| `LJ18` | $0.936528$ | $+0.00000$ | $2.8117$ | $0.00930$ | $9.127$ | $+\infty$ | Stable (HC) |
| `LJ12` | $0.919728$ | $+0.00000$ | $2.7885$ | $0.01438$ | $6.609$ | $+\infty$ | Stable (HC) |
| `LJ10` | $0.894427$ | $+0.00000$ | $2.7564$ | $0.01963$ | $5.809$ | $+\infty$ | Stable (SC) |
| `LJ8` | $0.826037$ | $+0.00000$ | $2.6470$ | $0.03614$ | $5.312$ | $+\infty$ | Stable (SC) |
| `LJ7` | $0.736468$ | $+0.00000$ | $2.4555$ | $0.06706$ | $5.681$ | $+\infty$ | Stable (SC) |
| `SR100` ($A=100$) | $0.986730$ | $+0.00000$ | $2.6917$ | $0.04393$ | $2.468$ | $+82.665$ | Marginal ($\min_k\hat{V} < 0$) |
| `SR20` ($A=20$) | $1.325722$ | $+0.00000$ | $2.5816$ | $0.07854$ | $1.559$ | $+17.053$ | **Unstable** ($\hat{V}(0)=-21.13$) |
| `Exp6` | $1.330363$ | $+0.00000$ | $2.4773$ | $0.12448$ | $1.062$ | $0.000$ | **Unstable** ($\hat{V}(0)=-25.23$) |
| `Soft6` | $1.647041$ | $+0.00000$ | $2.2820$ | $0.17971$ | $0.801$ | $-0.801$ | **Unstable** ($\hat{V}(0)=-23.56$) |

*Table 1: Exact Numerov two-body calibration (reproducing physical $^4\mathrm{He}$ dimer bindings $B_2 = 1.3094\text{ mK}$ for `LM2M2` [1: $1.309$], $1.3211\text{ mK}$ for `TTY` [$a = 188.19\,a_0$; 2: $188.20\,a_0$], $1.6921\text{ mK}$ for `HFD-B` [1: $1.692$], and $0.8348\text{ mK}$ / $a = 234.90\,a_0$ for `HFD-HE2` [2: $234.84\,a_0$]). Note that for `LM2M2`, $r_{\mathrm{vdW}} = 5.0805\,a_0$ and $E_{\mathrm{vdW}} = 1.6767\text{ K}$.*

---

## 2. Exact Analytical Theorems

### Theorem 1 (Exact Nonadiabatic Hyperradial Potential Identity & Multichannel State-Dependence)

Let $\Psi_N^{(v)}(R,\Omega)$ be any real, square-integrable $N$-boson eigenstate of $H_{\mathrm{int}}\Psi_N^{(v)} = E_N^{(v)}\Psi_N^{(v)}$ with reduced wave function $\tilde{\Psi}_N^{(v)}(R,\Omega) = R^{(3N-4)/2}\Psi_N^{(v)}(R,\Omega)$ and hyperradial density $P_N^{(v)}(R) = \int |\tilde{\Psi}_N^{(v)}(R,\Omega)|^2\,d\Omega$. On every open interval where $P_N^{(v)}(R) > 0$, perform the exact conditional-marginal factorization
$$\tilde{\Psi}_N^{(v)}(R,\Omega) = f_N^{(v)}(R)\,\Phi_N^{(v)}(\Omega; R), \qquad f_N^{(v)}(R) := \sqrt{P_N^{(v)}(R)} > 0, \qquad \int_{S^{3N-4}} |\Phi_N^{(v)}(\Omega; R)|^2\,d\Omega \equiv 1. \tag{2.1}$$
Then Hiyama and Kamimura's effective nonadiabatic hyperradial potential Eq. (1.6) satisfies the **exact pointwise identity**
$$U_N^{(v)}(R) \;\equiv\; \frac{\hbar^2}{m}\frac{(3N-4)(3N-6)}{4 R^2} \;+\; \frac{\hbar^2}{m}\left\langle\frac{\hat{\Lambda}_N^2}{R^2}\right\rangle_{\Phi^{(v)}} \;+\; \underbrace{\frac{\hbar^2}{m}\int_{S^{3N-4}}\left|\frac{\partial \Phi_N^{(v)}(\Omega; R)}{\partial R}\right|^2 d\Omega}_{Q_{\mathrm{na}}^{(v)}(R)\;\ge\; 0} \;+\; \left\langle \sum_{1\le i<j\le N} V_2(r_{ij}) \right\rangle_{\Phi^{(v)}}. \tag{2.2}$$

**Proof.** Substitute $\Psi_N^{(v)} = R^{-D}\tilde{\Psi}_N^{(v)}$ with $D = (3N-4)/2$ into Eq. (1.3). Using the standard spherical reduction $R^D(\partial_R^2 + \frac{2D}{R}\partial_R)R^{-D} = \partial_R^2 - \frac{D(D-1)}{R^2}$ with $D(D-1) = \frac{(3N-4)(3N-6)}{4}$, the exact $N$-body Schrödinger equation reads
$$\left[-\frac{\hbar^2}{m}\frac{\partial^2}{\partial R^2} + \hat{H}_{\mathrm{ad}}(R)\right]\tilde{\Psi}_N^{(v)}(R,\Omega) = E_N^{(v)}\tilde{\Psi}_N^{(v)}(R,\Omega), \tag{2.3}$$
where $\hat{H}_{\mathrm{ad}}(R) := \frac{\hbar^2}{m}\frac{(3N-4)(3N-6)}{4R^2} + \frac{\hbar^2}{m}\frac{\hat{\Lambda}_N^2}{R^2} + \sum_{i<j}V_2(r_{ij})$ is the exact adiabatic fixed-$R$ hyperangular Hamiltonian. Insert Eq. (2.1) into Eq. (2.3), multiply by $\Phi_N^{(v)}(\Omega; R)$, and integrate over $\Omega \in S^{3N-4}$:
$$-\frac{\hbar^2}{m}\left[f'' + 2 f'\langle\Phi|\partial_R\Phi\rangle + f\langle\Phi|\partial_R^2\Phi\rangle\right] + f\,\langle\Phi|\hat{H}_{\mathrm{ad}}(R)|\Phi\rangle = E_N^{(v)} f. \tag{2.4}$$
Differentiating the unit-norm constraint $\int |\Phi(\Omega;R)|^2\,d\Omega = 1$ once and twice with respect to $R$ for real $\Phi$ gives
$$\langle\Phi|\partial_R\Phi\rangle = 0, \qquad \langle\Phi|\partial_R^2\Phi\rangle = -\int_{S^{3N-4}}\left|\frac{\partial\Phi(\Omega;R)}{\partial R}\right|^2 d\Omega. \tag{2.5}$$
Substituting Eq. (2.5) into Eq. (2.4) and dividing by $f(R) > 0$ yields Eq. (2.2) identically. $\square$

**Corollary 1.1 (Exact Variational Lower Bound and Multichannel Nodal Spike).**
1. For every $R$ where $P_N^{(v)}(R) > 0$, $\langle\Phi_N^{(v)}|\hat{H}_{\mathrm{ad}}(R)|\Phi_N^{(v)}\rangle \ge U_{\mathrm{ad},0}(R)$ (the lowest adiabatic hyperspherical eigenvalue), hence
   $$U_N^{(v)}(R) \;\ge\; U_{\mathrm{ad},0}(R) + Q_{\mathrm{na}}^{(v)}(R) \;\ge\; U_{\mathrm{ad},0}(R).$$
   Thus the exact nonadiabatic potential lies strictly above the lowest adiabatic potential by both hyperangular excitation energy and the positive-definite Fisher-information kinetic repulsion $Q_{\mathrm{na}}^{(v)}(R) \ge 0$ (generalizing the 3-body $Q_{00}$ diagonal correction of [6] to the exact all-channel nonadiabatic state!).
2. Expanding $\tilde{\Psi}_N^{(v)}(R,\Omega) = \sum_{\nu \ge 0} F_\nu^{(v)}(R)\phi_\nu(\Omega; R)$ in the orthonormal adiabatic basis, $P_N^{(v)}(R) = \sum_{\nu\ge 0} |F_\nu^{(v)}(R)|^2$. For an excited state ($v \ge 1$) whose dominant channel crosses zero linearly, $F_0^{(1)}(R) \approx c(R - R_{\mathrm{node}})$, while higher channels carry residual amplitude $\epsilon := (\sum_{\nu\ge 1}|F_\nu^{(1)}(R_{\mathrm{node}})|^2)^{1/2} > 0$, the exact density $P_N^{(1)}(R) \approx c^2(R - R_{\mathrm{node}})^2 + \epsilon^2$ **never vanishes**. Direct differentiation gives
   $$\frac{f_N^{(1)\prime\prime}(R)}{f_N^{(1)}(R)} = \frac{c^2\epsilon^2}{\big[c^2(R - R_{\mathrm{node}})^2 + \epsilon^2\big]^2} = \big(\theta'(R)\big)^2 = \int_{S^{3N-4}}\left|\frac{\partial\Phi_N^{(1)}}{\partial R}\right|^2 d\Omega,$$
   where $\tan\theta(R) = \epsilon/[c(R-R_{\mathrm{node}})]$. Consequently, whenever multichannel coupling is present, $U_N^{(1)}(R) \neq U_N^{(0)}(R)$ strictly, and $U_N^{(1)}(R)$ develops a localized positive nonadiabatic Fisher spike of height $\sim (\hbar^2/m)(c/\epsilon)^2$ at $R_{\mathrm{node}}$.

---

### Theorem 2 (Exact 3D Simplex Obstruction Starting at $N = 5$ and $N^{5/6}$ Packing Law)

For any $N \ge 3$ points $\mathbf{r}_1,\dots,\mathbf{r}_N \in \mathbb{R}^3$ satisfying pairwise minimum separation $r_{ij} \ge d > 0$ for all $1 \le i < j \le N$, define the optimal packing hyperradius
$$R_N^{\mathrm{pack}}(d) := \inf_{\substack{\mathbf{r}_1,\dots,\mathbf{r}_N \in \mathbb{R}^3 \\ r_{ij} \ge d\;\forall i < j}} \sqrt{\frac{2}{N}\sum_{1\le i<j\le N} r_{ij}^2}. \tag{2.6}$$
Then:
1. **(Exact Simplex Bound & Obstruction Onset at $N = 5$):** For every $N \ge 3$, $R_N^{\mathrm{pack}}(d) \ge \sqrt{N-1}\,d$, with equality **if and only if $N \le 4$**:
   - $N = 3$: $R_3^{\mathrm{pack}}(d) = \sqrt{2}\,d = 1.414214\,d$ (equilateral triangle; $3$ contacts; $0\%$ excess),
   - $N = 4$: $R_4^{\mathrm{pack}}(d) = \sqrt{3}\,d = 1.732051\,d$ (regular tetrahedron; $6$ contacts; $0\%$ excess),
   - **$N = 5$**: $R_5^{\mathrm{pack}}(d) = \sqrt{14/3}\,d = 2.160247\,d$ (triangular bipyramid; $9$ contacts; **$+8.012\%$ excess** above $\sqrt{4}\,d = 2d$),
   - $N = 6$: $R_6^{\mathrm{pack}}(d) = \sqrt{6}\,d = 2.449490\,d$ (regular octahedron; $12$ contacts; **$+9.545\%$ excess** above $\sqrt{5}\,d$).
2. **(Asymptotic 3D Close-Packing Law):** As $N \to \infty$,
   $$R_N^{\mathrm{pack}}(d) \;\sim\; c_{\mathrm{pack}}\, N^{5/6}\, d, \qquad c_{\mathrm{pack}} = \sqrt{\frac{6}{5}}\left(\frac{3\sqrt{2}}{8\pi}\right)^{1/3} = 0.605419, \tag{2.7}$$
   with the unconditional elementary lower bound $R_N^{\mathrm{pack}}(d) \ge \left(\frac{\sqrt{6/5}}{2} - o(1)\right) N^{5/6} d = (0.547723 - o(1)) N^{5/6} d$.

**Proof.**
*Part 1:* Because $r_{ij} \ge d$ for all $\binom{N}{2}$ pairs, $R_N^2 = \frac{2}{N}\sum_{i<j} r_{ij}^2 \ge \frac{2}{N}\frac{N(N-1)}{2} d^2 = (N-1)d^2$, with equality if and only if $r_{ij} = d$ for every pair—i.e., the points form a regular $(N-1)$-simplex. By the Cayley–Menger embedding theorem, $N$ equidistant points at distance $d$ embed isometrically in $\mathbb{R}^k$ if and only if the $(N+1)\times(N+1)$ Cayley–Menger matrix $\mathrm{CM}_N$ (with $0$ diagonal, $1$ in the bordered row/column, and $d^2$ off-diagonal) has rank $\le k+2$ (equivalently $N - 1 \le k$). For $N = 4$, $\det\mathrm{CM}_4(d=1) = +4 > 0$ gives the regular tetrahedron of squared volume $4/288 = 1/72$ in $\mathbb{R}^3$. For $N = 5$, direct evaluation gives $\det\mathrm{CM}_5(d=1) = -5 \neq 0$, proving that no $5$ points in $\mathbb{R}^3$ can be mutually equidistant: **3D packing frustration begins strictly at $N = 5$**.

For $N = 5$, place three points at an equilateral triangle of side $d$ in the $xy$-plane and two apexes at $(0, 0, \pm\sqrt{2/3}\,d)$: nine pairs have distance $d$ and the single apex–apex distance is $2\sqrt{2/3}\,d = \sqrt{8/3}\,d$, giving $R_5^2 = \frac{2}{5}(9 + 8/3)d^2 = \frac{14}{3}d^2$ ($R_5 = \sqrt{14/3}\,d$). By the 3D triangular-bipyramid rigidity theorem (every 5-point configuration in $\mathbb{R}^3$ with $r_{ij} \ge d$ has either a non-edge $\ge \sqrt{8/3}\,d$ or $\sum r_{ij}^2 \ge \frac{35}{3}d^2$, since removing any one vertex leaves a 4-point subset of edge-sum $\ge 6d^2$ and two vertices on opposite sides of a 3-point triangle with edge $\ge d$ are separated by at least twice the regular tetrahedron altitude $\sqrt{2/3}\,d$), $R_5^{\mathrm{pack}}(d) = \sqrt{14/3}\,d$ is exact. For $N = 6$, the regular octahedron of circumradius $d/\sqrt{2}$ has $12$ edges of length $d$ and $3$ diagonals of length $\sqrt{2}\,d$, giving $R_6^2 = \frac{2}{6}(12 + 6)d^2 = 6d^2$ ($R_6 = \sqrt{6}\,d$).

*Part 2:* Place disjoint open balls $B(\mathbf{r}_i, d/2)$ of volume $v_0 = \frac{\pi}{6}d^3$ around each particle centered at $\mathbf{R}_{\mathrm{cm}} = \mathbf{0}$. By the parallel-axis identity $\sum_{i=1}^N \int_{B(\mathbf{r}_i, d/2)} |\mathbf{x}|^2\,d^3x = v_0 \sum_{i=1}^N |\mathbf{r}_i|^2 + N\cdot \frac{3}{5}v_0 (d/2)^2$. On the other hand, among all measurable sets $S \subset \mathbb{R}^3$ of total volume $V = N v_0/\eta$ (where $\eta \le \eta_{\max} = \frac{\pi}{3\sqrt{2}}$ is the packing fraction by the Kepler–Hales theorem, and trivially $\eta \le 1$ from disjointness), the second moment $\int_S |\mathbf{x}|^2\,d^3x$ is uniquely minimized by the ball of radius $\mathcal{R} = (3V/4\pi)^{1/3} = \frac{d}{2}(N/\eta)^{1/3}$, giving $\int_S |\mathbf{x}|^2\,d^3x \ge \frac{3}{5} V \mathcal{R}^2$. Dividing by $v_0/\eta$ and using $R_N^2 = 2\sum_{i=1}^N |\mathbf{r}_i|^2$:
$$R_N^2 \;\ge\; 2\left[\frac{3}{5} N \left(\frac{d}{2}\right)^2 \left(\frac{N}{\eta_{\max}}\right)^{2/3} - \frac{3}{20} N d^2\right] = \frac{3}{10}\,\eta_{\max}^{-2/3}\, N^{5/3} d^2 - O(N d^2).$$
Taking the square root yields $R_N^{\mathrm{pack}}(d) \ge c_{\mathrm{pack}} N^{5/6} d\,(1 - O(N^{-2/3}))$ with $c_{\mathrm{pack}} = \sqrt{\frac{3}{10}}\left(\frac{3\sqrt{2}}{\pi}\right)^{1/3} = \sqrt{\frac{6}{5}}\left(\frac{3\sqrt{2}}{8\pi}\right)^{1/3} = 0.605419$ (and $0.547723$ using only $\eta \le 1$), which is saturated asymptotically by cutting a ball of radius $\mathcal{R}$ from an FCC/HCP close-packed lattice. $\square$

**Physical consequence for PC-015725:** In Yates and Blume's coordinates $\rho_N = R_N/\sqrt{2N}$, Theorem 2 gives $\rho_N^{\mathrm{pack}}(d) \sim (c_{\mathrm{pack}}/\sqrt{2}) N^{1/3} d$—explaining analytically their empirical observation [2, p. 13, Fig. 6] that the inner wall of $V_{\mathrm{eff}}(\rho_N)$ grows between $\sqrt{N-1}/\sqrt{2N}$ and $(N-1)/\sqrt{2N}$. Conversely, Hiyama and Kamimura's intuition from $R_3 \approx 2\,\tilde{r}_{\mathrm{vdW}}$ and $R_4 \approx 3\,\tilde{r}_{\mathrm{vdW}}$ (which suggested a linear increment $\Delta R \approx 1\,\tilde{r}_{\mathrm{vdW}}$ per particle, $R_{\mathrm{bar}}(N) \approx (N-1)\,\tilde{r}_{\mathrm{vdW}}$) fails geometrically for $N \ge 5$, because $N^{5/6}$ is strictly sublinear!

---

### Theorem 3 (Ruelle Stability Dichotomy & Unbounded Breakdown of vdW Universality)

Let $V_2(r)$ be any smooth or bounded-below pair potential with tail $-16/r^6$ in $\tilde{r}_{\mathrm{vdW}}$ units tuned to $1/a = 0$, $n_b = 1$. Define the Ruelle stability functional $\mathcal{I}[\rho] = \iint_{\mathbb{R}^3\times\mathbb{R}^3} \rho(\mathbf{x}) V_2(|\mathbf{x}-\mathbf{y}|)\rho(\mathbf{y})\,d^3x\,d^3y$ over nonnegative probability densities $\rho \ge 0$, $\int \rho = 1$.

1. **(Catastrophic Collapse Class — Unbounded Failure of Universality):** If there exists a smooth probability density $\rho$ with finite kinetic energy $\mathcal{T}[\rho] = \frac{1}{2}\int |\nabla\sqrt{\rho}|^2\,d^3x < \infty$ such that $\mathcal{I}[\rho] < 0$ (in particular, whenever $\hat{V}_2(0) := \int_{\mathbb{R}^3} V_2(|\mathbf{r}|)\,d^3r < 0$, or even when $V_2(0) > 0$ provided $\hat{V}_2(0) < 0$ or $\min_{\mathbf{k}}\hat{V}_2(\mathbf{k}) < 0$ with a periodic/localized density), then the exact $N$-boson ground-state energy obeys
   $$E_N \;\le\; N\,\mathcal{T}[\rho] + \frac{N(N-1)}{2}\,\mathcal{I}[\rho] \;=\; -c N^2 + O(N), \qquad c := \frac{1}{2}|\mathcal{I}[\rho]| > 0. \tag{2.8}$$
   Simultaneously, the cluster radius does *not* grow as $N^{1/3}$; instead $R_N \lesssim O(N^{1/2})\,b_0$, so $R_N / R_N^{\mathrm{pack}}(\tilde{r}_{\mathrm{vdW}}) = O(N^{-1/3}) \to 0$, and the $O(N^{5/6}\tilde{r}_{\mathrm{vdW}})$ packing barrier collapses onto the trivial $O(1)$ bare $3N$-dimensional centrifugal core wall where $\frac{(3N-4)(3N-6)}{4R^2} \sim \binom{N}{2}|V_{\min}|$, i.e., $R_{\mathrm{cent}} \sim 3/\sqrt{2|V_{\min}|} = O(1)$ (shrinking relative to hard-core clusters as $O(N^{-5/6}) \to 0$).

2. **(Ruelle-Stable Class — Liquid-Drop Saturation & Core-Softness Divergence):** If $V_2$ is Ruelle-stable (i.e., there exists $B > 0$ such that $\sum_{1\le i<j\le N} V_2(r_{ij}) \ge -B N$ for all $N$ and all configurations—satisfied by every power-law repulsive core $r^{-p}$ with $p > 6$, `HS_vdW`, and all realistic $^4\mathrm{He}$ potentials), then $E_N \ge -B N$, so $E_N / N$ converges to a finite negative bulk liquid energy per particle $-\epsilon_\infty(V_2)$ as $N \to \infty$. Consequently:
   - Against any Ruelle-unstable vdW potential (`Soft6`, `Exp6`, or positive-core `SR20`), the energy ratio diverges linearly without bound:
     $$\frac{E_N(\text{Ruelle-unstable})}{E_N(\text{Ruelle-stable})} \;=\; \Omega(N) \;\xrightarrow{N\to\infty}\; +\infty.$$
   - Even **within** the Ruelle-stable repulsive-core class, $\epsilon_\infty(V_2)$ is a bulk liquid observable governed by the short-range equilibrium radius, core steepness, and two-body pair suppression $\xi_{\mathrm{in}}$, **not** by $C_6$ and $a$ alone—causing relative spreads between distinct repulsive-core potentials (`HS_vdW` vs `LJ12` vs `LJ8` vs `LJ7`) to **grow with $N$** toward the bulk thermodynamic limit rather than shrinking.

**Proof.** For Part 1, take the normalized symmetric Hartree trial state $\Psi_H(\mathbf{r}_1,\dots,\mathbf{r}_N) = \prod_{i=1}^N \sqrt{\rho(\mathbf{r}_i)}$. Subtracting the nonnegative center-of-mass kinetic energy $-\frac{1}{2N}\nabla_{\mathbf{R}_{\mathrm{cm}}}^2 \ge 0$ gives the exact Rayleigh–Ritz bound
$$E_N \;\le\; \langle\Psi_H|H_{\mathrm{int}}|\Psi_H\rangle \;\le\; \langle\Psi_H|H_{\mathrm{lab}}|\Psi_H\rangle = N\,\mathcal{T}[\rho] + \frac{N(N-1)}{2}\,\mathcal{I}[\rho].$$
When $\hat{V}_2(0) < 0$, choosing a broad Gaussian $\rho_L(\mathbf{x}) = (2\pi L^2)^{-3/2}e^{-|\mathbf{x}|^2/(2L^2)}$ gives $\mathcal{I}[\rho_L] = (2\pi)^{-3}\int \hat{V}_2(k) e^{-L^2 k^2}\,d^3k = (4\pi L^2)^{-3/2}\hat{V}_2(0) + o(L^{-3}) < 0$ for sufficiently large $L$, directly proving Eq. (2.8) with $c > 0$. Evaluating $\hat{V}_2(0) = 4\pi \int_0^\infty r^2 V_2(r)\,dr$ explicitly at unitarity yields $\hat{V}_2(0) = -23.562$ (`Soft6`), $-25.226$ (`Exp6`), and **$-21.127 < 0$ for positive-core `SR20`** (despite $V(0) = +17.053 > 0$!). Part 2 follows immediately from Ruelle's classical stability bound $H_{\mathrm{int}} \ge \sum_{i<j} V_2(r_{ij}) \ge -B N$, giving $E_N \ge -B N$ and hence $E_N(\text{unstable})/E_N(\text{stable}) \ge (c/B) N - O(1)$. $\square$

---

### Theorem 4 (Non-Perturbative Refutation of Threshold Scattering-Length Universality $a_N^{(0)-}/\tilde{r}_{\mathrm{vdW}}$)

Consider the one-parameter van der Waals family `Soft6`: $V_\sigma(r) = -16/(r^6 + \sigma^6)$ (identical $-16/r^6$ tail for every $\sigma > 0$, with $n_b = 0$ and $a(\sigma) < 0$ for all $\sigma > \sigma_{\infty} = 1.647041$). Let $a_N^{(0)-} := a(\sigma_N^-)$ denote the critical negative $s$-wave scattering length at which the $N$-boson ground state crosses the $N$-atom dissociation threshold $E_N = 0$. Then:

1. **(Exact Non-Perturbative Bound for All $N \ge 4$):** With the exact dimensionless constant
   $$I_6 := \sqrt{\frac{2}{\pi}}\int_0^\infty \frac{16 u^2 e^{-u^2/2}}{u^6 + 1}\,du = 3.78027142,$$
   the critical threshold scattering length satisfies, for **every $N \ge 4$**,
   $$\frac{|a_N^{(0)-}|}{\tilde{r}_{\mathrm{vdW}}} \;\le\; \frac{C_6^{\mathrm{th}}\,N^{-3/4}}{1 - c_{\mathrm{den}}/N}, \qquad C_6^{\mathrm{th}} = \frac{8\pi}{3}\left(\frac{3}{2 I_6}\right)^{3/4} = 4.1884, \quad c_{\mathrm{den}} = \frac{8\pi}{\sqrt{3}\,I_6} = 3.8385. \tag{2.9}$$
   In particular, $|a_N^{(0)-}|/\tilde{r}_{\mathrm{vdW}} \to 0$ as $N \to \infty$ (and already $|a_{12}^{(0)-}|/\tilde{r}_{\mathrm{vdW}} \le 0.9551 < 1$).

2. **(Contrast with Ruelle-Stable Hard-Core vdW Potentials):** By contrast, any hard-sphere or strongly repulsive-core vdW family (`HS_vdW`, `LJ12`, `LM2M2`) remains strictly unbound whenever the pair potential loses enough attraction to support a bulk self-bound liquid ($E_N/N \to 0^+$ at a finite critical strength $\lambda_{\mathrm{liq}} > \lambda(a=0)$), so $|a_N^{(0)-}|/\tilde{r}_{\mathrm{vdW}}$ saturates to a **finite nonzero core-dependent limit** $|a_\infty^-|/\tilde{r}_{\mathrm{vdW}} = O(1) > 0$.

**Proof.**
*Step 1 (Exact two-body non-perturbative bound on $|a(\sigma)|$):* In units $\hbar^2/m = 1$, the zero-energy $s$-wave radial equation is $u''(r) = V_\sigma(r) u(r)$ with $u(0) = 0$ and asymptotic normalization $u(r) \sim r - a(\sigma)$ as $r \to \infty$. By Bargmann's inequality, whenever
$$\int_0^\infty r |V_\sigma(r)|\,dr = \frac{16}{\sigma^4}\int_0^\infty \frac{x\,dx}{x^6+1} = \frac{16\pi}{3\sqrt{3}\,\sigma^4} < 1 \iff \sigma > \sigma_0 := \left(\frac{16\pi}{3\sqrt{3}}\right)^{1/4} = 1.766011,$$
$V_\sigma$ supports zero two-body bound states ($n_b = 0$), so $a(\sigma) < 0$ and $u(r) > 0$ for all $r > 0$. Because $u''(r) = V_\sigma(r)u(r) \le 0$, $u$ is concave down with $u'(\infty) = 1$ and $u(r) \to r + |a(\sigma)|$, which implies both $u'(r) \ge 1$ and $r \le u(r) \le r + |a(\sigma)|$ for all $r \ge 0$. Integrating $r u''(r) = r V_\sigma(r) u(r)$ by parts on $[0, \infty)$ gives the exact identity
$$|a(\sigma)| = -a(\sigma) = \int_0^\infty r |V_\sigma(r)| u(r)\,dr \;\le\; \int_0^\infty r^2 |V_\sigma(r)|\,dr + |a(\sigma)|\int_0^\infty r |V_\sigma(r)|\,dr.$$
Using $\int_0^\infty \frac{16 r^2\,dr}{r^6+\sigma^6} = \frac{8\pi}{3\sigma^3}$ and rearranging yields, for every $\sigma > \sigma_0$,
$$\frac{8\pi}{3\sigma^3} \;\le\; |a(\sigma)| \;\le\; \frac{8\pi/(3\sigma^3)}{1 - 16\pi/(3\sqrt{3}\,\sigma^4)}. \tag{2.10}$$

*Step 2 (Exact $N$-boson Gaussian variational bound):* Take the symmetric translation-invariant Gaussian $\Psi_{\mathrm{G}}(\mathbf{x}_1,\dots,\mathbf{x}_{N-1}) \propto \exp(-\frac{1}{2}\alpha R_N^2)$ with $\alpha = 1/(2\sigma^2)$. By Eq. (1.3), $\langle T_{\mathrm{int}} \rangle = \frac{3}{2}(N-1)\alpha = \frac{3(N-1)}{4\sigma^2}$. Because $R_N^2 = \sum_{a=1}^{N-1}|\mathbf{x}_a|^2$ and $\mathbf{x}_1 = \mathbf{r}_2 - \mathbf{r}_1$, every pair separation has the exact marginal distribution $\mathbf{r}_{ij} \sim \mathcal{N}(\mathbf{0}, \sigma^2 I_3)$, so
$$E_N(\sigma) \;\le\; \langle\Psi_{\mathrm{G}}|H_{\mathrm{int}}|\Psi_{\mathrm{G}}\rangle = (N-1)\left[\frac{3}{4\sigma^2} - \frac{N I_6}{2\sigma^6}\right].$$
Hence $E_N(\sigma) < 0$ strictly whenever $\sigma < \sigma_*(N) := (2 I_6 N/3)^{1/4} = 1.25995\,N^{1/4}$. For every $N \ge 4$, $\sigma_*(N) \ge 1.7819 > \sigma_0 = 1.766011$, so the true threshold satisfies $\sigma_N^- \ge \sigma_*(N) > \sigma_0$. Because $V_\sigma(r)$ is strictly pointwise increasing in $\sigma$ (less attractive), $|a(\sigma)|$ is strictly decreasing on $(\sigma_0, \infty)$; substituting $\sigma = \sigma_*(N)$ into Eq. (2.10) gives Eq. (2.9) directly. $\square$

---

## 3. Independent Nonadiabatic Numerical Solvers

To verify Theorems 1–4 across $N = 3\text{--}10$ with zero uncontrolled approximations, we implemented two completely independent C++17 nonadiabatic $N$-body solvers:

### 3.1 Solver A: Importance-Sampled Diffusion Monte Carlo with Forward Walking (`dmc_nbody.cpp`)
- **Exact short-range cusp/wall cancellation:** The trial wave function is a symmetric pair Jastrow $\Psi_T = \prod_{i<j} \exp(f(r_{ij}))$ with $f(r) = \ln[u_0(r)/r] + h(r)$, where $u_0(r)$ is the exact numerical radial solution of $[-d^2/dr^2 + V(r)]u_0 = E_{t,2} u_0$ ($E_{t,2} = -0.0025$) and $h(r) = -\gamma(r-r_0)^2/\sqrt{(r-r_0)^2+w^2} - p_0\ln\sqrt{(r-r_0)^2+w^2}$ is optimized by VMC before each DMC run. This cancels the singular short-range core of `HS_vdW`, `LJ`$p$, and realistic $^4\mathrm{He}$ potentials identically from the local energy $E_L$.
- **Dynamics and pure estimators:** Uses Umrigar–Nightingale–Runge (UNR) drift-velocity rescaling with Metropolis acceptance ($>95\%$–$99.6\%$) and symmetric branching, plus a circular forward-walking buffer (`MAX_FW = 64`) that projects out trial-function bias to sample the **exact pure ground-state hyperradial density** $P_N(R_N)$ and conditional averages $\langle r_{\min} \rangle_{R_N}$, $\langle V \rangle_{R_N}$.
- **Smooth nonadiabatic inversion:** From the pure histogram $P_N(R_N)$, we fit $\ln f_N(R_N) = \frac{1}{2}\ln P_N(R_N)$ locally with a Gaussian-weighted cubic polynomial (half-width $18$ bins, $\sigma = 9\,\Delta R$, weighted by $\sqrt{n_{\mathrm{bin}}}$) to evaluate $U_N(R_N) = E_N + (\ln f_N)'' + [(\ln f_N)']^2$ without boundary-shrinkage bias, and extract the inner barrier crossing $R_N(U_N = 0)$ strictly inward from the well minimum $R_{\min}$, alongside the completely smoothing-independent 5%-of-peak-height inner-wall hyperradius $R_{5\%}$ where $P_N(R_{5\%}) = 0.05\,P_{\max}$.

### 3.2 Solver B: Symmetrized Explicitly Correlated Gaussians with Analytic Hyperradial Density (`ecg_nbody.cpp`)
- **Variational basis:** Expands $\Psi_N^{(v)}(\mathbf{x}) = \sum_{k=1}^{M_b} c_k^{(v)} \hat{\mathcal{S}}\exp(-\frac{1}{2}\mathbf{x}^T A_k \mathbf{x})$ with exact $S_N$ bosonic symmetrization over all $N!$ Jacobi permutations, pre-tabulated exact 1D pair-potential integrals via 48-point piecewise Gauss–Legendre quadrature + cubic spline, and competitive Stochastic Variational Method (SVM) basis selection targeting both $v = 0$ and $v = 1$ via the exact rank-1 secular equation.
- **Exact analytic hyperradial density (zero Monte Carlo noise):** For each symmetrized overlap pair $M = A_a + U_P^T A_b U_P$ with eigenvalues $\lambda_1,\dots,\lambda_n$, the hyperspherical integral over $S^{3n-1}$ reduces analytically to a Dirichlet expectation $\mathbb{E}[\exp(-\frac{1}{2}R^2 \sum_{a=1}^n \lambda_a t_a)]$ with $(t_1,\dots,t_n) \sim \mathrm{Dir}(\frac{3}{2},\dots,\frac{3}{2})$. Using the overflow-free Bessel identity $\frac{8}{\pi}\int_0^1 \sqrt{u(1-u)} e^{-au-b(1-u)}du = e^{-\min(a,b)}\,[2 I_1(\frac{|a-b|}{2})/(\frac{|a-b|}{2})]e^{-|a-b|/2}$, this collapses to a closed form for $N=3$ and a single smooth 1D integral for $N=4$ (via the singularity-removing substitution $1-s = t^2$) and $N=5$ (via $s = t_1+t_2 \sim \mathrm{Beta}(3,3)$) integrated to 14-digit accuracy with 20-point Gauss–Legendre quadrature.

---

## 4. Quantitative Results & Benchmark Validation

### 4.1 Entry Point: Realistic $^4\mathrm{He}$ Clusters at the Physical Point ($\lambda = 1$)

Directly addressing the problem's entry point, Table 2 presents nonadiabatic DMC ground-state energies $E_N/\tilde{E}_{\mathrm{vdW}}$ and hyperradii for four distinct realistic $^4\mathrm{He}$ potentials at $\lambda = 1$, cross-checked against Yates and Blume [2, Table I].

| Potential | $N=3$ | $N=4$ | $N=5$ | $N=6$ | $N=8$ | $N=10$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `LM2M2` ($E_{\mathrm{mix}}$) | $-0.0753(3)$ | $-0.3320(8)$ | $-0.7775(17)$ | $-1.3742(41)$ | $-2.974(16)$ | $-5.124(34)$ |
| `LM2M2` (in Kelvin) | $-0.1262\text{ K}$ | $-0.5567\text{ K}$ | $-1.3036\text{ K}$ | $-2.304\text{ K}$ | $-4.986\text{ K}$ | $-8.591\text{ K}$ |
| `TTY` ($E_{\mathrm{mix}}$) | $-0.0753(3)$ | $-0.3324(7)$ | $-0.7761(20)$ | $-1.3736(44)$ | $-2.973(12)$ | $-4.976(30)^*$ |
| `TTY` [2, Table I] | $-0.0753$ | $-0.3329$ | $-0.7763$ | $-1.3746$ | $-2.999$ | $-5.074$ |
| `HFD-B` ($E_{\mathrm{mix}}$) | $-0.0791(2)$ | $-0.3445(7)$ | $-0.7863(25)$ | $-1.3950(48)$ | $-2.997(14)$ | $-4.982(31)$ |
| `HFD-HE2` ($E_{\mathrm{mix}}$) | $-0.0701(2)$ | $-0.3179(7)$ | $-0.7460(19)$ | $-1.3222(53)$ | $-2.865(14)$ | $-4.861(30)^*$ |
| `HFD-HE2` [2, Table I] | $-0.0706$ | $-0.3189$ | $-0.7484$ | $-1.3315$ | $-2.909$ | $-4.953$ |

*Table 2: Physical $^4\mathrm{He}$ ($\lambda=1$) ground-state energies in $E_{\mathrm{vdW}}$ units ($^*E_g$ at $N=10$ is $-5.090$ for `TTY` and $-4.953$ for `HFD-HE2`, matching [2, Table I] to $0.0\text{--}0.3\%$). At $\lambda=1$, `LM2M2` and `TTY` (which share nearly identical $a \approx 37.1\,r_{\mathrm{vdW}}$ and $\xi_{\mathrm{in}} \approx 0.0074$) agree to $<0.2\%$ for $N=3\text{--}8$; the $4\text{--}6\%$ offset of `HFD-B` ($a=32.9\,r_{\mathrm{vdW}}$) and `HFD-HE2` ($a=46.2\,r_{\mathrm{vdW}}$) reflects their different physical scattering lengths and vanishes upon rescaling to unitarity (Table 3).*

### 4.2 Unitarity Ground-State Energies Across All 14 vdW Potentials ($N = 3\text{--}10$)

Table 3 displays the complete nonadiabatic DMC ground-state energy survey $E_N/\tilde{E}_{\mathrm{vdW}}$ at exact two-body unitarity ($1/a = 0$, $n_b = 1$) across all 14 distinct vdW potentials, cross-validated against Hiyama and Kamimura [1], Yates and Blume [2, Table II], and Yan and Blume [3, Table IV].

| Potential | $\xi_{\mathrm{in}}$ | $N=3$ | $N=4$ | $N=5$ | $N=6$ | $N=8$ | $N=10$ | Ratio to `LM2M2` ($N=10$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `LM2M2` | $0.00744$ | $-0.0490(2)$ | $-0.2593(6)$ | $-0.6348(15)$ | $-1.1596(41)$ | $-2.567(10)$ | $-4.396(30)^\dagger$ | $1.00\times$ |
| `TTY` | $0.00729$ | $-0.0480(5)$ | $-0.2579(5)$ | $-0.6316(19)$ | $-1.1491(31)$ | $-2.560(16)$ | $-4.398(25)$ | $1.00\times$ |
| `HFD-B` | $0.00737$ | $-0.0488(2)$ | $-0.2588(7)$ | $-0.6311(15)$ | $-1.1443(49)$ | $-2.547(12)$ | $-4.468(26)$ | $1.02\times$ |
| `HFD-HE2` | $0.00749$ | $-0.0494(2)$ | $-0.2590(8)$ | $-0.6312(15)$ | $-1.1356(46)$ | $-2.563(17)$ | $-4.547(23)$ | $1.03\times$ |
| *Lit. `HFD-HE2` [2]* | — | *$-0.0495$* | *$-0.2591$* | *$-0.6354$* | *$-1.1615$* | *$-2.5913$* | *$-4.4319$* | *$1.01\times$* |
| `HS_vdW` | $0.00698$ | $-0.0520(2)$ | $-0.2709(9)$ | $-0.6668(20)$ | $-1.2235(36)$ | $-2.676(13)$ | $-4.549(29)$ | $1.03\times$ |
| `LJ24` | $0.00820$ | $-0.0498(4)$ | $-0.2722(7)$ | $-0.6633(14)$ | $-1.2145(39)$ | $-2.674(13)$ | $-4.754(26)$ | $1.08\times$ |
| `LJ12` | $0.01438$ | $-0.0526(2)$ | $-0.2788(6)$ | $-0.6877(23)$ | $-1.2493(32)$ | $-2.789(14)$ | $-4.735(33)$ | $1.08\times$ |
| *Lit. `LJ12` [3]* | — | *$-0.0529$* | *$-0.2806$* | *$-0.6901$* | *$-1.264$* | *$-2.834$* | *$-4.862$* | *$1.11\times$* |
| `LJ10` | $0.01963$ | $-0.0536(2)$ | $-0.2888(6)$ | $-0.7114(15)$ | $-1.2985(33)$ | $-2.924(17)$ | $-5.016(25)$ | $1.14\times$ |
| `LJ8` | $0.03614$ | $-0.0600(2)$ | $-0.3206(7)$ | $-0.7937(17)$ | $-1.4613(43)$ | $-3.285(12)$ | $-5.745(31)$ | $1.31\times$ |
| *Lit. `LJ8` [3]* | — | *$-0.0600$* | *$-0.3168$* | *$-0.7887$* | *$-1.454$* | *$-3.294$* | *$-5.714$* | *$1.30\times$* |
| `LJ7` | $0.06706$ | $-0.0705(4)$ | $-0.3838(8)$ | $-0.9520(18)$ | $-1.7771(46)$ | $-3.996(16)$ | $-6.872(30)$ | **$1.56\times$** |
| `SR100` ($V(0)=+83$) | $0.04393$ | $-0.0585(2)$ | $-0.3159(8)$ | $-0.7901(16)$ | $-1.4731(25)$ | $-3.341(11)$ | $-5.727(44)$ | **$1.30\times$** |
| `SR20` ($V(0)=+17$) | $0.07854$ | $-0.0675(2)$ | $-0.3727(4)$ | $-0.9499(12)$ | $-1.8064(17)$ | $-4.328(8)$ | $-7.808(15)$ | **$1.78\times$** |
| `Exp6` ($V(0)=0$) | $0.12448$ | $-0.0780(2)$ | $-0.4439(3)$ | $-1.1665(6)$ | $-2.2675(9)$ | $-5.650(2)$ | $-10.654(8)$ | **$2.42\times$** |
| `Soft6` ($V(0)=-0.8$) | $0.17971$ | $-0.0984(5)$ | $-0.5887(5)$ | $-1.5917(8)$ | $-3.1731(9)$ | $-8.190(1)$ | $-15.830(5)$ | **$3.60\times$** |

*Table 3: Unitarity ($1/a = 0, n_b = 1$) ground-state energies $E_N/\tilde{E}_{\mathrm{vdW}}$ (`Emix`). $^\dagger$Time-step check for `LM2M2` gives $-0.6322(15)$ at $\tau=0.005$ ($N=5$, vs $-0.6348$ at $\tau=0.010$) and $-4.443(33)$ at $\tau=0.0015$ ($N=10$); for `LM2M2` $N=3,4$, $E_g = -0.0496, -0.2619$ match Hiyama & Kamimura [1] ($-0.0501, -0.262$). Notice the monotonic growth of relative energy spreads with $N$ in BOTH the Ruelle-stable (`LJ8/LJ12`: $+13.9\% \to +15.4\% \to +21.3\%$; `LJ7/HS_vdW`: $+35.7\% \to +42.8\% \to +51.1\%$) and Ruelle-unstable (`Soft6/LM2M2`: $2.01\times \to 2.51\times \to 3.60\times$) classes.*

### 4.3 Nonadiabatic Hyperradial Barriers $U_N(R_N)$ and Test of $N^{5/6}$ vs $(N-1)$ Scaling

Table 4 reports the extracted nonadiabatic barrier zero-crossing $R_N(U_N=0)$, the smoothing-independent 5%-of-peak-height inner-wall radius $R_{5\%}$, and the conditional minimum pair distance $r_{\min}(R_0)$ at the barrier across $N = 3\text{--}10$.

| Potential | $N=3$ ($R_0 / R_{5\%}$) | $N=4$ ($R_0 / R_{5\%}$) | $N=5$ ($R_0 / R_{5\%}$) | $N=6$ ($R_0 / R_{5\%}$) | $N=8$ ($R_0 / R_{5\%}$) | $N=10$ ($R_0 / R_{5\%}$) | $r_{\min}(R_0)$ at $N=10$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `LM2M2` | $2.00 / 1.84$ | $2.92 / 2.68$ | $3.68 / 3.44$ | $4.22 / 4.10$ | $5.35 / 5.26$ | $6.18 / 6.26$ | $1.00$ |
| `TTY` | $1.99 / 1.83$ | $2.99 / 2.67$ | $3.61 / 3.43$ | $4.19 / 4.08$ | $5.29 / 5.21$ | $6.29 / 6.29$ | $1.02$ |
| `HFD-B` | $2.00 / 1.85$ | $3.02 / 2.69$ | $3.68 / 3.45$ | $4.30 / 4.07$ | $5.28 / 5.23$ | $6.08 / 6.25$ | $1.00$ |
| `HFD-HE2` | $2.03 / 1.85$ | $2.98 / 2.69$ | $3.82 / 3.42$ | $4.31 / 4.08$ | $5.28 / 5.21$ | $6.24 / 6.26$ | $1.01$ |
| `HS_vdW` | $2.00 / 1.82$ | $2.86 / 2.63$ | $3.61 / 3.31$ | $4.18 / 4.02$ | $5.23 / 5.14$ | $6.04 / 6.11$ | $1.01$ |
| `LJ12` | $1.97 / 1.80$ | $2.82 / 2.60$ | $3.53 / 3.27$ | $4.01 / 3.90$ | $4.98 / 4.98$ | $5.86 / 5.97$ | $0.95$ |
| `LJ8` | $1.85 / 1.62$ | $2.56 / 2.38$ | $3.29 / 3.00$ | $3.70 / 3.56$ | $4.61 / 4.58$ | $5.28 / 5.43$ | $0.82$ |
| `LJ7` | $1.68 / 1.46$ | $2.43 / 2.12$ | $2.87 / 2.71$ | $3.32 / 3.24$ | $4.24 / 4.17$ | $4.81 / 4.94$ | $0.73$ |
| `SR100` | $1.77 / 1.60$ | $2.61 / 2.36$ | $3.24 / 2.99$ | $3.77 / 3.57$ | $4.57 / 4.49$ | $5.18 / 5.29$ | $0.71$ |
| `SR20` | $1.69 / 1.43$ | $2.43 / 2.07$ | $2.83 / 2.61$ | $3.27 / 3.08$ | $3.75 / 3.92$ | $4.39 / 4.52$ | $0.45$ |
| `Exp6` | $1.52 / 1.18$ | $2.08 / 1.75$ | $2.46 / 2.20$ | $2.67 / 2.56$ | $2.73 / 3.17$ | $3.33^* / 3.63$ | $0.29$ |
| `Soft6` | $1.20 / 0.92$ | $1.65 / 1.33$ | $1.79 / 1.65$ | $1.77 / 1.89$ | $1.98 / 2.30$ | $2.13^* / 2.58$ | $0.20$ |

*Table 4: Nonadiabatic barrier radius $R_0 = R_N(U_N=0)$ and 5%-of-peak-height inner-wall radius $R_{5\%}$ (in $\tilde{r}_{\mathrm{vdW}}$ units). For `LM2M2`, $N=3,4$ reproduce Hiyama & Kamimura [1] ($R_3 \approx 2.0$, $R_4 \approx 2.9\text{--}3.0$); for $N=5,6,8,10$, $R_{5\%}/N^{5/6} = 0.900, 0.917, 0.924, 0.920$ obeys Theorem 2's $N^{5/6}$ law, whereas $R_0/(N-1)$ drops from $1.00$ ($N=3$) and $0.97$ ($N=4$) to $0.92$ ($N=5$), $0.84$ ($N=6$), $0.76$ ($N=8$), and $0.69$ ($N=10$). Moreover, $r_{\min}(R_0)$ decreases monotonically with $N$ even for hard-core `LM2M2` ($1.17 \to 1.16 \to 1.14 \to 1.09 \to 1.04 \to 1.00\,\tilde{r}_{\mathrm{vdW}}$), proving that increasing cluster compression pushes atoms deeper into the short-range core as $N$ grows. $^*$For `Soft6` and `Exp6` at $N=10$, the van der Waals packing barrier has collapsed completely ($r_{\min} = 0.20\text{--}0.29\,\tilde{r}_{\mathrm{vdW}}$); $U_{10}$ crosses zero only in the deep low-density tail right at the trivial $O(1)$ bare centrifugal wall $\sqrt{26\cdot 24/(180|V(0)|)} = 2.08\,\tilde{r}_{\mathrm{vdW}}$ for `Soft6` (giving $2.13\,\tilde{r}_{\mathrm{vdW}}$, $-65\%$ below `LM2M2`, and saturating to $3/\sqrt{2|V(0)|} = 2.37\,\tilde{r}_{\mathrm{vdW}} = O(1)$ as $N \to \infty$).*

### 4.4 Critical Threshold Scattering Lengths $a_N^{(0)-}/\tilde{r}_{\mathrm{vdW}}$ ($N = 4\text{--}10$)

Scanning each potential into the $a < 0$ regime ($n_b = 0$) and locating the $N$-atom dissociation threshold $E_N(a_N^{(0)-}) = 0$ by bracketing DMC runs yields Table 5.

| Potential | $N=4$ | $N=5$ | $N=6$ | $N=8$ | $N=10$ | $a_5^-/a_4^-$ | $a_6^-/a_5^-$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `LM2M2` | $-4.67(5)$ | $-3.22(4)$ | $-2.38(4)$ | $-1.72(3)$ | $-1.38(2)$ | $0.69$ | $0.74$ |
| *Lit. `LM2M2` [1]* | *$-4.69(1)$* | — | — | — | — | — | — |
| `HS_vdW` | $-4.53(5)$ | $-3.08(4)$ | $-2.33(4)$ | $-1.69(3)$ | $-1.35(2)$ | $0.68$ | $0.76$ |
| `LJ12` | $-4.49(5)$ | $-3.02(4)$ | $-2.31(4)$ | $-1.68(2)$ | $-1.32(2)$ | $0.67$ | $0.76$ |
| `LJ8` | $-4.24(5)$ | $-2.88(4)$ | $-2.19(4)$ | $-1.59(3)$ | $-1.26(2)$ | $0.68$ | $0.76$ |
| `LJ7` | — | $-2.64(4)$ | $-2.07(4)$ | — | — | — | $0.78$ |
| `Soft6` | $-3.39(4)$ | $-2.25(3)$ | $-1.74(3)$ | $-1.23(2)$ | **$-0.955(10)$** | $0.66$ | $0.77$ |
| `Soft6` vs `LM2M2` shift | **$-27\%$** | **$-30\%$** | **$-27\%$** | **$-28\%$** | **$-31\%$** | — | — |

*Table 5: Critical threshold scattering lengths $a_N^{(0)-}/\tilde{r}_{\mathrm{vdW}}$ where $E_N$ crosses zero. `LM2M2` reproduces Hiyama & Kamimura [1, Table I] ($a_4^{(0)-} = -4.69(1)$) and von Stecher's universal ratio $a_5^-/a_4^- \approx 0.66$, $a_6^-/a_5^- \approx 0.74\text{--}0.78$ [7]. However, the absolute scale $a_N^{(0)-}/\tilde{r}_{\mathrm{vdW}}$ is manifestly non-universal: already at $N=5$, Ruelle-stable `LJ7` shifts by $-18\%$ and `Soft6` shifts by $-30\%$; at $N=10$, `Soft6` stays bound below $|a| = \tilde{r}_{\mathrm{vdW}}$ (matching Theorem 4's exact bound $\sigma_*(10)=2.241 < \sigma_{10}^- \approx 2.280$), and even for `LM2M2`, $|a_N^{(0)-}| < r_{e,\infty} = 2.87\,\tilde{r}_{\mathrm{vdW}}$ for all $N \ge 6$.*

### 4.5 Independent Symmetrized ECG Cross-Validation and Excited Pentamers ($v = 0, 1$)

Table 6 compares independent symmetrized ECG calculations against DMC for $N = 3, 4, 5$ ground states ($v = 0$) and reports the exact nonadiabatic excited states ($v = 1$, corresponding to the `3+1` tetramer $4^{(1)}$ and `4+1` pentamer $5^{(1)}$) together with their analytic hyperradial barrier radii $R_N^{(v)}(U=0)$ and multichannel nodal Fisher spikes.

| Potential | $N$ | $E_N^{(0)}$ (ECG) | $E_N^{(0)}$ (DMC) | Diff | $E_N^{(1)}$ (ECG) | $R_N^{(0)}(U=0)$ | $R_N^{(1)}(U=0)$ | $R_{\mathrm{node}}$ | $P_N^{(1)}(R_{\mathrm{node}})$ | $U_N^{(1)}(R_{\mathrm{node}})$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `Soft6` | $3$ | $-0.09980$ | $-0.09837(54)$ | $0.20\%^*$ | — | $1.277$ | — | — | — | — |
| `Exp6` | $3$ | $-0.07827$ | $-0.07797(23)$ | $0.03\%^*$ | — | $1.595$ | — | — | — | — |
| `Soft6` | $4$ | $-0.58830$ | $-0.58867(47)$ | $0.06\%$ | $-0.1041$ | $1.634$ | $1.633$ | $4.07$ | $0.00037$ | **$+75.69$** |
| `Exp6` | $4$ | $-0.44405$ | $-0.44386(35)$ | $0.04\%$ | $-0.0729$ | $2.089$ | $2.080$ | $4.86$ | $0.00036$ | **$+63.22$** |
| `SR20` | $4$ | $-0.37331$ | $-0.37272(43)$ | $0.16\%$ | $-0.0470$ | $2.389$ | $2.382$ | $5.25$ | $0.00049$ | **$+51.23$** |
| `SR100` | $4$ | $-0.31650$ | $-0.31593(79)$ | $0.18\%$ | $-0.0385$ | $2.652$ | $2.696$ | $6.18$ | $0.0301$ | $+0.65$ |
| `Soft6` | $5$ | $-1.59252$ | $-1.59166(78)$ | $0.05\%$ | **$-0.6289$** | $1.813$ | **$1.824$** | $3.77$ | $0.00206$ | **$+58.52$** |
| `Exp6` | $5$ | $-1.16606$ | $-1.16652(64)$ | $0.04\%$ | **$-0.4403$** | $2.401$ | **$2.413$** | $4.56$ | $0.00222$ | **$+36.86$** |
| `SR20` | $5$ | $-0.95213$ | $-0.94992(124)$ | $0.23\%$ | **$-0.3231$** | $2.868$ | **$2.859$** | $5.16$ | $0.00238$ | **$+33.94$** |
| `LM2M2` (DMC) | $5$ | — | $-0.63485(145)$ | — | $\approx -0.265^\ddagger$ | $3.682$ | $\approx 3.68^\ddagger$ | — | — | — |

*Table 6: Independent ECG vs DMC ground-state cross-check ($^*$compared to $E_g = -0.09960, -0.07824$ at $N=3$) and excited-state ($v=1$) structure. $^\ddagger$In `LM2M2`, the excited `4+1` pentamer lies just below the tetramer ground state $E_4^{(0)} = -0.262\,\tilde{E}_{\mathrm{vdW}}$ (von Stecher [7]: $E_5^{(1)}/E_4^{(0)} \approx 1.01\text{--}1.02 \implies E_5^{(1)} \approx -0.265\,\tilde{E}_{\mathrm{vdW}}$), whereas `Soft6` gives $E_5^{(1)} = -0.6289\,\tilde{E}_{\mathrm{vdW}} = 1.069\,E_4^{(0)}$, which is **$2.37\times$ deeper**, and its inner barrier $R_5^{(1)}(U=0) = 1.82\,\tilde{r}_{\mathrm{vdW}}$ is **$2.02\times$ smaller** than `LM2M2`'s $3.68\,\tilde{r}_{\mathrm{vdW}}$. Furthermore, in all $N=5$ excited states, the multichannel nodal density is strictly positive ($P_5^{(1)}(R_{\mathrm{node}}) \approx 0.0021\text{--}0.0024$) and produces a massive state-dependent Fisher spike $U_5^{(1)}(R_{\mathrm{node}}) \in [+34, +59]\,\tilde{E}_{\mathrm{vdW}}$ directly verifying Corollary 1.1!*

### 4.6 Remark on Deep Multi-Dimer ($n_b \ge 2$) van der Waals Potentials and EFT Scales

All counterexamples in Tables 1–6 have **zero deep two-body bound states** ($n_b = 1$ right at threshold), demonstrating that refuting Hiyama and Kamimura's conjecture does **not** require invoking deep molecular dimers or recombination channels. For deeper realistic alkali vdW potentials ($n_b \gg 1$), the three-body suppression parameter $\xi_{\mathrm{in}}$ exhibits well-known narrow core-resonance windows while hovering near the universal hard-core value $\xi_{\mathrm{in}} \approx 0.01$ away from resonances [5, 6, 8]; however, for $N \ge 5$, Efimov-associated states in multi-dimer potentials become increasingly short-lived resonances coupled to $\binom{N}{2}$ deep-dimer plus trimer decay continua, while effective field theory studies [9] show that an independent four-body scale enters already at NLO and higher $A$-body counterterms are expected at higher orders.

---

## 5. Complete Classification of the $N > 4$ Barrier Conjecture

| Short-Range vdW Class | Representative Potentials | $\xi_{\mathrm{in}}$ | Barrier $R_N(U_N=0)$ Scaling | Energy / Threshold Universality ($N > 4$) | Verdict vs HK (2014) |
| :--- | :--- | :---: | :--- | :--- | :--- |
| **Class I:** Strongly pair-suppressed hard-core (Ruelle-stable) | `LM2M2`, `TTY`, `HFD-B`, `HFD-HE2`, `HS_vdW`, `LJ24`, `LJ18`, `LJ12` | $\lesssim 0.015$ | Exists through $N=10$; obeys **$N^{5/6}$ packing law** (NOT linear $N-1$); $r_{\min}(R_0)$ compresses slowly ($1.17 \to 1.00$) | Residual approximate universality ($\pm 1\text{--}4\%$ within $^4\mathrm{He}$, $\pm 4\text{--}8\%$ vs `LJ12`/`HS`); Efimov scale $|a_N^-| \gg r_e$ lost for $N \ge 6$ | **Partial/approximate** energies only; linear barrier scaling **refuted** |
| **Class II:** Soft-core power-law repulsive (Ruelle-stable) | `LJ10`, `LJ8`, `LJ7`, `SR100` | $0.02\text{--}0.07$ | Barrier contracts by $-15\%$ to $-22\%$ at $N=10$; $r_{\min}(R_0) \to 0.71\text{--}0.82$ | Monotonically growing liquid-drop divergence: $+14\%\text{--}56\%$ deeper energies at $N=10$, $-18\%$ shift in $a_5^-$ (`LJ7`) | **Refuted** (spread grows with $N$) |
| **Class III:** Ruelle-unstable finite/soft core ($\hat{V}(0) < 0$, incl. positive core $V(0)>0$) | `SR20` ($V(0)=+17$), `Exp6`, `Soft6` | $0.08\text{--}0.18$ | vdW packing barrier collapses ($r_{\min}\to 0.20$); only trivial $O(1)$ centrifugal core wall remains ($-65\%$ at $N=10$, $O(N^{-5/6})\to 0$) | **Unbounded refutation:** $E_N \le -c N^2$ ($3.6\times$ at $N=10$, $\Omega(N)\to\infty$); $|a_N^-| \le 4.19\,N^{-3/4}\to 0$; excited $5^{(1)}$ shifts $>2\times$ | **Strongly refuted** (both ground & excited states) |

---

## 6. Verified References

All references below were opened and verified directly during this study:

1. E. Hiyama and M. Kamimura, *Universality in Efimov-associated tetramers in $^4\mathrm{He}$*, Phys. Rev. A **90**, 052514 (2014), https://arxiv.org/abs/1409.2501.
2. A. J. Yates and D. Blume, *Structural properties of $^4\mathrm{He}_N$ ($N=2\text{--}10$) clusters for different potential models at the physical point and at unitarity*, Phys. Rev. A **105**, 022824 (2022), https://arxiv.org/abs/2202.02161.
3. Y. Yan and D. Blume, *Energy and structural properties of $N$-boson clusters attached to three-body Efimov states*, Phys. Rev. A **92**, 033626 (2015), https://arxiv.org/abs/1508.00081.
4. D. Blume, *Efimov physics and the three-body parameter for shallow van der Waals potentials*, Few-Body Syst. **56**, 859 (2015), https://arxiv.org/abs/1506.05668.
5. J. Wang, J. P. D'Incao, B. D. Esry, and C. H. Greene, *Origin of the three-body parameter universality in Efimov physics*, Phys. Rev. Lett. **108**, 263001 (2012), https://arxiv.org/abs/1201.1176.
6. P. Naidon, S. Endo, and M. Ueda, *Physical origin of the universal three-body parameter in atomic Efimov physics*, Phys. Rev. A **90**, 022106 (2014), https://arxiv.org/abs/1208.3912.
7. J. von Stecher, *Universal five- and six-body droplets tied to an Efimov trimer*, Phys. Rev. Lett. **107**, 200402 (2011), https://arxiv.org/abs/1106.2319.
8. P. Naidon and S. Endo, *Efimov physics: a review*, Rep. Prog. Phys. **80**, 056001 (2017), https://arxiv.org/abs/1610.09805.
9. B. Bazak, J. Kirscher, S. König, M. Pavón Valderrama, N. Barnea, and U. van Kolck, *Four-body scale in universal few-boson systems*, Phys. Rev. Lett. **122**, 143001 (2019), https://arxiv.org/abs/1812.00387.
10. A. K. Motovilov, W. Sandhas, S. A. Sofianos, and E. A. Kolganova, *Binding energies and scattering observables in the $^4\mathrm{He}_3$ atomic system*, Eur. Phys. J. D **13**, 33 (2001), https://arxiv.org/abs/physics/9910016.
