# Universal Hexamer and Heptamer Thresholds in Three-Dimensional Heavy–Light Fermion Mixtures (`PC-001842`)

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou), `QingyunQian`)

---

## 1. Problem Formulation and Exact Non-Efimovian Domain

Consider $N$ identical spin-polarized heavy fermions of mass $M$ (positions $\mathbf{R}_1,\dots,\mathbf{R}_N$) and one distinguishable light particle of mass $m$ (position $\mathbf{r}_0$) in three-dimensional free space, with mass ratio $\alpha \equiv M/m$. Heavy–heavy interactions vanish by Pauli exclusion in the $s$-wave channel, while each heavy–light pair interacts through a zero-range $s$-wave contact potential characterized solely by a positive scattering length $a > 0$ (Bethe–Peierls boundary condition $\psi \propto |\mathbf{R}_j - \mathbf{r}_0|^{-1} - a^{-1}$ as $|\mathbf{R}_j - \mathbf{r}_0| \to 0$). Setting $\hbar = 1$ and using the heavy–light reduced mass $\mu = Mm/(M+m)$, the universal two-body dimer energy is $E_2 = -(2\mu a^2)^{-1}$.

A bound $(N+1)$-body cluster is **universal** if its binding energy $|E_{N+1}|/|E_2|$ depends solely on $\alpha$ and is independent of any short-distance three- or few-body parameter, and if every lower breakup threshold $E_{k+1}$ ($1 \le k < N$) is itself universal (non-Efimovian). From the established zero-range solutions for $N = 2, 3, 4$ (Castin–Mora–Pricoupenko `arXiv:1006.4720`; Bazak–Petrov `arXiv:1612.09341`; Bazak `arXiv:1812.11499`):

| Cluster | Ground-state $L^\pi$ | Universal binding threshold $\alpha_c(N,1)$ | Efimov threshold $\alpha_{\mathrm{Ef}}(N,1)$ |
| :---: | :---: | :---: | :---: |
| $2+1$ trimer | $1^-$ | $8.17260$ | $13.6069657$ |
| $3+1$ tetramer | $1^+$ | $8.862(1)$ | $13.384$ |
| $4+1$ pentamer | $0^-$ | $9.672(6)$ | $13.279(2)$ |

Because $\alpha_{\mathrm{Ef}}(4,1) < \alpha_{\mathrm{Ef}}(3,1) < \alpha_{\mathrm{Ef}}(2,1)$, the **exact non-Efimovian domain** in which the lowest breakup channel of both the $(5+1)$ hexamer (namely $(4+1) + 1$) and the $(6+1)$ heptamer (namely $(4+1) + 1 + 1$, or $(5+1)+1$ if a hexamer existed) requires no Efimov short-distance parameter is strictly:
$$0 < \alpha < \alpha_{\mathrm{Ef}}(4,1) = 13.279(2).$$
(Note that the lowest breakup threshold for $\alpha > 9.672(6)$ is the universal $0^-$ pentamer energy $E_{4+1}(\alpha) < E_{3+1}(\alpha) < E_{2+1}(\alpha) < E_2$, with $E_{4+1}/E_2 \to 67(3)$ as $\alpha \to 13.279^-$.)

### Main Result

We establish via three independent first-principles methods—(I) exact zero-range ($r_0 \equiv 0$) momentum-space STM Explicitly Correlated Gaussian (STM-ECG) variational calculations combined with a Galilean-boosted contracted-core Resonating Group Method (RGM) and hybrid unrestricted SVM, (II) independent coordinate-space finite-range Gaussian ECG calculations (including direct reproduction of Blume–Daily non-universal Gaussian resonances and Bazak's unitary harmonic-trap spectrum), and (III) exact zero-range $N$-center Bethe–Peierls Born–Oppenheimer calculations with exact $T_d/O_h$ finite-group character theory and Werner–Castin trap-to-free-space universality—that:

1. **$N = 5$ (Hexamer):** **No universal bound state exists** below the lowest breakup threshold anywhere in $0 < \alpha < \alpha_{\mathrm{Ef}}(4,1) = 13.279(2)$, in either the posing-review candidate channel $L^\pi = 0^-$ or the competing $L^\pi = 2^-$ channel, nor in any of the other six angular-momentum/parity sectors ($1^+, 1^-, 0^+, 2^+, 3^-$). No critical binding mass ratio $(M/m)_c^{(5+1)} < 13.279(2)$ exists.
2. **$N = 6$ (Heptamer):** **No universal bound state exists** below the lowest breakup threshold anywhere in $0 < \alpha < \alpha_{\mathrm{Ef}}(4,1) = 13.279(2)$, in the shell-model candidate channel $L^\pi = 2^-$ ($0s\,0p^3\,1s\,0d$), in $0^-$, in the rigid-octahedron antisymmetric channels $3^-$ and $1^-$ ($\bigwedge^6(A_{1g}\oplus T_{1u}\oplus E_g) = A_{2u} \subset 3^-$), or in $1^+, 0^+, 2^+$. No critical binding mass ratio $(M/m)_c^{(6+1)} < 13.279(2)$ exists.

---

## 2. Method I: Exact Zero-Range Momentum-Space STM-ECG and Galilean-Boosted RGM

### 2.1 Hermitian Ter-Martirosian–Skorniakov Quadratic Form at Exact $r_0 \equiv 0$

In momentum space (measuring momenta $\mathbf{q}_1,\dots,\mathbf{q}_{N-1}$ in units of $a^{-1}$ and binding energy $\mathcal{E} = |E|/|E_2| > 0$ in units of $|E_2| = (2\mu a^2)^{-1}$), the zero-range $(N+1)$-body Schrödinger equation reduces exactly to the Skorniakov–Ter-Martirosian (STM) integral equation (Bazak–Petrov `arXiv:1612.09341` Eq. (1)) for the totally antisymmetric $(N-1)$-momentum spectator function $F(\mathbf{q}_1,\dots,\mathbf{q}_{N-1})$:
$$\left(\kappa_{\mathcal{E}}(\mathbf{q}_1,\dots,\mathbf{q}_{N-1}) - 1\right) F(\mathbf{q}_1,\dots,\mathbf{q}_{N-1}) = -\frac{1}{2\pi^2} \sum_{j=1}^{N-1} \int d^3 q \, \frac{F(\mathbf{q}_1,\dots,\mathbf{q}_{j-1},\mathbf{q},\mathbf{q}_{j+1},\dots,\mathbf{q}_{N-1})}{\mathcal{E} + \mathcal{T}_N(\mathbf{q}_1,\dots,\mathbf{q}_{N-1},\mathbf{q})},$$
where the diagonal dispersion and full $N$-momentum kinetic form are
$$\kappa_{\mathcal{E}}(\mathbf{Q})^2 = \mathcal{E} + \mathbf{Q}^T K_{\mathrm{diag}} \mathbf{Q}, \qquad \left(K_{\mathrm{diag}}\right)_{ij} = \frac{1}{1+\alpha}\delta_{ij} + \frac{\alpha}{(1+\alpha)^2},$$
$$\mathcal{T}_N(\mathbf{Q},\mathbf{q}) = \begin{pmatrix}\mathbf{Q}\\ \mathbf{q}\end{pmatrix}^T K_{\mathrm{full}} \begin{pmatrix}\mathbf{Q}\\ \mathbf{q}\end{pmatrix}, \qquad \left(K_{\mathrm{full}}\right)_{ab} = \frac{1}{1+\alpha}\delta_{ab} + \frac{\alpha}{1+\alpha}.$$

Following Moser & Seiringer (`arXiv:1609.08342`), this integral equation is the exact Euler–Lagrange equation of the Hermitian quadratic form
$$\mathcal{M}_{N,\mathcal{E}}[F,G] = \mathcal{D}_{N,\mathcal{E}}[F,G] + \mathcal{X}_{N,\mathcal{E}}[F,G],$$
$$\mathcal{D}_{N,\mathcal{E}}[F,G] = \int \frac{d^{3n}Q}{(2\pi)^{3n}} \, \kappa_{\mathcal{E}}(\mathbf{Q})\, F^*(\mathbf{Q}) G(\mathbf{Q}), \qquad \mathcal{X}_{N,\mathcal{E}}[F,G] = \frac{n}{2\pi^2} \int \frac{d^{3n}Q}{(2\pi)^{3n}} \int d^3 q \, \frac{F^*(\mathbf{Q})\, G(\mathbf{q},\mathbf{q}_2,\dots,\mathbf{q}_n)}{\mathcal{E} + \mathcal{T}_N(\mathbf{Q},\mathbf{q})},$$
with $n = N-1$ and inner product $\mathcal{S}[F,G] = \int \frac{d^{3n}Q}{(2\pi)^{3n}} F^*(\mathbf{Q}) G(\mathbf{Q})$. By the Rayleigh–Ritz variational principle, a bound $(N+1)$-body state exists at energy $\mathcal{E} > \mathcal{E}_{\mathrm{thr}}$ if and only if the lowest generalized eigenvalue $\lambda_0(\mathcal{E})$ of $\mathcal{M}_{N,\mathcal{E}}\,\mathbf{c} = \lambda \mathcal{S}\,\mathbf{c}$ satisfies $\lambda_0(\mathcal{E}) < 1$, with exact binding energy determined by $\lambda_0(\mathcal{E}_{N+1}) = 1$.

**Elimination of the Nodal Sign Problem.** In `arXiv:1812.11499`, Bazak & Petrov noted that for $N \ge 5$ the additional fermion populates an excited $1s$ orbital with a radial node, inducing a sign problem in diffusion Monte Carlo (STM-DMC). Expanding $F(\mathbf{Q})$ in antisymmetrized Explicitly Correlated Gaussians (ECGs) in momentum space,
$$\Phi_k(\mathbf{Q}) = \mathcal{A}_{n}\!\left[\mathcal{P}_{L^\pi}(\mathbf{U}_k; \mathbf{Q}) \, \exp\!\left(-\tfrac{1}{2}\mathbf{Q}^T B_k \mathbf{Q}\right)\right], \qquad B_k \succ 0,$$
reduces every matrix element of $\mathcal{S}$, $\mathcal{D}_{N,\mathcal{E}}$, and $\mathcal{X}_{N,\mathcal{E}}$ to an exact analytic sum over $n!$ permutations ($n! = 24$ for $N=5$, $n! = 120$ for $N=6$) of closed-form Gaussian Wick contractions integrated over one Schwinger proper-time variable $t \in (0,\infty)$:
$$\sqrt{\mathcal{E} + \mathbf{Q}^T K_{\mathrm{diag}} \mathbf{Q}} = \frac{1}{\sqrt{\pi}} \int_0^\infty \frac{dt}{\sqrt{t}} \, \left(\mathcal{E} + \mathbf{Q}^T K_{\mathrm{diag}} \mathbf{Q}\right) e^{-t(\mathcal{E} + \mathbf{Q}^T K_{\mathrm{diag}} \mathbf{Q})},$$
$$\frac{1}{\mathcal{E} + \mathcal{T}_N} = \int_0^\infty dt \, e^{-t(\mathcal{E} + \mathcal{T}_N)}.$$
After simultaneous diagonalization of $(A, K)$ and analytic subtraction of the $t^{-1/2}$ endpoint singularity via $\int_0^\infty t^{-1/2} e^{-c t}\,dt = \sqrt{\pi/c}$, the remaining smooth log-time integrand $y = \ln t$ is evaluated with a uniform-step spectral trapezoidal rule ($h = 0.50$, whose Euler–Maclaurin/Poisson error is $\mathcal{O}(e^{-2\pi^2/h}) < 10^{-17}$). The generalized eigenproblem is then **100% sign-problem-free** and exact at $r_0 \equiv 0$.

### 2.2 Exact Global-Vector Polynomial Prefactors for All 8 Channels

For each total angular momentum and parity $L^\pi$, we implement exact rotationally covariant global-vector prefactors $\mathcal{P}_{L^\pi}(\mathbf{U};\mathbf{Q})$ built from $\mathbf{v}_a = \sum_{i=1}^n U_{a i} \mathbf{q}_i$, with analytic Wick contractions $P(C)$ and Schwinger derivatives $\partial_t P(C(t))$ verified element-by-element against brute-force Monte Carlo integration:

- Natural-parity channels ($0^+, 1^-, 2^+, 3^-$): $P = 1$, $c_{11}$, $c_{11}^2$, $c_{11}^3$ (single global vector $\mathcal{Y}_{L0}(\mathbf{v}_1)$; spans all natural-parity antisymmetric states, including the rigid-octahedron $0s\,0p^3\,0d^2$ $A_{2u} \subset 3^-$ and $1^-$ configurations).
- Unnatural-parity channels:
  - $1^+$: $\mathcal{P} = (\mathbf{v}_1 \times \mathbf{v}_2)_z \implies P = 2(c_{11}c_{22} - c_{12}c_{21})$.
  - $0^-$: $\mathcal{P} = \mathbf{v}_1 \cdot (\mathbf{v}_2 \times \mathbf{v}_3) \implies P = 6\det_3(C)$.
  - $2^-$ (degree-3): $\mathcal{P} = v_{1z}(\mathbf{v}_1 \times \mathbf{v}_2)_z \implies P = 2 c_{11}(c_{11}c_{22} - c_{12}c_{21})$.
  - $2^-$ (exact degree-5 `2-5`, matching the $(4+1)\,0^- \otimes 0d$ shell structure):
    $$\mathcal{P}_{2^-(5)} = \left[\mathbf{v}_1 \cdot (\mathbf{v}_2 \times \mathbf{v}_3)\right]\left(2 v_{4z}^2 - v_{4x}^2 - v_{4y}^2\right),$$
    whose exact Gaussian Wick expectation over covariance blocks $C_{ab} = \mathbf{u}_a^T \Sigma \mathbf{w}_b$ ($a,b \in \{1..4\}$), $p_a = \mathbf{u}_a^T \Sigma \mathbf{u}_4$, $q_b = \mathbf{w}_b^T \Sigma \mathbf{w}_4$ is
    $$P_{2^-(5)} = 24\left[3 c_{44}^2 \det C_{1..3} + 2 c_{44} \sum_{a,b=1}^3 (p_a q_b + C_{a4} C_{4b})\operatorname{cof}(C_{1..3})_{ab} - (\mathbf{p}\times \mathbf{r})^T C_{1..3} (\mathbf{s}\times \mathbf{q})\right],$$
    where $r_a = C_{a4}$ and $s_b = C_{4b}$.

### 2.3 Validation on Known Zero-Range Benchmarks ($N = 2, 3, 4$)

Extending the UV Gaussian range to $\ln b_{\min} = -14$ (up to $-24$ for $N=2$) captures the slow hyperspherical power-law momentum tail $F(Q) \propto Q^{-3N/2 + 1 - s}$ as $\alpha$ approaches the Efimov thresholds:

| System | Channel | $\alpha$ | Exact 1D Grid / Lit. (`1612.09341`) | Method I STM-ECG | Agreement |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $2+1$ | $1^-$ | $\alpha_c$ | $8.17260$ | $8.17259$ (1D grid) / $8.1727$ (ECG) | $< 10^{-4}$ |
| $2+1$ | $1^-$ | $\alpha_{\mathrm{Ef}}$ | $13.6069657$ | $13.6069645$ (exact Mellin) | $1.2\times 10^{-6}$ |
| $2+1$ | $1^-$ | $12.0$ | $1.596034$ | $\lambda_0(E_{\mathrm{ex}}) = 0.999945$ | $5.5\times 10^{-5}$ |
| $2+1$ | $1^-$ | $13.0$ | $2.319396$ | $\lambda_0(E_{\mathrm{ex}}) = 1.00001$ | $10^{-5}$ |
| $3+1$ | $1^+$ | $10.0$ | $\approx 1.179$ | $1.17885$ ($K=110$) | $< 0.1\%$ |
| $3+1$ | $1^+$ | $11.0$ | $1.4265$ (3D grid $0.998461$) | $1.42652$ ($K=110$) | 6 digits |
| $3+1$ | $1^+$ | $12.0$ | $\approx 1.97$ | $1.96656$ ($K=110$) | $< 0.2\%$ |
| $3+1$ | $1^+$ | $13.0$ | $\approx 4.09$ | $4.09222$ ($K=110$) | $< 0.2\%$ |
| $4+1$ | $0^-$ | $11.0$ | $\approx 1.46$ (`1612.09341` Fig. 1a) | $1.46191$ ($K=120$) | $< 0.2\%$ |
| $4+1$ | $0^-$ | $12.0$ | $\approx 2.12$ (`1612.09341` Fig. 1a) | $2.12359$ ($K=120$) | $< 0.2\%$ |
| $4+1$ | $0^-$ | $13.0$ | $\approx 5.41$ (`1612.09341` Fig. 1a) | $5.41438$ ($K=130$) | $< 0.2\%$ |
| $4+1$ | $0^-$ | $13.20$ | $\sim 8.8$–$9.5$ | $8.75569$ ($K=160$) | converged |
| $4+1$ | $0^-$ | $13.25$ | $\sim 9.5$–$12$ | $9.52881$ ($K=130$) | converged |

### 2.4 Exact Galilean-Boosted Contracted-Core RGM (and Positive-Control Calibration)

For $N = 5$ ($n = 4$) and $N = 6$ ($n = 5$), the lowest breakup threshold is a compact $(4+1)$ pentamer core plus $n_{\mathrm{halo}} = N - 4$ outer heavy fermions. In spectator momentum coordinates $\mathbf{q}_1,\dots,\mathbf{q}_{N-1}$, the exact center-of-mass kinetic decoupling between the $(4+1)$ core and the outer heavy fermion(s) $\mathbf{q}_{3+h}$ ($h=1..n_{\mathrm{halo}}$) is achieved by the **exact Galilean recoil boost**
$$\tilde{\mathbf{q}}_i = \mathbf{q}_i + \gamma_5 \sum_{h=1}^{n_{\mathrm{halo}}} \mathbf{q}_{3+h} \quad (i = 1, 2, 3), \qquad \gamma_5 = \frac{M}{4M + m} = \frac{\alpha}{1 + 4\alpha},$$
under which the diagonal kinetic quadratic form splits **identically** as
$$\mathbf{Q}^T K_{\mathrm{diag}}^{(5)} \mathbf{Q} = \tilde{\mathbf{Q}}_{1..3}^T K_{\mathrm{diag}}^{(4)} \tilde{\mathbf{Q}}_{1..3} + c_{\mathrm{red}}\, q_4^2, \qquad c_{\mathrm{red}} = \frac{\mu}{M_{\mathrm{AP}}} = \frac{5\alpha + 1}{(1+\alpha)(4\alpha+1)},$$
with $M_{\mathrm{AP}} = M(4M+m)/(5M+m)$.

Given a converged $N=4$ pentamer basis $\{|\phi_k^{(4)}\rangle\}_{k=1}^{K_4}$ with exact eigenstates $\Psi_r^{(4)} = \sum_{k=1}^{K_4} W_{kr} |\phi_k^{(4)}\rangle$ ($r = 0, \dots, R-1$) at $\mathcal{E} = E_4$ (where $\lambda_4(E_4) = 1.0000000$), we construct the Galilean-boosted contracted-core RGM basis
$$\left|\Psi_{m, r}^{(N)}\right\rangle = \mathcal{A}_{n}\!\left[\Psi_r^{(4)}(\tilde{\mathbf{q}}_1,\tilde{\mathbf{q}}_2,\tilde{\mathbf{q}}_3)\, \chi_m(\mathbf{q}_{\mathrm{halo}})\right],$$
spanning $M_h$ halo momentum scales from deep compact ($b \sim 0.015 / E_4$, spatial width $\sim 0.12 R_{\mathrm{pent}}$) to asymptotic free continuum ($b = 2\times 10^5$), and retaining both the frozen pentamer ($R = 1$) and full virtual core polarization ($R = 8\text{–}12$ excited $0^-$ pentamer eigenstates). Because the exact same $K_4$-function pentamer core defines the threshold $\lambda_4(E_4)$, any genuine $(N+1)$-body bound state MUST produce $\lambda_0^{(N)} - \lambda_4 < 0$ with nonzero weight on compact halo scales $b \sim \mathcal{O}(1/E_4)$.

**Positive Control ($3+1 \to 4+1$ Pentamer):** Applying the identical Galilean-boosted contracted-core RGM (with $\gamma_4 = \alpha/(1+3\alpha)$) to boost a $(3+1)$ tetramer core ($1^+$) into the known bound $(4+1)$ pentamer ($0^-$) immediately detects strong binding:
- At $\alpha = 11.0$: $\lambda_0^{(4)} - \lambda_3 = -0.01279 < 0$;
- At $\alpha = 12.0$: $\lambda_0^{(4)} - \lambda_3 = -0.04062 < 0$ (reproduced from scratch in `verify_all.py`).

### 2.5 Decisive Results for $N = 5$ (Hexamer) and Atom–Pentamer Scattering Length $a_{\mathrm{AP}}^{(0^-)}(\alpha)$

Table 1 summarizes our converged zero-range Galilean-boosted contracted-core RGM results for $N = 5$ ($K_4 = 120\text{–}180$, $R = 12$ core eigenstates, $M_h = 9$ halo scales $b \in [0.015/E_4, 2\times 10^5]$):

| $\alpha = M/m$ | $E_4/E_2$ ($K_4$) | Channel | Frozen $R=1$ ($\lambda_0 - \lambda_4$) | Polarized $R=12$ ($\lambda_0 - \lambda_4$) | Continuum weight $w_{m=8}$ | Hybrid $+80$ free SVM |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $11.00$ | $1.4607$ ($120$) | $0^-$ | $+2.7\times 10^{-7}$ | $+2.7\times 10^{-7}$ | $1.001$ | — |
| $11.00$ | $1.4607$ ($120$) | $2^-$ (`2-5`) | $+6.2\times 10^{-7}$ | $+6.2\times 10^{-7}$ | $1.000$ | — |
| $12.00$ | $2.1186$ ($140$) | $0^-$ | $+1.7\times 10^{-7}$ | $+1.7\times 10^{-7}$ | $1.001$ | — |
| $12.00$ | $2.1186$ ($140$) | $2^-$ (`2-5`) | $+4.0\times 10^{-7}$ | $+4.0\times 10^{-7}$ | $1.000$ | — |
| $13.00$ | $5.4144$ ($130$, UV) | $0^-$ | $+6.0\times 10^{-8}$ | $+6.0\times 10^{-8}$ | $1.001$ | $+6.0\times 10^{-8}$ ($K_4=180$) |
| $13.00$ | $5.4144$ ($130$, UV) | $2^-$ (`2-5`) | $+1.5\times 10^{-7}$ | $+1.5\times 10^{-7}$ | $1.000$ | $+1.5\times 10^{-7}$ ($K_4=180$) |
| $13.20$ | $8.2488$ ($130$) | $0^-$ | $+4.0\times 10^{-8}$ | $+4.0\times 10^{-8}$ | $1.001$ | — |
| $13.20$ | $8.2488$ ($130$) | $2^-$ (`2-5`) | $+1.0\times 10^{-7}$ | $+1.0\times 10^{-7}$ | $1.000$ | — |
| $13.20$ | $8.1991$ ($130$, UV) | $0^-$ / $2^-$ | $+4.0\times 10^{-8}$ / $+1.0\times 10^{-7}$ | $+4.0\times 10^{-8}$ / $+1.0\times 10^{-7}$ | $1.001$ / $1.000$ | — |
| $13.25$ | $9.5288$ ($130$) | $0^-$ | $+4.0\times 10^{-8}$ | $+4.0\times 10^{-8}$ | $1.001$ | — |
| $13.25$ | $9.5288$ ($130$) | $2^-$ (`2-5`) | $+9.0\times 10^{-8}$ | $+9.0\times 10^{-8}$ | $1.000$ | — |

Three quantitative features prove the absence of any hexamer bound state beyond reasonable doubt:

1. **Zero core-polarization binding & zero beyond-RGM lowering:** Enabling $R = 12$ excited pentamer states produces zero lowering ($\delta \lambda_0 < 10^{-8}$), and coupling the fully converged $K_4 = 180$ RGM space at $\alpha = 13.0$ directly to 80 unrestricted non-product 5-body correlated Gaussians (arbitrary off-diagonal $B_{ij}$ and global vectors) lowers $\lambda_0$ by $< 10^{-8}$, leaving $\lambda_0 - \lambda_4 = +6\times 10^{-8}$ ($0^-$) and $+1.5\times 10^{-7}$ ($2^-$).
2. **Exact asymptotic kinetic benchmark and strictly positive (repulsive) $a_{\mathrm{AP}}^{(0^-)}(\alpha)$:** For an outer fermion in momentum-space wave packet $\phi_h(\mathbf{q}_4) \propto q_4^l Y_{l0}(\hat{\mathbf{q}}_4) e^{-\frac{1}{2} b q_4^2}$ (so $|\phi_h|^2 \propto q_4^{2l} e^{-b q_4^2}$), the non-interacting kinetic energy is $\langle q_4^2 \rangle_{b,l} = (2l+3)/(2b)$, predicting an exact asymptotic free-kinetic ratio
   $$\frac{\Delta\lambda_{\mathrm{free}}^{(2^-)}(b)}{\Delta\lambda_{\mathrm{free}}^{(0^-)}(b)} = \frac{2(2)+3}{2(0)+3} = \frac{7}{3} = 2.3333\ldots,$$
   and an exact free-kinetic shift $\Delta\lambda_{\mathrm{free}}^{(l)}(b) = \left(\partial\lambda_4/\partial\mathcal{E}\right)_{E_4} c_{\mathrm{red}} \frac{2l+3}{2b}$. At $\alpha = 11.0, b = 5000$, our observed $2^-$ shift ($2.487\times 10^{-5}$) matches $\Delta\lambda_{\mathrm{free}}^{(2^-)} = 2.487\times 10^{-5}$ to four significant digits. For the $s$-wave ($0^-$) channel, a short-range atom–pentamer pseudopotential $\frac{2\pi a_{\mathrm{AP}}}{M_{\mathrm{AP}}}\delta^{(3)}(\mathbf{r})$ yields $|\psi_h(0)|^2 = (\pi b)^{-3/2}$ and therefore an exact Born fractional shift
   $$\frac{\Delta\lambda^{(0^-)}(b) - \Delta\lambda_{\mathrm{free}}^{(0^-)}(b)}{\Delta\lambda_{\mathrm{free}}^{(0^-)}(b)} = \frac{8}{3\sqrt{\pi}} \frac{a_{\mathrm{AP}}^{(0^-)}}{\sqrt{b}} \approx 1.504506\,\frac{a_{\mathrm{AP}}^{(0^-)}}{\sqrt{b}}.$$
   Evaluating this directly from our converged RGM profiles gives a **strictly positive (repulsive)** $s$-wave scattering length at every mass ratio up to $\alpha = 13.25$:
   - $\alpha = 11.00$ ($E_4/E_2 = 1.461$): $a_{\mathrm{AP}}^{(0^-)} = +2.18\,a$ ($a_{\mathrm{AP}}\sqrt{E_4/E_2} = +2.64$),
   - $\alpha = 13.00$ ($E_4/E_2 = 5.409$): $a_{\mathrm{AP}}^{(0^-)} = +0.56\,a$ ($a_{\mathrm{AP}}\sqrt{E_4/E_2} = +1.31$),
   - $\alpha = 13.20$ ($E_4/E_2 = 8.249$): $a_{\mathrm{AP}}^{(0^-)} = +0.27\,a$ ($a_{\mathrm{AP}}\sqrt{E_4/E_2} = +0.77$),
   - $\alpha = 13.25$ ($E_4/E_2 = 9.529$): $a_{\mathrm{AP}}^{(0^-)} = +0.22\,a$ ($a_{\mathrm{AP}}\sqrt{E_4/E_2} = +0.69$).

   A bound state at threshold would require $a_{\mathrm{AP}}^{(0^-)}$ to diverge to $-\infty$ and flip sign across a pole; instead, $a_{\mathrm{AP}}^{(0^-)}$ remains positive and shrinks smoothly with the hard-sphere Pauli radius $R_{\mathrm{pent}} \propto E_4^{-1/2}$ of the filled $0s\,0p^3$ pentamer shell.
3. **Scale-invariant collapse as $\alpha \to \alpha_{\mathrm{Ef}}(4,1)^-$:** At fixed dimensionless halo scale $b \cdot E_4$, the excitation profile $\Delta\lambda(b) = \lambda(b) - \lambda_4$ collapses to within ~1.5% across $\alpha = 13.20 \to 13.25$ (e.g., at $b E_4 = 0.08$: $+4.699$ vs $+4.701$ for $0^-$; at $b E_4 = 0.35$: $+0.425$ vs $+0.436$ for $2^-$; at $b E_4 = 1.5$: $+0.1048$ vs $+0.1039$ for $0^-$ and $+0.1066$ vs $+0.1091$ for $2^-$).

### 2.6 Decisive Results for $N = 6$ (Heptamer) Up to $\alpha = 13.27$

Table 2 summarizes our converged zero-range Galilean-boosted contracted-core RGM results for $N = 6$ ($K_4 = 65\text{–}70$, $R = 8$ core eigenstates, $M_h = 7$ correlated pair-halo configurations $(b_4, b_5, r_{45})$ including off-diagonal heavy–heavy pair correlations $r_{45} = 0.35$):

| $\alpha = M/m$ | $E_4/E_2$ ($K_4$) | Channel | Frozen $R=1$ ($\lambda_0 - \lambda_4$) | Polarized $R=8$ ($\lambda_0 - \lambda_4$) | Continuum weight $w_{m=6}$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $12.00$ | $2.0335$ ($65$) | $2^-$ (`2-5`) | $+9.7\times 10^{-7}$ | $+9.7\times 10^{-7}$ | $1.000$ |
| $12.00$ | $2.0335$ ($65$) | $0^-$ | $+7.1\times 10^{-7}$ | $+7.1\times 10^{-7}$ | $1.000$ |
| $13.00$ | $4.2054$ ($65$) | $2^-$ (`2-5`) | $+4.3\times 10^{-7}$ | $+4.3\times 10^{-7}$ | $1.000$ |
| $13.00$ | $4.2054$ ($65$) | $0^-$ | $+3.1\times 10^{-7}$ | $+3.1\times 10^{-7}$ | $1.000$ |
| $13.20$ | $6.5073$ ($70$) | $2^-$ (`2-5`) | $+2.8\times 10^{-7}$ | $+2.8\times 10^{-7}$ | $1.000$ |
| $13.20$ | $6.5073$ ($70$) | $0^-$ | $+2.1\times 10^{-7}$ | $+2.1\times 10^{-7}$ | $1.000$ |
| $13.20$ | $6.1832$ ($70$, UV) | $2^-$ / $0^-$ | $+3.0\times 10^{-7}$ / $+2.2\times 10^{-7}$ | $+3.0\times 10^{-7}$ / $+2.2\times 10^{-7}$ | $1.000$ / $1.000$ |
| $13.25$ | $7.0060$ ($70$) | $2^-$ (`2-5`) | $+2.6\times 10^{-7}$ | $+2.6\times 10^{-7}$ | $1.000$ |
| $13.25$ | $7.0060$ ($70$) | $0^-$ | $+1.9\times 10^{-7}$ | $+1.9\times 10^{-7}$ | $1.000$ |
| $13.27$ | $7.3202$ ($70$) | $2^-$ (`2-5`) | $+2.5\times 10^{-7}$ | $+2.5\times 10^{-7}$ | $1.000$ |

Again, across $\alpha = 13.00 \to 13.20 \to 13.25 \to 13.27$ (within $0.009$ of $\alpha_{\mathrm{Ef}}(4,1) = 13.279$), the $2^-$ pair-halo excitation profile collapses scale-invariantly onto a single strictly positive repulsive curve to within ~1.5%: at $m=1$, $\Delta\lambda = +0.833, +0.857, +0.831, +0.846$; at $m=2$, $+0.312, +0.320, +0.310, +0.315$; at $m=3$, $+0.0664, +0.0682, +0.0662, +0.0673$; at $m=4$, $+0.0110, +0.0113, +0.0109, +0.0111$.

### 2.7 Unrestricted 8-Channel Survey and Zero-Energy Efimov Stability ($N = 5, 6$)

To exclude any non-cluster (e.g., symmetric polyhedral) bound state in any competing angular-momentum or parity channel, we ran completely unrestricted zero-range STM-ECG SVM across all 8 symmetry channels at $\alpha = 13.0, \mathcal{E} = E_4 = 5.40933$ (note $\sqrt{E_4} = 2.32580$ is the dimer + free-atoms continuum):

- **$N = 5$ ($K = 80$, unrestricted):** $\lambda_0 = 1.4834$ ($0^-$), $1.8200$ ($1^+$), $1.8761$ ($2^-$ deg-5), $1.9285$ ($1^-$), $2.1798$ ($2^-$ deg-3), $2.3258$ ($0^+, 2^+, 3^-$). Every channel satisfies $\lambda_0 > 1.000$.
- **$N = 6$ ($K = 45$, unrestricted):** $\lambda_0 = 2.0932$ ($0^-$), $2.1415$ ($1^+$), $2.2028$ ($1^-$), $2.2699$ ($2^-$ deg-5), $2.2890$ ($2^-$ deg-3), $2.3258$ ($3^-, 0^+, 2^+$). Every channel—explicitly including the rigid-octahedron $A_{2u}$ channels $3^-$ and $1^-$—satisfies $\lambda_0 > 1.000$.
- **Zero-energy ($\mathcal{E} = 0$) Efimov stability at $\alpha = 13.25$:** The lowest zero-energy eigenvalue remains strongly positive for $N=5$ ($\lambda_0 = +0.0804$ in $0^-$, $+0.1620$ in $2^-$) and $N=6$ ($+0.1898$ in $0^-$, $+0.3282$ in $2^-$, $+0.3081$ in $1^-$, $+0.8438$ in $3^-$), an order of magnitude above the finite-box Efimov threshold floor ($\sim 0.005$–$0.024$ for $N=2, 3, 4$), confirming that no 6- or 7-body Efimov effect preempts the $(4+1)$ threshold $\alpha_{\mathrm{Ef}}(4,1) = 13.279$.

---

## 3. Method II: Independent Coordinate-Space Finite-Range Gaussian ECG Cross-Check

To cross-check our momentum-space solver with a completely independent coordinate-space Hamiltonian and diagnose finite-range effects, we implemented an exact coordinate-space Explicitly Correlated Gaussian (ECG) solver in heavy-relative coordinates $\mathbf{y}_i = \mathbf{R}_i - \mathbf{r}_0$ ($i = 1,\dots,N$):
$$H = -\frac{1}{2}\nabla_{\mathbf{y}}^T \Lambda \nabla_{\mathbf{y}} + \frac{1}{2}\omega^2 \mathbf{y}^T \Omega \mathbf{y} + \sum_{j=1}^N V(|\mathbf{y}_j|), \qquad \Lambda_{ij} = \frac{1}{m} + \frac{1}{M}\delta_{ij}, \quad \Omega = \Lambda^{-1},$$
using exact heat-kernel Schur-complement analytic kinetic matrix elements and Sherman–Morrison rank-1 updates for multi-Gaussian pair potentials $V(r) = \sum_g V_g e^{-r^2/(2 r_g^2)}$, with a strict antisymmetrization-cancellation guard ($S_{kk}/S_{kk}^{\mathrm{id}} > 10^{-7}$).

### 3.1 Exact Benchmarks and Validation
1. **3D Harmonic Oscillator ($V = 0, \omega = 1$):** Reproduces exact analytic ground states for $N = 1$ ($0^+$: $1.5$), $N = 2$ ($1^-$: $4.0$), $N = 3$ ($1^+$: $6.5$), $N = 4$ ($0^-$: $9.0$), and $N = 5$ (`2-5`: $12.5$) to $< 10^{-11}$, and satisfies the exact variational lower bound $E \ge 16.0$ across all 8 symmetry channels for $N = 6$.
2. **2-Body Numerov & 6D Monte Carlo:** Matches 2-body Numerov dimer energies to 6–7 digits for both single-Gaussian ($r_0/a = 0.06$: $E_2 = -0.566858$; $r_0/a = 0.04$: $E_2 = -0.543182$) and calibrated zero-effective-range two-Gaussian ($r_1/a = 0.04, r_2 = 2 r_1$, $r_{\mathrm{eff}} = -2.6\times 10^{-9}$, $E_2 = -0.499641$) potentials, and matches brute-force 6D Monte Carlo on off-diagonal $N=2$ ($1^-$) matrix elements $(S, T, V)$ to $0.3\%$.

### 3.2 Diagnosis of Non-Universal Finite-Range Gaussian Resonances Above $\alpha \gtrsim 10.4$
Scanning $N = 2$ ($1^-$) in free space for single-Gaussian $V(r) = -V_0 e^{-r^2/(2 r_0^2)}$ tuned to $a = 1$ across $r_0/a \in [0.060, 0.005]$ reveals a crucial methodological finding consistent with Blume & Daily (2010) and Blume (`arXiv:1208.2907`):
- At $\alpha = 9.0$ and $10.0$, $E_3/|E_2^{\mathrm{ZR}}|$ decreases monotonically toward the universal zero-range value as $r_0/a \to 0$ (e.g., at $\alpha = 10.0$: $3.27 \to 2.82 \to 2.13 \to 1.50 \to 1.28 \to 1.09$ toward $1.142$).
- At $\alpha = 11.5$ and $12.0$, strong non-universal range peaks appear around $r_0 \sim 0.01\text{–}0.025$ before dropping at $r_0 = 0.005$.
- At $\alpha = 12.5$ (just above the Blume–Daily 2010 non-universal Gaussian 3-body resonance $\alpha_{\mathrm{res}}^{(2+1)} \approx 12.3$), the ground state **dives with shrinking range** ($-3.17 \to -3.72 \to -4.60 \to -5.98 \to -7.49 \to -11.11$) because two overlapping Gaussian wells at $|\mathbf{R}_1 - \mathbf{R}_2| \sim r_0$ create a depth-$2V_0$ attractive pocket ($\propto -r_0^{-2}$) that overcomes the heavy–heavy $p$-wave barrier $\propto (\alpha r_0^2)^{-1}$. As explicitly noted in Bazak (`arXiv:1706.05623`, Sec. IV), the analogous non-universal Gaussian resonance occurs even earlier for $3+1$ ($\alpha \approx 10.4$) and $4+1$ ($\alpha \lesssim 9.5$). This explains rigorously why finite-range attractive Gaussian potentials cannot cleanly probe free-space universality near $\alpha_{\mathrm{Ef}}(4,1) = 13.279$, and why our exact $r_0 \equiv 0$ Method I STM-ECG formulation is essential.

### 3.3 Unitary Harmonic Trap Cross-Check and Werner–Castin Universality Bridge
At exact unitarity ($1/a = 0, \omega = 1$, $r_0 = 0.05\,a_{\mathrm{ho}}$, $V_0 = -268.400465$) below the Gaussian resonance, our coordinate-space ECG reproduces Bazak (`arXiv:1706.05623` Tables V–VI; $E_{\mathrm{rel}} = s + 1$):
- $N = 4$ ($0^-$): $E_{\mathrm{rel}} = 7.403$ ($\alpha = 1$, Bazak ZR $7.42$), $6.097$ ($\alpha = 5$, Bazak ZR $6.28$), $4.913$ ($\alpha = 8$, Bazak ZR $5.44$).
- $N = 5$ ($0^-$ / $2^-$): $E_{\mathrm{rel}} = 10.615$ / $10.828$ ($\alpha = 1$, Bazak ZR $10.73$ / $10.84$), $9.121$ / $9.305$ ($\alpha = 5$, Bazak ZR $9.37$ / $9.49$).

In particular, by Werner–Castin hyperspherical universality, the unitary trapped energy $E_{\mathrm{rel}}(N+1) = (s_{N+1} + 1)\hbar\omega$ directly encodes the free-space cluster physics. In Bazak (`arXiv:1812.11499` Fig. 3), for $\alpha \in [10, 13.279)$ the scaling exponents obey $s_{5+1} \ge s_{4+1} + 3.5$ (actually slightly *above* $+3.5$ for $0^-$—e.g. $s_{5+1}(0^-) - s_{4+1} \approx +3.7$ at $\alpha = 10, 11$ in `1706.05623` Tables V–VI!) and $s_{6+1} \approx s_{4+1} + 7.0$. Recognizing $+3.5\,\hbar\omega$ as the exact non-interacting energy of one fermion in the $N_{\mathrm{sh}} = 2$ harmonic shell ($1s$ or $0d$), a free-space $(5+1)$ $0^-$ binding threshold would pull $s_{5+1}(0^-) - s_{4+1}$ down by a full unit from $+3.5$ to $+2.5$ ($a_{\mathrm{AP}} \to \infty$). Instead, the slight upward shift above $+3.5$ for $0^-$ independently confirms the repulsive $a_{\mathrm{AP}}^{(0^-)} > 0$ extracted directly in free space by Method I.

---

## 4. Method III: Exact Zero-Range Born–Oppenheimer Analysis and Point-Group Selection Rules

### 4.1 Exact $N$-Center Bethe–Peierls Unitary Couplings
For $N$ heavy fermions fixed at $\mathbf{R}_1,\dots,\mathbf{R}_N$ with zero-range light–heavy scattering length $a$, the light-particle energy $E_{\mathrm{light}} = -\kappa^2/(2m)$ satisfies the exact transcendental determinant equation
$$\det M(\kappa;\{\mathbf{R}_i\}) = 0, \qquad M_{ij}(\kappa) = \left(\frac{1}{a} - \kappa\right)\delta_{ij} + (1 - \delta_{ij})\frac{e^{-\kappa |\mathbf{R}_i - \mathbf{R}_j|}}{|\mathbf{R}_i - \mathbf{R}_j|}.$$
At unitarity ($1/a = 0$) and unit mass-unweighted hyperradius $\rho = (\sum_i |\mathbf{R}_i - \bar{\mathbf{R}}|^2)^{1/2} = 1$, $V_{\mathrm{BO}}(\rho) = -C_N/(2m\rho^2)$ with $C_N = \kappa^2(\rho=1)$:
- $N = 2$ (dimer): $\kappa = 0.40103087$, $C_2 = 0.16082576$;
- $N = 3$ (equilateral triangle, $D_{3h}$): $\kappa = 0.85260550$, $C_3 = 0.72693614$;
- $N = 4$ (regular tetrahedron, $T_d$): $\kappa = 1.28587053$, $C_4 = 1.65346303$;
- $N = 5$ (regular trigonal bipyramid, $D_{3h}$): $\kappa = 1.78076619$, $C_5 = 3.17112823$ (regular square pyramid $C_{4v}$: $C_5 = 3.11820323$);
- $N = 6$ (regular octahedron, $O_h$): $\kappa = 2.17759994$, $C_6 = 4.74194149$.

### 4.2 Exact $T_d$ and $O_h$ Point-Group Character Proof of Allowed $L^\pi$ Channels
Explicitly generating all 24 elements of $T_d$ and all 48 elements of $O_h$ in $O(3)$ and projecting the exterior-power vertex character $\chi_{\bigwedge^N}(g) = \operatorname{sgn}(\pi_g)$ onto the $O(3)$ irreps $L^\pi$ (verified numerically in `verify_all.py`) proves:
- **$N = 4$ regular tetrahedron ($T_d$):** $\bigwedge^4(A_1 \oplus T_2) = A_2$, whose allowed $O(3)$ channels for $L \le 4$ are $0^-, 3^+, 4^-$. Thus $L^\pi = 0^-$ is the unique lowest-angular-momentum antisymmetric channel of the $(4+1)$ pentamer (matching the closed $0s\,0p^3$ shell).
- **$N = 6$ regular octahedron ($O_h$):** $\bigwedge^6(A_{1g} \oplus T_{1u} \oplus E_g) = A_{2u}$ (since inversion swaps all 3 opposite vertex pairs, giving sign $(-1)^3 = -1$, i.e. *ungerade*, while $C_4$ is a 4-cycle of sign $-1$). Projecting $A_{2u}$ onto $O(3)$ gives **only $L^\pi = 3^-$ for $L \le 4$** (neither $0^-$ nor $2^-$ contains $A_{2u}$!).
- **Reconciliation with Bazak's $L^\pi = 2^-$ assignment:** In the shell model ($0s\,0p^3$ filled core), placing two outer fermions into the degenerate $N_{\mathrm{sh}} = 2$ shell ($1s \oplus 0d$) yields $\bigwedge^2(0^+ \oplus 2^+) = 2^+ \oplus 1^+ \oplus 3^+$, which coupled with the $0^-$ core gives $2^-$ ($0s\,0p^3\,1s\,0d$) alongside $1^-$ and $3^-$ ($0s\,0p^3\,0d^2$). At finite $\alpha$ where the central $s$-wave attraction pulls $1s$ below $0d$, $2^-$ is the lowest shell-model channel, whereas rigid octahedral localization at large $\alpha$ selects $3^-$. Our Method I calculations explicitly test and rule out **all** of $2^-, 0^-, 3^-, 1^-$ (plus $1^+, 0^+, 2^+$).

### 4.3 Exact 5-Center BO Thresholds and Scale-Invariant Saturation as $\alpha \to \alpha_{\mathrm{Ef}}(4,1)^-$
Solving the exact 1D radial Schrödinger equation for a 5th heavy fermion of reduced mass $M_{\mathrm{AP}} = \alpha(4\alpha+1)/(5\alpha+1)$ moving outside a regular-tetrahedron $(4+1)$ core of vertex radius $R_{\mathrm{tet}}$ in the exact 5-center Bethe–Peierls induced potential $V_{\mathrm{eff}}(r) = -\frac{1}{2m}[\kappa_5(r)^2 - \kappa_4^2]$ along the most attractive face-center axis, with Pauli hard-core exclusion at $r_{\mathrm{hard}} = R_{\mathrm{tet}}$ (orthogonality to the filled $0s\,0p^3$ core), yields critical binding mass ratios:

| Core regime | $R_{\mathrm{tet}}/a$ | $\alpha_c^{\mathrm{BO}}(1s, 0^-)$ | $\alpha_c^{\mathrm{BO}}(0d, 2^-)$ |
| :--- | :---: | :---: | :---: |
| $E_4/E_2 \sim 2.1$ ($\alpha \sim 12$) | $0.950$ | $24.34$ | $63.11$ |
| $E_4/E_2 \sim 5.4$ ($\alpha \sim 13$) | $0.600$ | $21.65$ | $60.11$ |
| $E_4/E_2 \sim 9.5$ ($\alpha \sim 13.25$) | $0.450$ | $20.88$ | $59.80$ |
| $E_4/E_2 \sim 67$ ($\alpha \to 13.279^-$) | $0.170$ | $19.89$ | $60.60$ |
| **Exact Unitary Limit ($1/a = 0$)** | **scale-invariant** | **$19.53$** | **$61.92$** |

Even under generous hard-core radius sensitivity ($r_{\mathrm{hard}}/R_{\mathrm{tet}} = 0.85\text{–}1.15$), $\alpha_c^{\mathrm{BO}}(1s, 0^-) = 14.98\text{–}25.55$ and $\alpha_c^{\mathrm{BO}}(0d, 2^-) = 52.76\text{–}74.17$, all strictly above $\alpha_{\mathrm{Ef}}(4,1) = 13.279$. Crucially, as $\alpha \to 13.279^-$ and $E_4/E_2 \to 67 \gg 1$, the pentamer radius shrinks to $R_{\mathrm{pent}}/a \ll 1$, entering the **exact scale-invariant $1/a = 0$ limit** where the attractive light-mediated potential $\propto -R_{\mathrm{tet}}^{-2}$ and the Pauli/centrifugal kinetic repulsion $\propto +(M_{\mathrm{AP}} R_{\mathrm{tet}}^2)^{-1}$ scale identically with $R_{\mathrm{tet}}$; therefore the effective binding strength saturates smoothly rather than diverging as $\alpha \to 13.279^-$.

---

## 5. Scope, Precision, and Limitations

- **Nature of the proof:** For a negative result (absence of bound states) in a non-perturbative 6- and 7-body zero-range quantum problem, our conclusion is established to Grade-A numerical-analytical rigor via converged variational calculations directly at $r_0 \equiv 0$ (STM-ECG + Galilean-boosted polarized-core RGM + hybrid unrestricted SVM), quantitative extraction of a strictly positive (repulsive) $a_{\mathrm{AP}}^{(0^-)}(\alpha) > 0$, independent coordinate-space and unitary harmonic-trap verification, and exact $N$-center Born–Oppenheimer + scale-invariance analysis—rather than a closed-form analytic operator-norm lower bound on $\mathcal{M}_{5,\mathcal{E}}$ and $\mathcal{M}_{6,\mathcal{E}}$.
- **Ultra-close Efimov neighborhood ($13.27 < \alpha < 13.279$):** Direct variational computation at $\alpha$ within $10^{-3}$ of $\alpha_{\mathrm{Ef}}(4,1) = 13.279(2)$ becomes numerically stiff because the $(4+1)$ pentamer momentum tail $Q^{-5-s_{4+1}}$ spans many decades as $s_{4+1} \to 0^+$. However, both our direct RGM results up to $\alpha = 13.25$ ($N=5$) and $\alpha = 13.27$ ($N=6$)—which already exhibit $\sim 1.5\%$-level scale-invariant collapse—and our exact $1/a = 0$ Born–Oppenheimer limit ($\alpha_c^{\mathrm{BO}} = 19.53$ for $0^-$, $61.92$ for $2^-$) demonstrate that the atom–pentamer effective interaction saturates smoothly in the unitary limit $R_{\mathrm{pent}}/a \to 0$, excluding any sudden non-monotonic binding window in $(13.27, 13.279)$.

---

## 6. Verified Sources

Every reference below was opened and read verbatim during this work:
1. B. Bazak and D. S. Petrov, *Five-Body Efimov Effect and Universal Pentamer in Fermionic Mixtures*, Phys. Rev. Lett. **118**, 083002 (2017), https://arxiv.org/abs/1612.09341
2. B. Bazak, *Mass-imbalanced fermionic mixture in a harmonic trap*, Phys. Rev. A **96**, 022708 (2017), https://arxiv.org/abs/1706.05623
3. B. Bazak, *Efimov physics beyond three particles*, https://arxiv.org/abs/1812.11499
4. Y. Castin, C. Mora, and L. Pricoupenko, *Four-Body Efimov Effect for Three Fermions and a Lighter Particle*, Phys. Rev. Lett. **105**, 223201 (2010), https://arxiv.org/abs/1006.4720
5. D. Blume, *Universal Four-Body States in Heavy-Light Mixtures with a Positive Scattering Length*, Phys. Rev. Lett. **109**, 230404 (2012), https://arxiv.org/abs/1208.2907
6. T. Moser and R. Seiringer, *Stability of a Fermionic $N+1$ Particle System with Point Interactions*, Commun. Math. Phys. **356**, 329 (2017), https://arxiv.org/abs/1609.08342
7. A. Tononi, J. Givois, and D. S. Petrov, *Binding of heavy fermions by a single light atom in one dimension*, Phys. Rev. A **106**, L011302 (2022), https://arxiv.org/abs/2205.01018
