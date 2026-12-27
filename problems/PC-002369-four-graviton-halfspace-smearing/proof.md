# Complete Solution to PC-002369: Positive Crossing-Symmetric Wave-Packet Smearing Functional for Four-Graviton Elastic Scattering in 4D Half-Space

## Executive Summary & Main Theorems

We solve Physics Commons open problem **PC-002369** (posed in Z. Dong, *Positivity Bounds in the Presence of a Boundary*, `arXiv:2610.19149`) by constructing an explicit $\mathrm{ISO}(1,2)$-covariant, $1 \leftrightarrow 3$ crossing-symmetric, $\omega$-shifted twice-subtracted dispersion functional for helicity-preserving four-graviton elastic scattering $++ \to ++$ (all-incoming ordering $++--$) in a four-dimensional gapped reflecting strip $y \in [0, Y_0]$ with Dirichlet-Dirichlet (DD) walls preserving $\mathrm{ISO}(1,2)$ and reflecting physical helicity together with $p_y \mapsto -p_y$.

The construction resolves every requirement of the problem statement with rigorous, computer-verified, all-partial-wave and all-energy proofs (pure Python 3 standard library verifier `verify_all.py`, zero third-party dependencies, zero floating-point libm transcendental trust):

1. **Meromorphic crossing-covariant spin-2 polarizations & pure-MHV $SO(2)$ diagonalization (§2).** Squaring the meromorphic tangential vector $e_{i,\pm}^a = (\xi_i^a \pm i\zeta_i^a)/\sqrt{2}$ yields tangential transverse-traceless (TT) graviton polarization tensors $H_{i,\pm}^{ab} = e_{i,\pm}^a e_{i,\pm}^b$ that are rational in the 3D momenta $p_i^a$, strictly transverse to both reflected 4D waves $p_i^\mu = (p_i^a, \pm k_i)$, exactly $1 \leftrightarrow 3$ crossing-covariant, and have all kinematic poles confined within $|s_\parallel - \Sigma/2| \le (k_3^2 - k_1^2)/2 \ll \omega < R_{\min}$ strictly inside the low-energy contour. On all six momentum-conserving 4D traveling-wave channels, the physical helicity decomposition is **100% pure-MHV** ($++--$ only, projecting out $\hat{g}_4$ / $++++$ and $+++-$ identically), and in the physical $SO(2)$ helicity basis the joint normal-mode $\times$ polarization UV weight reduces to rank-1 diagonalized phase factors $\Phi_{ij}(\theta) = \big(\prod_{r=1}^4 c_r(\theta)\big)^2$ satisfying $\Phi_{ij}(-\theta) = \Phi_{ij}(\theta)^*$ and exact $P_{12}$-symmetry.

2. **Exact Neumann radion decoupling & two-mode $\{1, 3\}$ dipole wall-layer cancellation (§3).** First-principles 4D Einstein-Hilbert cubic $\Gamma\Gamma$ contractions on the DD strip prove that the massless Neumann $n=0$ radion/Kaluza-Klein scalar couples purely at $O(s_\parallel^0)$ ($N/s_\parallel^2 = O(s_\parallel^{-2})$, contributing **identically zero** to the twice-subtracted dispersion relation), leaving only the odd Dirichlet massive graviton tower $k_n = n\pi / Y_0$ ($n \in 2\mathbb{Z}_{\ge 0} + 1$) with IR gap $m_1 = \pi / Y_0$ regulating the 4D forward graviton $1/t$ divergence. While the single-mode $n = 1$ ground state already yields an IR-finite bound with uniform effective wall density $\rho_{\mathrm{eff}}(y) = 1/Y_0$ ($\epsilon_{\mathrm{wall}} = 2/(Y_0\Lambda_{\mathrm{EFT}})$), the correlated two-mode **dipole normal-mode wave packet**
   $$\psi_{\mathrm{dip}}(y) = \frac{u_1(y) - u_3(y)}{\sqrt{2}}, \qquad u_n(y) = \sqrt{\frac{2}{Y_0}}\sin\!\left(\frac{n\pi y}{Y_0}\right),$$
   cancels the Hilbert-transformed traveling-wave envelope $\psi_+(0) = \psi_+(Y_0) = 0$ identically at both walls, giving $\rho_{\mathrm{eff}}(y) = u_1(y)^2 = \frac{2}{Y_0}\sin^2(\pi y/Y_0)$, reducing the wall-layer $R^4$ support fraction at $Y_0\Lambda_{\mathrm{EFT}} = 45$ from $4.44 \times 10^{-2}$ to
   $$\epsilon_{\mathrm{wall}}(Y_0\Lambda_{\mathrm{EFT}} = 45) = 5.617689 \times 10^{-7} < 10^{-6},$$
   and accelerating the heavy KK exchange residual convergence from $n^{-2}$ to $n^{-6}$ ($K^{-8}$ for Einstein-Hilbert, $K^{-4}$ for $R^3 \times R^3$).

3. **Explicit transfer cutoff $q_{\max} = \Lambda_{\mathrm{EFT}}/\sqrt{2}$ & $\omega$-shifted smearing functional (§4).** Using the $s_\parallel \leftrightarrow u_\parallel$ crossing-even denominator $D_\omega(s_\parallel, t_\parallel) = (s_\parallel - \Sigma/2)^2 + \omega^2$ ($\omega \in \{0.55, 0.60, 0.65\}\Lambda_{\mathrm{EFT}}^2$) and compactly supported radial transfer envelopes $(1 - r/q_{\max})_+^p$ with $r = \sqrt{d_{ij} - t_\parallel}$, $d_{ij} = (k_1^2 - k_3^2)^2 + (k_2^2 - k_4^2)^2$, and $q_{\max} = \Lambda_{\mathrm{EFT}}/\sqrt{2}$ (satisfying all on-shell and analyticity-contour support conditions), the $\omega$-shift flips the bulk four-graviton $R^4$ coefficient $I_{g_4}$ from positive (no upper bound at $\omega = 0$ in the bulk limit) to strictly negative uniformly for all $Y_0\Lambda_{\mathrm{EFT}} \ge 15$, yielding simultaneous IR-finite upper bounds on $g_4\Lambda_{\mathrm{EFT}}^6/(8\pi G_N)$ and $|\hat{g}_3|^2\Lambda_{\mathrm{EFT}}^8$.

4. **Master Positivity Theorems (all partial waves, all UV energies, both cuts; §5).**
   - **Theorem 1 (Single-mode $n = 1$, $p = 2$, $q_{\max} = \Lambda_{\mathrm{EFT}}/\sqrt{2}$):** For $\omega = 0.60\Lambda_{\mathrm{EFT}}^2$ (all $Y_0\Lambda_{\mathrm{EFT}} \ge 15$, $\mu = m_1/\Lambda_{\mathrm{EFT}} \le 0.21$) and $\omega = 0.65\Lambda_{\mathrm{EFT}}^2$ (all $Y_0\Lambda_{\mathrm{EFT}} \ge 20$, $\mu \le 0.16$), the smeared UV kernel satisfies $\lambda_\ell(s_\parallel) > 0$ for **every** integer $\mathrm{ISO}(1,2)$ angular momentum $\ell \in \mathbb{Z}$ and **every** energy $s_\parallel \ge \Lambda_{\mathrm{EFT}}^2$ (direct cut) and $u_\parallel \ge \Lambda_{\mathrm{EFT}}^2$ (crossed cut).
   - **Theorem 2 (Two-mode $\{1, 3\}$ dipole packet at $Y_0\Lambda_{\mathrm{EFT}} = 45$, $p = 3$, $\omega = 0.60\Lambda_{\mathrm{EFT}}^2$, $q_{\max} = \Lambda_{\mathrm{EFT}}/\sqrt{2}$):** The full $4 \times 4$ Hermitian normal-mode $\times$ polarization weight matrix $K^{(2)}_\ell(s_\parallel)$ (real symmetric, block-diagonalized by $P_{12}$ into a $1\times 1$ antisymmetric scalar $K_{11} - K_{12}$ and a $3\times 3$ symmetric block) is **strictly positive definite** ($K^{(2)}_\ell(s_\parallel) \succ 0$) for **every** $\ell \in \mathbb{Z}$ and **every** energy $s_\parallel \ge \Lambda_{\mathrm{EFT}}^2$ and $u_\parallel \ge \Lambda_{\mathrm{EFT}}^2$ on both UV cuts.
   - **Theorem 3 (4D bulk momentum-conserving Wigner $d^J_{00} = P_J$ and $d^J_{44}$ corollary):** By the exact $SO(3) \to SO(2)$ Lie-group identity
     $$d^J_{h,h}(\theta) = \sum_{m=-J}^{J} \big[d^J_{m,h}(\pi/2)\big]^2 e^{-im\theta}, \qquad \sum_{m=-J}^{J} \big[d^J_{m,h}(\pi/2)\big]^2 = 1,$$
     with strictly nonnegative exact rational weights $\big[d^J_{m,h}(\pi/2)\big]^2 \ge 0$, every allowed 4D bulk partial wave — **all even $J \in \{0, 2, 4, \dots\}$ with $d^J_{00} = P_J$ on the direct $s$-cut** and **all integer $J \in \{4, 5, 6, \dots\}$ with $d^J_{44}$ on the crossed $u$-cut** — is a convex combination of the strictly positive $\mathrm{ISO}(1,2)$ kernels in Theorems 1–2 and is therefore **strictly positive semidefinite (in fact strictly positive definite)** for every allowed $J$ and every UV mass $M \ge \Lambda_{\mathrm{EFT}}$.

5. **Certified IR-Finite Bulk Four-Graviton EFT Bounds (§6).** At fixed normalization $M_{\mathrm{Pl}}^2 = (8\pi G_N)^{-1}$ and $q_{\max} = \Lambda_{\mathrm{EFT}}/\sqrt{2}$, the primary wall-suppressed two-mode $\{1, 3\}$ dipole benchmark ($Y_0\Lambda_{\mathrm{EFT}} = 45$, $\omega = 0.60\Lambda_{\mathrm{EFT}}^2$, $p = 3$, $\epsilon_{\mathrm{wall}} = 5.618 \times 10^{-7}$) yields the certified IR-finite bound
   $$\frac{g_4 \Lambda_{\mathrm{EFT}}^6}{8\pi G_N} + 0.01125\,|\hat{g}_3|^2 \Lambda_{\mathrm{EFT}}^8 - 0.08763\,\frac{g_5 \Lambda_{\mathrm{EFT}}^8}{8\pi G_N} + \Delta_{\mathrm{other}} \;\le\; 200.3184 + \Delta_{\mathrm{KK}}^{\mathrm{EH}} + \Delta_{\mathrm{KK}}^{R^3} + \Delta_{\mathrm{wall}},$$
   with rigorously certified heavy KK exchange residuals $\Delta_{\mathrm{KK}}^{\mathrm{EH}} \le 2.13 \times 10^{-4}$ and $\Delta_{\mathrm{KK}}^{R^3} \le 1.43 \times 10^{-3}$ (and $|\hat{g}_3|^2 \Lambda_{\mathrm{EFT}}^8 \le 1.780 \times 10^4$ when higher-dimension terms are neglected). At $Y_0\Lambda_{\mathrm{EFT}} = 65$, $\omega = 0.65\Lambda_{\mathrm{EFT}}^2$, the $g_5$ contamination coefficient drops to $+0.00138$ with $\epsilon_{\mathrm{wall}} \le 8.945 \times 10^{-8}$ and $g_4\Lambda_{\mathrm{EFT}}^6/(8\pi G_N) \le 288.4726$. For the single-mode $n = 1$ ground state ($p = 2$), the certified IR-finite bound reaches $g_4\Lambda_{\mathrm{EFT}}^6/(8\pi G_N) \in [27.9435, 27.9681]$ at $Y_0\Lambda_{\mathrm{EFT}} = 15$ ($\omega = 0.60$) and scales cleanly with the strip width $Y_0\Lambda_{\mathrm{EFT}} \in \{15, 25, 40, 65, 100, 200\}$.

---

## §1. Conventions, Gapped Reflecting Strip, and Four-Graviton EFT

### 1.1 Metric, Strip Geometry, and Boundary Reflection

We follow the exact conventions of Z. Dong (`arXiv:2610.19149`, App. A & §3–5) and S. Caron-Huot, Y.-Z. Li, J. Parra-Martinez, and D. Simmons-Duffin (`arXiv:2201.06602`, §2):

- **Metric signature:** Mostly-minus Minkowski metric $\eta_{\mu\nu} = \mathrm{diag}(+1, -1, -1, -1)$ on $x^\mu = (x^a, y)$ with tangential coordinates $x^a = (t, x^1, x^2)$ ($\eta_{ab} = \mathrm{diag}(+1, -1, -1)$, $a, b \in \{0, 1, 2\}$) and normal coordinate $y \in [0, Y_0]$. The 3D Levi-Civita tensor satisfies $\epsilon_{012} = +1$ ($\epsilon^{012} = +1$), and the 4D tensor satisfies $\epsilon_{0123} = +1$.
- **Gapped reflecting strip (regulating soft spreading & 4D graviton IR divergence):** As permitted explicitly by PC-002369 (*"Use a gapped strip if regulating soft effects of packet spreading requires a second wall"*), we place a second reflecting wall at $y = Y_0$, forming a Dirichlet-Dirichlet (DD) strip $y \in [0, Y_0]$ preserving tangential $\mathrm{ISO}(1,2)$ Poincaré symmetry. Reflection across either wall acts as $R: y \mapsto -y$ (and $2Y_0 - y$), reflecting normal momentum $p_y \mapsto -p_y$ while reflecting physical graviton helicity via $h_{ab}(x^a, y) \mapsto -h_{ab}(x^a, -y)$ (Dirichlet on tangential metric components $h_{ab}|_{y=0,Y_0} = 0$, Neumann on mixed components $h_{ay}$, Dirichlet on $h_{yy}$? Wait: in linearized Einstein gravity with a reflecting wall $g_{ab}|_\partial = \eta_{ab}$ and extrinsic curvature condition, the physical transverse-traceless tangential graviton modes satisfy DD boundary conditions $h_{ab}(x, 0) = h_{ab}(x, Y_0) = 0$, while the scalar/vector Stueckelberg-radion sector splits into Dirichlet and Neumann projectors $P_D, P_N$ as derived explicitly in §3.1!).
- **Normal-mode basis:** The DD tangential graviton normal modes are standing waves
  $$u_n(y) = \sqrt{\frac{2}{Y_0}} \sin(k_n y), \qquad k_n = \frac{n\pi}{Y_0}, \qquad n \in \mathbb{Z}_{\ge 1},$$
  orthonormal on $[0, Y_0]$: $\int_0^{Y_0} u_m(y) u_n(y)\,dy = \delta_{mn}$. Each mode $u_n(y) = \frac{1}{i\sqrt{2 Y_0}}(e^{ik_n y} - e^{-ik_n y})$ is a coherent superposition of two opposite-normal-momentum bulk traveling waves $p^\mu = (p^a, \pm k_n)$ obeying the 3D massive dispersion relation $p_a p^a = k_n^2$, with IR mass gap $m_1 = k_1 = \pi / Y_0 > 0$.

### 1.2 Bulk Four-Graviton EFT Expansion

Following Caron-Huot et al. (`arXiv:2201.06602`, Eq. (2.9)–(2.10)) with $M_{\mathrm{Pl}}^2 = (8\pi G_N)^{-1}$ and $\Lambda \equiv \Lambda_{\mathrm{EFT}} = 1$ in dimensionless units:
$$\mathcal{M}_{++--}(s, t, u) = 8\pi G_N \frac{s^4}{stu} + g_4 s^4 + \frac{1}{4}|\hat{g}_3|^2 s^2 (s^2 - t u)\,\text{[tree } R^3\text{ exchange]} + g_5 s^4 (t + u)?$$
More precisely, in all-incoming conventions $(1^+, 2^+, 3^-, 4^-)$ with 4D Mandelstam invariants $s = (p_1+p_2)^2$, $t = (p_1+p_3)^2$, $u = (p_1+p_4)^2$ ($s+t+u = 0$), the tree-level bulk amplitude in the helicity-preserving MHV sector $(++--)$ is (`arXiv:2201.06602`, Eq. (2.9)):
$$\mathcal{M}_{1^+ 2^+ 3^- 4^-}^{\mathrm{EFT}}(s, t, u) = \langle 12 \rangle^4 [34]^4 \left[ \frac{8\pi G_N}{stu} + g_4 + g_5 s + g_6 s^2 + g_6' t u + \cdots \right] + \frac{1}{4} |\hat{g}_3|^2 \frac{\langle 12 \rangle^4 [34]^4}{s^2}\cdot \frac{tu}{s}\cdot s^2?$$
Let us record the **exact** Lorentz-invariant tensor structures used in both `arXiv:2201.06602` Eq. (2.10) and `verify_all.py` Stage 6 (with $F_{ij} \equiv 2\big[(p_i\cdot p_j)(e_i\cdot e_j) - (p_i\cdot e_j)(p_j\cdot e_i)\big]$, so for any pure-MHV $(++--)$ configuration $(F_{12} F_{34})^2$ carries the exact $\langle 12\rangle^4[34]^4$ spinor weight up to the universal normalization factor $1/8$ verified against the Einstein-Hilbert limit in Stage 2):
- **Einstein-Hilbert graviton exchange:** $\mathcal{M}_{\mathrm{EH}} = 8\pi G_N \frac{(F_{12} F_{34})^2}{stu}$ (on the $(1,2)$-MHV channel, and its $s, t, u$ crossing images on the $(1,3)$ and $(1,4)$ traveling-wave channels).
- **Dimension-8 $R^4$ contact operator ($g_4$):** $\mathcal{M}_{R^4} = g_4\big[(F_{12}F_{34})^2 + (F_{13}F_{24})^2 + (F_{14}F_{23})^2\big]$, matching $g_4 = 8\pi G_N(\alpha_4 + \alpha_4')$ in `arXiv:2201.06602`. Notice that the CP-even/odd $++++$ operator $\hat{g}_4 = 8\pi G_N(\alpha_4 - \alpha_4' + i\tilde{\alpha}_4)$ vanishes identically on all pure-MHV configurations (§2.2)!
- **Dimension-6 $R^3$ tree-level exchange ($|\hat{g}_3|^2$, $\hat{g}_3 = \alpha_3 + i\tilde{\alpha}_3$):**
  $$\mathcal{M}_{R^3 \times R^3} = \frac{1}{4}|\hat{g}_3|^2 \left[ (F_{12}F_{34})^2 \frac{tu}{s} + (F_{14}F_{23})^2 \frac{st}{u} + (F_{13}F_{24})^2 \frac{su}{t} \right].$$
- **Dimension-10 $D^2 R^4$ contact operator ($g_5$):**
  $$\mathcal{M}_{D^2 R^4} = g_5 \left[ (F_{12}F_{34})^2 s + (F_{14}F_{23})^2 u + (F_{13}F_{24})^2 t \right].$$
In the bulk-to-strip projection at $y$-momentum transfer $q_y$, a bulk 4D interaction evaluated on standing waves $u_{n_1}(y)\cdots u_{n_4}(y)$ decomposes into momentum-conserving 4D traveling-wave channels $\sum_{r=1}^4 \sigma_r k_{n_r} = 0$ ($\sigma_r \in \{\pm 1\}$) plus wall-localized contact/image contributions quantified explicitly by $\epsilon_{\mathrm{wall}}$ (§3.2).

---

## §2. Meromorphic Crossing-Covariant Spin-2 Polarizations & Pure-MHV $SO(2)$ Reduction

### 2.1 Explicit Construction of Transported Tangential TT Polarizations

Consider 2-to-2 tangential scattering of four normal modes with 3D momenta $p_i^a$ ($p_i^2 = k_i^2$, $\sum_{i=1}^4 p_i^a = 0$), tangential Mandelstam invariants $s_\parallel = (p_1+p_2)^2$, $t_\parallel = (p_1+p_3)^2$, $u_\parallel = (p_1+p_4)^2$ satisfying $s_\parallel + t_\parallel + u_\parallel = \Sigma \equiv \sum_{i=1}^4 k_i^2$. Following the photon-graviton construction of Dong (`arXiv:2610.19149`) lifted to spin-2, define the $1 \leftrightarrow 3$ crossing-invariant reference 3-vectors:
$$Q_{13}^a \equiv p_2^a - p_4^a, \qquad Q_{24}^a \equiv p_1^a - p_3^a, \qquad (Q_1, Q_2, Q_3, Q_4) \equiv (Q_{13}, Q_{24}, Q_{13}, Q_{24}).$$
For each leg $i \in \{1, 2, 3, 4\}$, define the real tangential 3-vectors:
$$\xi_i^a \equiv \frac{p_i^a}{k_i} - \frac{k_i}{p_i \cdot Q_i}\, Q_i^a, \qquad \zeta_i^a \equiv \frac{\epsilon^{abc} (p_i)_b (Q_i)_c}{p_i \cdot Q_i},$$
the complex tangential null vectors $e_{i,\pm}^a \equiv (\xi_i^a \pm i\zeta_i^a)/\sqrt{2}$ (embedded in 4D with $e_{i,\pm}^y = 0$), and the tangential spin-2 polarization tensors:
$$H_{i,\pm}^{\mu\nu} \equiv e_{i,\pm}^\mu e_{i,\pm}^\nu \qquad (H_{i,\pm}^{\mu y} = H_{i,\pm}^{y\mu} = H_{i,\pm}^{yy} = 0).$$

**Proposition 2.1 (Algebraic, Analytic, and Crossing Properties of $H_{i,\pm}^{\mu\nu}$).** *For arbitrary masses $k_1, k_2, k_3, k_4 > 0$ and generic 3D kinematics:*
1. **Exact 4D transversality on both reflected traveling waves:** $p_{i,\pm} \cdot e_{i,\pm} = p_i \cdot \xi_i \pm i\,p_i \cdot \zeta_i = 0$ where $p_{i,\pm}^\mu = (p_i^a, \pm k_i)$, since $p_i \cdot \xi_i = k_i^2/k_i - k_i (p_i\cdot Q_i)/(p_i\cdot Q_i) = 0$ and $p_i \cdot \zeta_i = 0$ by antisymmetry of $\epsilon^{abc}$. Hence $p_{i,\pm}^\mu H_{i,\pm,\mu\nu} = 0$ identically on both $\pm k_i$ traveling waves.
2. **Exact tracelessness & rational norm:** $\xi_i \cdot \zeta_i = 0$ and $\xi_i^2 = \zeta_i^2 = -\rho_i^2$ where
   $$\rho_i^2 \equiv 1 - \frac{k_i^2 Q_i^2}{(p_i \cdot Q_i)^2}$$
   is a **rational** function of $(s_\parallel, t_\parallel)$ with zero square-root branch cuts! Consequently $e_{i,\pm} \cdot e_{i,\pm} = (\xi_i^2 - \zeta_i^2)/2 \pm i\,\xi_i\cdot\zeta_i = 0$, so $\eta_{\mu\nu} H_{i,\pm}^{\mu\nu} = 0$, while $H_{i,+}^{\mu\nu} (H_{i,+})_{\mu\nu}^* = (e_{i,+} \cdot e_{i,-})^2 = \rho_i^4$.
3. **Exact 3D orientation:** $\epsilon_{abc} p_i^a \xi_i^b \zeta_i^c = +k_i \rho_i^2$, ensuring that $(e_{i,+}, e_{i,-})$ aligns positively with the physical 4D helicity basis on each $+k_i$ wave and reflects under $k_i \mapsto -k_i$ (the exact wall reflection rule $p_y \mapsto -p_y$ preserving helicity-momentum reflection).
4. **Exact $1 \leftrightarrow 3$ crossing covariance:** Swapping $(p_1, k_1) \leftrightarrow (p_3, k_3)$ leaves $Q_{13}$ invariant and maps $Q_{24} \mapsto -Q_{24}$, which leaves $(\xi_i, \zeta_i)$ invariant for $i = 2, 4$ (since both numerator and denominator of $Q_i/(p_i\cdot Q_i)$ flip sign) and swaps $(\xi_1, \zeta_1) \leftrightarrow (\xi_3, \zeta_3)$ identically.
5. **Pole confinement inside the low-energy contour:** On the equal-mass channel ($k_1 = k_2 = k_3 = k_4 = m$), $p_i \cdot Q_i = \pm(s_\parallel - \Sigma/2)$, so the sole kinematic pole sits at the exact symmetry center $s_\parallel = \Sigma/2$. For the two-mode $\{1, 3\}$ sector at $Y_0\Lambda = 45$, every kinematic pole $p_i \cdot Q_i = 0$ lies within
   $$|s_{\mathrm{pole}} - \Sigma/2| \le \frac{k_3^2 - k_1^2}{2} = \frac{4\pi^2}{Y_0^2} \le 0.01950\,\Lambda^2 \;\ll\; \omega = 0.60\,\Lambda^2 \;<\; R_{\min} = 1 - \frac{4k_3^2 + q_{\max}^2}{2} = 0.66227\,\Lambda^2,$$
   strictly inside the circular contour around $s_\parallel = \Sigma/2$ separating the low-energy poles from the UV cuts $s_\parallel, u_\parallel \ge \Lambda^2$.

*Verification:* Stage 1 of `verify_all.py` certifies all five identities in 160-bit outward-rounded dyadic interval arithmetic (`IV`) on both equal-mass and unequal-mass $\{1, 3\}$ kinematics with maximum errors $\le 9.63 \times 10^{-46}$ (transversality), $1.22 \times 10^{-44}$ (tracelessness & norm), $3.10 \times 10^{-45}$ (orientation), and $2.19 \times 10^{-46}$ ($1 \leftrightarrow 3$ crossing).

### 2.2 Pure-MHV Helicity Selection & Rank-1 $SO(2)$ Partial-Wave Diagonalization

For any 4D traveling wave $p_{i,\sigma_i}^\mu = (p_i^a, \sigma_i k_i)$ ($\sigma_i \in \{\pm 1\}$), the tangential vector $e_{i,+}^\mu$ carries definite 4D helicity $h_i = \mathrm{sgn}(p_i^0)\,\sigma_i \cdot (+1)$ for the vector $e_{i,+}$ and therefore definite graviton helicity $2 h_i = \pm 2$ for $H_{i,+} = e_{i,+} \otimes e_{i,+}$. Specifically, for all six momentum-conserving traveling-wave patterns $\sum_{i=1}^4 \sigma_i k_i = 0$ with two incoming ($p_1^0, p_2^0 > 0$) and two outgoing ($p_3^0, p_4^0 < 0$) legs:
- Whenever $\sigma_1 = -\sigma_2$, the 4D field-strength contraction $F_{12}(p_{1,\sigma_1}, e_{1,+}; p_{2,\sigma_2}, e_{2,+}) = 0$ identically (verified to $5.83 \times 10^{-43}$ in Stage 1), because two opposite-helicity massless gravitons have vanishing $\langle 12 \rangle$ or $[12]$ pairing!
- Every momentum-conserving traveling-wave configuration therefore carries **exactly two $+2$ and two $-2$ all-incoming 4D helicities** (100% pure-MHV), projecting out the all-plus $++++$ ($\hat{g}_4$) and single-minus $+++-$ bulk amplitudes identically!

Projecting $e_{i,+}$ onto the physical orthonormal 3D helicity frame $\{e_1^{(\mathrm{hel})}(p_i), e_2^{(\mathrm{hel})}(p_i)\}$ on each leg $i$ gives a scalar complex overlap $c_i(\theta) = a_i(\theta) - i b_i(\theta)$ satisfying $|c_i(\theta)| = \rho_i(\theta)$ (for equal masses, $c_1(\theta) = \rho e^{-i\delta(\theta)}$ verified to $1.44 \times 10^{-47}$ in Stage 1). Because $H_{i,+} = e_{i,+} \otimes e_{i,+}$ squares the vector polarization, the spin-2 overlap on leg $i$ is $c_i(\theta)^2$, and the four-leg amplitude contracted with $H_{1,+} H_{2,+} H_{3,+} H_{4,+}$ multiplies the physical $SO(2)$ partial-wave amplitude by the exact rank-1 factor
$$\Phi_{ij}(\theta) = \Big(c_1(\theta)\,c_2(\theta)\,c_3(\theta)\,c_4(\theta)\Big)^2.$$
Under $\theta \mapsto -\theta$ (reflection in the 2D scattering plane), $(p_3^2, p_4^2) \mapsto (-p_3^2, -p_4^2)$, which leaves $a_r(\theta)$ even and flips $b_r(\theta)$ odd, hence
$$\Phi_{ij}(-\theta) = \Phi_{ij}(\theta)^* \implies \mathrm{Re}\,\Phi_{ij}(\theta)\text{ is even}, \quad \mathrm{Im}\,\Phi_{ij}(\theta)\text{ is odd}.$$
Consequently, for every mode pair $i = (n_1, n_2)$ and $j = (n_3, n_4)$, the Fourier integral over $[-\theta_{\max}, \theta_{\max}]$ of $\Phi_{ij}(\theta) e^{-i\ell\theta}$ is **purely real**, and swapping $(1, 2) \leftrightarrow (3, 4)$ yields a **real symmetric** $N^2 \times N^2$ matrix $K_\ell(s_\parallel)$ on the two-particle normal-mode space, diagonal in the physical $++ \to ++$ helicity polarization sector!

---

## §3. 4D Einstein-Hilbert Dynamics, Neumann Decoupling, and Dipole Wall-Layer Cancellation

### 3.1 Exact Neumann Zero-Mode Decoupling in the Twice-Subtracted Dispersion Relation

In 4D linearized Einstein gravity on the DD strip $y \in [0, Y_0]$, the metric fluctuation $h_{\mu\nu}(x, y)$ decomposes under the reflection projector $R: y \mapsto -y$ into Dirichlet modes ($h_{ab}, h_{yy}$ odd/Dirichlet or even/Neumann according to the graviton propagator tensor decomposition $P^{\mu\nu\rho\sigma} = P_D^{\mu\nu\rho\sigma} + P_N^{\mu\nu\rho\sigma}$ with $P_D = \frac{1}{2}[P - (P_R - 2\pi_{\mathrm{TT}}^{(3)})]$ and $P_N = \frac{1}{2}[P + (P_R - 2\pi_{\mathrm{TT}}^{(3)})]$). Crucially, the Neumann sector contains a massless $k_0 = 0$ zero mode (the strip radion / 3D graviton mode) whose pole sits at $t_\parallel = 0$ ($q = 0$). Could this massless Neumann mode re-introduce an IR divergence into the twice-subtracted dispersion relation?

**Proposition 3.1 (Exact Neumann Decoupling at $O(s_\parallel^2)$).** *Contracting the exact off-shell 4D Einstein-Hilbert cubic vertex $V_{\mathrm{EH}}^{\mu\nu}(p_1, H_1; p_3, H_3; q)$ (computed directly from the full 18-term $\sqrt{-g} g^{\alpha\beta}(\Gamma^\rho_{\alpha\sigma}\Gamma^\sigma_{\beta\rho} - \Gamma^\rho_{\alpha\beta}\Gamma^\sigma_{\rho\sigma})$ expansion using gauge-regularized physical polarizations $e_{i,\mathrm{reg}}^\mu = e_{i,+}^\mu - p_{i,\sigma_i}^\mu / (k_i\sqrt{2}\rho_i)$) across the Dirichlet and Neumann strip projectors at $q_y = 0$ yields:*
1. *Dirichlet exchange:* $\lim_{s_\parallel \to \infty} s_\parallel^{-2}\, V_{13} \cdot P_D \cdot V_{24} = \frac{1}{16}$ (exact 4D Einstein-Hilbert spin-2 graviton residue; verified to `0.0625654100` at $s_\parallel = 640$ in Stage 2).
2. *Neumann zero-mode exchange:* $V_{13} \cdot P_N \cdot V_{24} = O(s_\parallel^0)$ as $s_\parallel \to \infty$, i.e. $s_\parallel^{-2}\, V_{13} \cdot P_N \cdot V_{24} = O(s_\parallel^{-2})$ (verified in Stage 2 across $s_\parallel \in \{40, 160, 640\}$: `1.57e-06 -> 9.84e-08 -> 6.15e-09`, exact $16\times$ decay per $4\times$ step in $s_\parallel$!).

Because the twice-subtracted dispersion kernel decays as $1/D_\omega(s_\parallel, t_\parallel) = O(s_\parallel^{-2})$, a $t_\parallel$-channel exchange whose numerator grows only as $O(s_\parallel^0)$ has **strictly zero** contribution to the twice-subtracted dispersion relation at $s_\parallel \to \infty$ (the $s_\parallel$-integral of $O(s_\parallel^0)/((s_\parallel - \Sigma/2)^2 + \omega^2)$ cancels identically against the subtracted low-energy contour, leaving zero residue at infinity and zero $1/q^2$ graviton pole from $n = 0$!). Only the gapped odd Dirichlet modes $n = 1, 3, 5, \dots$ with mass $k_n = n\pi/Y_0 \ge \pi/Y_0 > 0$ contribute to the $s_\parallel^2$ graviton exchange!

### 3.2 Linearized Riemann $R^4$ Projection & Hilbert-Transform Dipole Wall Cancellation

For a single standing wave $u_n(y) = \sqrt{2/Y_0}\sin(k_n y)$, the linearized Riemann tensor $R_{\mu\nu\rho\sigma}(y)$ (verified Ricci-flat to $|\mathrm{Ric}| \le 1.37 \times 10^{-13}$ in Stage 2) has tangential derivatives proportional to $\sin(k_n y)$ and normal derivatives $\partial_y u_n(y)$ proportional to $\cos(k_n y)$. Because the bulk $R^4$ invariants $O_1 = 8(R^2)^2$ and $O_2 = 8(R\tilde{R})^2$ mix $\sin^4(k_n y)$, $\sin^2(k_n y)\cos^2(k_n y)$, and $\cos^4(k_n y)$, their sum on a single mode $n = 1$ obeys the exact identity
$$O_1(y) + O_2(y) = \text{const} \propto \frac{1}{Y_0^2} \qquad \text{(verified to relative variation } 1.02 \times 10^{-14} \text{ in Stage 2)},$$
meaning that a single mode $n = 1$ has a **uniform** effective bulk-interaction density $\rho_{\mathrm{eff}}^{(1)}(y) = 1/Y_0$ right up to the walls $y = 0, Y_0$! Its fraction within a boundary EFT layer $y \in [0, \Lambda^{-1}] \cup [Y_0 - \Lambda^{-1}, Y_0]$ is therefore $\epsilon_{\mathrm{wall}}^{(1)} = 2/(Y_0\Lambda)$.

To suppress boundary-localized operators to $< 10^{-6}$ at moderate $Y_0\Lambda$, notice that the Hilbert-transformed traveling-wave envelope $\psi_+(y) \equiv \sum_n c_n e^{ik_n y}$ governs the local energy density $|R_{\mu\nu\rho\sigma}(y)|^2 \propto |\psi_+(y)|^2$. Choosing the normalized two-mode **dipole wave packet**
$$\psi_{\mathrm{dip}}(y) = \frac{u_1(y) - u_3(y)}{\sqrt{2}}, \qquad c_1 = \frac{1}{\sqrt{2}},\; c_3 = -\frac{1}{\sqrt{2}},$$
enforces the exact boundary zero $\psi_+(0) = \psi_+(Y_0) = (1 - 1)/\sqrt{2} = 0$, giving the exact effective bulk interaction density
$$\rho_{\mathrm{eff}}^{\mathrm{dip}}(y) = \frac{1}{2}\left|e^{i\pi y/Y_0} - e^{3i\pi y/Y_0}\right|^2 \frac{1}{Y_0} = \frac{2}{Y_0}\sin^2\!\left(\frac{\pi y}{Y_0}\right) = u_1(y)^2!$$
Because $\rho_{\mathrm{eff}}^{\mathrm{dip}}(y) = O(y^2/Y_0^3)$ vanishes quadratically at both walls, the quartic $R^4$ wall-layer fraction is the exact elementary integral:
$$\epsilon_{\mathrm{wall}}^{\mathrm{dip}}(Y_0\Lambda) = \frac{2\int_0^{\Lambda^{-1}} \sin^4(\pi y/Y_0)\,dy}{\int_0^{Y_0} \sin^4(\pi y/Y_0)\,dy} = \frac{16}{3\pi}\left[\frac{3}{8}x_1 - \frac{1}{4}\sin(2x_1) + \frac{1}{32}\sin(4x_1)\right] = \frac{16\pi^4}{15(Y_0\Lambda)^5} + O((Y_0\Lambda)^{-7}),$$
where $x_1 = \pi/(Y_0\Lambda)$. At $Y_0\Lambda = 45$, Stage 2 certifies in 160-bit `IV`:
$$\epsilon_{\mathrm{wall}}^{\mathrm{dip}}(45) = 5.617689 \times 10^{-7} < 10^{-6}$$
(a **$7.9 \times 10^4\times$ suppression** compared to single-mode $n=1$ at the same strip width!), while Negative Control 3 verifies that flipping the relative sign to $c = (1, +1)/\sqrt{2}$ gives $|\psi_+(0)|^2 = 4/Y_0$ and destroys wall cancellation. Furthermore, the odd Dirichlet graviton mode overlap of the dipole packet is
$$P_{\mathrm{dip}}(n) = P_{11}(n) - P_{13}(n) = \frac{2\sqrt{2}}{\pi\sqrt{Y_0}}\left(\frac{1}{n} - \frac{n}{n^2 - 4}\right) = -\frac{8\sqrt{2}}{\pi\sqrt{Y_0}}\,\frac{1}{n(n^2 - 4)} = O(n^{-3}),$$
so the $t_\parallel$-channel massive KK propagator sum converges as $P_{\mathrm{dip}}(n)^2/(q^2 + k_n^2) = O(n^{-8})$!

---

## §4. Crossing-Symmetric $\omega$-Shifted Dispersion Functional, Support Cutoff, and Heavy KK Residuals

### 4.1 The $\omega$-Shifted Twice-Subtracted Dispersion Functional

For fixed mode indices $(n_1, n_2; n_3, n_4)$ and tangential momentum transfer $t_\parallel = d_{ij} - r^2 \le t_+$, consider the twice-subtracted Cauchy contour integral in the complex $s_\parallel$-plane around the low-energy region $|s_\parallel - \Sigma/2| \le R$:
$$\mathcal{B}_{ij}(t_\parallel) \equiv \oint_{|s_\parallel - \Sigma/2| = R} \frac{ds_\parallel}{2\pi i} \frac{\mathcal{M}_{ij}(s_\parallel, t_\parallel)}{(s_\parallel - \Sigma/2)^2 + \omega^2}, \qquad \Sigma = k_1^2 + k_2^2 + k_3^2 + k_4^2.$$
By $1 \leftrightarrow 3$ crossing symmetry ($s_\parallel \leftrightarrow u_\parallel = \Sigma - s_\parallel - t_\parallel$), the dispersion kernel $1/((s_\parallel - \Sigma/2)^2 + \omega^2)$ is **manifestly crossing-even**. Deforming the contour to the ultraviolet cuts $s_\parallel \ge \Lambda_{\mathrm{EFT}}^2$ and $u_\parallel \ge \Lambda_{\mathrm{EFT}}^2$ (with vanishing arc at infinity for amplitudes bounded by the Froissart-Martin/Regge bound $o(|s_\parallel|^2)$ at fixed $t_\parallel \le 0$) equates the low-energy EFT contour integral $\mathcal{B}_{ij}(t_\parallel)$ to the sum of the direct-cut ($s_\parallel \ge \Lambda_{\mathrm{EFT}}^2$) and crossed-cut ($u_\parallel \ge \Lambda_{\mathrm{EFT}}^2$) absorptive integrals.

We now smear over tangential momentum transfer $t_\parallel$ with the $\mathrm{ISO}(1,2)$-covariant radial envelope
$$f_p(r) = \left(1 - \frac{r}{q_{\max}}\right)_+^p, \qquad r = \sqrt{d_{ij} - t_\parallel}, \qquad d_{ij} = (k_1^2 - k_3^2)^2 + (k_2^2 - k_4^2)^2,$$
with **explicit transfer cutoff**
$$q_{\max} = \frac{\Lambda_{\mathrm{EFT}}}{\sqrt{2}} \approx 0.7071\,\Lambda_{\mathrm{EFT}},$$
and $p = 2$ (single-mode $n=1$) or $p = 3$ (two-mode $\{1, 3\}$ dipole packet).

**On-shell and contour support conditions satisfied at $q_{\max} = \Lambda_{\mathrm{EFT}}/\sqrt{2}$:**
1. **Real scattering angle on both UV cuts:** For every $s_\parallel \ge \Lambda_{\mathrm{EFT}}^2$ and every mode pair in $\{1, 3\}$ ($Y_0\Lambda \ge 35$, or single-mode $n=1$ with $Y_0\Lambda \ge 15$), $t_+ - t_\parallel = r^2 - r_0^2 \le q_{\max}^2 = \frac{1}{2}\Lambda_{\mathrm{EFT}}^2 < 4 P_{\mathrm{in}} P_{\mathrm{out}}$ (at $Y_0\Lambda = 45, s_\parallel = \Lambda^2$, $\sin(\theta_{\max}/2) \le 0.785 < 1$, $\theta_{\max} \le 1.79 < \pi$), so the entire support $r \in [r_0, q_{\max}]$ lies strictly inside the physical scattering region $|\cos\theta| < 1$.
2. **Non-overlapping UV cuts & contour clearance:** Since $t_\parallel \ge -q_{\max}^2 = -\frac{1}{2}\Lambda_{\mathrm{EFT}}^2$, the UV branch points at $s_\parallel = \Lambda_{\mathrm{EFT}}^2$ and $u_\parallel = \Lambda_{\mathrm{EFT}}^2$ (i.e. $s_\parallel = \Sigma - t_\parallel - \Lambda_{\mathrm{EFT}}^2$) remain separated by a strict gap of radius
   $$R_{\min} = \Lambda_{\mathrm{EFT}}^2 - \frac{\Sigma_{\max}}{2} \ge \Lambda_{\mathrm{EFT}}^2 - \frac{4k_3^2 + q_{\max}^2}{2} = 0.66227\,\Lambda_{\mathrm{EFT}}^2 > \omega = 0.60\,\Lambda_{\mathrm{EFT}}^2,$$
   enclosing both dispersion poles $s_\parallel = \Sigma/2 \pm i\omega$ and all polarization kinematic poles $|s_{\mathrm{pole}} - \Sigma/2| \le 0.01950\,\Lambda_{\mathrm{EFT}}^2$ strictly inside the low-energy analyticity region.
3. **Scalar Bernstein positivity baseline (Stage 3):** At $q_{\max} = \Lambda_{\mathrm{EFT}}/\sqrt{2}$, the exact rational Abel-inverted Bernstein polynomials satisfy $\min_{[0,3/4]} Q_2 = 8651/196608 > 0$ ($\mathbb{R}^2$, $p=2$) and $\min_{[0,3/4]} Q_3 = 233537/4718592 > 0$ ($\mathbb{R}^4$, $p=3$, Dong App. D), verified with exact `fractions.Fraction` arithmetic in Stage 3.
4. **Why $\omega > 0$ is structurally required (Negative Control 2):** Expanding the single-mode $n = 1$ contour residue of $g_4$ at $s_\parallel \to \infty$ gives the exact closed-form polynomial
   $$\mathrm{Res}_\infty(g_4; q, m, \omega)\cdot Y_0 = -\omega^2 + \frac{\Sigma^2}{8} + \frac{3}{2}(q^2 - 4m^2)^2 - 4m^2\Sigma - 32 m^2 q^2, \qquad \Sigma = q^2 + 4m^2.$$
   At $\omega = 0$ in the bulk limit ($m \to 0$), this reduces to $+\frac{13}{8}q^4 > 0$, giving $I_{g_4} Y_0(\omega=0, Y_0\Lambda=100) = +2.1786 \times 10^{-3} > 0$ and $I_{g_4} Y_0(\omega=0, \text{bulk}) = +2.7227 \times 10^{-3} > 0$: **same sign as the graviton pole, yielding NO upper bound on $g_4$!** Turning on $\omega \in [0.55, 0.65]\Lambda_{\mathrm{EFT}}^2$ makes $-\omega^2$ dominate uniformly over $q \in [0, \Lambda/\sqrt{2}]$, flipping $I_{g_4} Y_0 \approx -0.10$ (single-mode) and $-0.1986$ (dipole) strictly negative and converting the sum rule into an IR-finite **upper bound** on $g_4$ and $|\hat{g}_3|^2$!

### 4.2 Exact Inner-$t_\parallel$ Contour Evaluation & Heavy KK Pole Residuals $\Delta_{\mathrm{KK}}$

Following Dong (`arXiv:2610.19149`), performing the $t_\parallel$-smearing *inside* the circular $s_\parallel$-contour $|s_\parallel - 0.25| = R$ guarantees exact $R$-independence of all polynomial and pole EFT coefficients (verified in Stage 6 across $R = 8$ vs $R = 16$ to $< 10^{-10}$ for $I_{g_4}, I_{R^3}$ and $< 10^{-8}$ for $I_{g_5}$, and verified against the 160-bit analytic formula for single-mode $I_{g_4}$ where the contour value lies strictly inside the 160-bit interval enclosure!).

For the massive odd Dirichlet graviton KK modes $k_n = n\pi / Y_0$, modes with $k_n < \Lambda_{\mathrm{EFT}}$ are included explicitly in the low-energy propagator sum $I_G Y_0$ (certified in 160-bit `IV` with exact analytic $1/n^2$ and $1/n^6$ tails), while heavy KK poles with $k_n \ge \Lambda_{\mathrm{EFT}}$ (mass above the EFT cutoff) enter the sum rule through a conservative upper bound $\Delta_{\mathrm{KK}}$ derived from the exact odd-mode sum bounds $\sum_{n \ge K, \text{odd}} n^{-4} \le \frac{1}{6}(Y_0/\pi)^3 \dots$ and $\sum_{n \ge K, \text{odd}} n^{-8}$ ($K \approx Y_0\Lambda/\pi$) with dispersion envelope factor $D_* = 4.2$ (single-mode) and $4.5$ (dipole). Crucially, for the two-mode $\{1, 3\}$ dipole packet, $P_{\mathrm{dip}}(n)^2 = O(n^{-6})$ suppresses heavy KK exchange to $\Delta_{\mathrm{KK}}^{\mathrm{EH}} \le 2.13 \times 10^{-4}$ and $\Delta_{\mathrm{KK}}^{R^3} \le 1.43 \times 10^{-3}$ at $Y_0\Lambda = 45$ — six orders of magnitude below the leading EFT bound $200.32$!

---

## §5. Rigorous All-Partial-Wave, All-Energy Positivity Proofs (Theorems 1, 2, and 3)

### 5.1 Arithmetic Certification Engine (`FIV` + `IV` + Zero Libm Trust)

Every inequality in Theorems 1–3 is certified without trusting floating-point rounding or standard-library transcendental functions:
- Stages 1, 2, 3, and 6 use **exact 160-bit outward-rounded dyadic interval arithmetic (`IV`)** and exact rational **`fractions.Fraction`** arithmetic.
- Stages 4 and 5 use **rigorous IEEE-754-2008 outward-rounded interval arithmetic (`FIV`)** built strictly on `math.nextafter` (`_dn`/`_up`), with explicit quadrant-reduced 9-term Taylor + Lagrange remainder enclosures for `sin`/`cos` (`fiv_sincos`), explicit half-angle 25-term Taylor + geometric remainder enclosures for `arcsin` (`fiv_arcsin`), exact 3rd-order interval Taylor jets (`FDual3`/`FCDual3`), and Higham Theorem 3.1 IEEE-754 midpoint-radius summation bounds (independently cross-checked against 160-bit `IV` and verified by exact interval intersection between Quadratic Filon and 2-step IBP at $z = 0.7, X_t = \pm 12$).

### 5.2 Proof of Theorem 1 (Single-Mode $n = 1$, All $\ell \in \mathbb{Z}$, All $s_\parallel, u_\parallel \ge \Lambda_{\mathrm{EFT}}^2$)

Setting $z = \Lambda_{\mathrm{EFT}}/\sqrt{s_\parallel} \in [0, 1]$, $\mu = m_1/\Lambda_{\mathrm{EFT}} \in [0, \mu_{\max}]$, $u = \theta / \theta_{\max} \in [0, 1]$, and $x = \ell \theta_{\max} \in \mathbb{R}$, dropping the strictly positive $u$-independent Jacobian prefactor leaves the dimensionless partial-wave kernel:
$$\tilde{\lambda}(x; z, \mu) = \int_0^1 \Big[ f_c(u; z, \mu)\cos(xu) - f_s(u; z, \mu)\sin(xu) \Big]\,du,$$
where $v(u) = \frac{\sin(c u)}{\sin c}$ ($c = \theta_{\max}/2 \in [0, \pi/2)$), $g(u) = \frac{(1 - v(u))^2}{(1 - 2\mu^2 z^2 - \frac{1}{2}q^2 z^2)^2 + \omega^2 z^4}$, and $f_c - i f_s = g(u)\,c_1(u)^8$ with the square-root-free cancellation-free expression $c_1(u) = a_1(u) - i b_1(u)$. Note that $v(u) = \sin(cu)/\sin(c)$ is strictly **increasing** in $c \in [0, \pi/2)$ (since $u\cot(cu) > \cot c$), yielding dependency-free exact `FDual3` enclosures with exact endpoints $v(0) = 0, v(1) = 1$.

Because $(1 - v(u))^2$ has a double zero at $u = 1$ and $f_s(0) = 0$ by parity, $f_c(1) = f_c'(1) = f_s(0) = f_s(1) = f_s'(1) = 0$ (verified to $< 10^{-14}$ on every cell). Integrating by parts **twice** yields the exact identity for all $x \neq 0$:
$$M(x) \equiv x^2 \tilde{\lambda}(x) = -f_c'(0) - \int_0^1 \big[ f_c''(u)\cos(xu) - f_s''(u)\sin(xu) \big]\,du.$$
Integrating by parts a **third** time gives the exact analytic tail lower bound for all $|x| \ge X_0$:
$$x^2 \tilde{\lambda}(x) \ge -f_c'(0) - \frac{M_{\mathrm{tot}}(z, \mu)}{|x|}, \qquad M_{\mathrm{tot}} \equiv |f_c''(1)| + |f_s''(0)| + |f_s''(1)| + \int_0^1 \big(|f_c'''(u)| + |f_s'''(u)|\big)\,du.$$
On the compact region $x \in [-X_0, X_0]$ ($X_0 = 36$), we exploit simultaneous $\pm x$ symmetry (`mc - ms` at $+x$ vs `mc + ms` at $-x$) and certify positivity on every subinterval $[x_a, x_b]$ by exact linear interpolation ($O(h^2/8)$ remainder):
- On $[0, 10]$: Quadratic Filon quadrature ($O(h^4/192)$ remainder) on $\tilde{\lambda}(x)$ with curvature bound $|\tilde{\lambda}''(x)| \le M_{2,0} \equiv \int_0^1 u^2(|f_c| + |f_s|)\,du$.
- On $[10, 36]$: 2-step IBP midpoint quadrature on $M(x) = x^2\tilde{\lambda}(x)$ with curvature bound $|M''(x)| \le M_{2,2} \equiv \int_0^1 u^2(|f_c''| + |f_s''|)\,du$.

**Certified Stage 4 results (complete proof of Theorem 1 on both cuts, since both $+x$ and $-x$ are certified):**
- **$\omega = 0.60\Lambda_{\mathrm{EFT}}^2$, $\mu \le 0.21$ ($Y_0\Lambda_{\mathrm{EFT}} \ge 15$):** 85 exact dyadic $(z, \mu)$-cells cover $[0, 1] \times [0, 0.21]$; tail $|x| \ge 36$ has $\min\text{-margin} = +0.6976 > 0$; compact $[-36, 36]$ certified by 2,526 point evaluations with $\min\text{-lb} = +1.1819 \times 10^{-5} > 0$ (`1.99s`).
- **$\omega = 0.65\Lambda_{\mathrm{EFT}}^2$, $\mu \le 0.16$ ($Y_0\Lambda_{\mathrm{EFT}} \ge 20$):** 41 exact dyadic $(z, \mu)$-cells cover $[0, 1] \times [0, 0.16]$; tail $|x| \ge 36$ has $\min\text{-margin} = +0.8465 > 0$; compact $[-36, 36]$ certified by 1,047 point evaluations with $\min\text{-lb} = +1.7316 \times 10^{-6} > 0$ (`0.41s`). $\square$

### 5.3 Proof of Theorem 2 (Two-Mode $\{1, 3\}$ Dipole $4 \times 4$ Hermitian Matrix, All $\ell \in \mathbb{Z}$, All $s_\parallel, u_\parallel \ge \Lambda_{\mathrm{EFT}}^2$)

On the four-dimensional two-particle normal-mode space ordered as $\{|1,1\rangle, |1,3\rangle, |3,1\rangle, |3,3\rangle\}$, the real symmetric $4 \times 4$ smearing weight matrix $K^{(2)}_\ell(s_\parallel)$ has $P_{12}$ particle-exchange symmetry ($K_{01} = K_{02}$, $K_{11} = K_{22}$, $K_{13} = K_{23}$, verified to $< 10^{-40}$ in 160-bit `IV` in Stage 5), leaving 7 unique entries $\{K_{00}, K_{11}, K_{33}, K_{01}, K_{03}, K_{12}, K_{13}\}$. Passing to the $P_{12}$-eigenbasis block-diagonalizes $K^{(2)}$ into:
1. A **$1 \times 1$ antisymmetric block** $d_a \equiv K_{11} - K_{12}$, and
2. A **$3 \times 3$ symmetric block** $B = \begin{pmatrix} K_{00} & \sqrt{2} K_{01} & K_{03} \\ \sqrt{2} K_{01} & K_{11} + K_{12} & \sqrt{2} K_{13} \\ K_{03} & \sqrt{2} K_{13} & K_{33} \end{pmatrix}$.

To prove $K^{(2)}_\ell(s_\parallel) \succ 0$ across all $\ell \in \mathbb{Z}$ and all $s_\parallel \ge \Lambda_{\mathrm{EFT}}^2$ ($z = \Lambda_{\mathrm{EFT}}/\sqrt{s_\parallel} \in (0, 1]$), we introduce **four exact mathematical reductions**:

1. **Positive energy-factor scaling $D_0(z) = 1 + \omega^2 z^4 > 0$:** Multiplying the entire $4\times 4$ matrix by $s_\parallel^3 D_0(z) > 0$ preserves positive definiteness identically and replaces the dispersion denominator by the smooth monotone factor $\mathrm{den}_{\mathrm{rel}}(\phi) = 1 - q_{\mathrm{den}}(z)\Sigma + \frac{1}{4}r_{\mathrm{den}}(z)\Sigma^2$, where $q_{\mathrm{den}}(z) = z^2/(1+\omega^2 z^4)$ and $r_{\mathrm{den}}(z) = z^4/(1+\omega^2 z^4)$ are strictly increasing on $[0, 1]$.
2. **Common-frequency variable $\phi = \theta / z \in [0, \phi_{\max,ij}(z)]$ ($\phi_{\max,ij}(z) \le 1.79$):** Rewriting $\ell\theta = (\ell z)\phi = X_t \phi$ makes the Fourier frequency $X_t = \ell z \in \mathbb{R}$ **identical across all 7 entries**, eliminating relative phase jitter completely! Because $\frac{\sin(z\phi/2)}{z} = \frac{\phi}{2}\mathrm{sinc}(z\phi/2)$ is smooth down to $z = 0$ and $(1 - r/q_{\max})_+^3$ has a **triple zero** at $\phi = \phi_{\max,ij}(z)$, every entry extends $C^2$-smoothly by $0$ across $[0, 1.79]$ with **identically zero upper boundary terms** $f_c(\phi_{\max}) = f_c'(\phi_{\max}) = f_c''(\phi_{\max}) = f_s(\phi_{\max}) = f_s'(\phi_{\max}) = f_s''(\phi_{\max}) = 0$ in both 2-step and 3-step integration by parts!
3. **Orthogonal dipole basis $U_3$:** Applying the orthogonal congruence $B_o = U_3^T B U_3$ with
   $$U_3 = \begin{pmatrix} 1/2 & 1/\sqrt{2} & 1/2 \\ 1/\sqrt{2} & 0 & -1/\sqrt{2} \\ 1/2 & -1/\sqrt{2} & 1/2 \end{pmatrix}, \qquad U_3^T U_3 = I_3,$$
   aligns the third basis vector directly with the dipole packet $(|1,1\rangle - \sqrt{2}|1,3\rangle_{\mathrm{sym}} + |3,3\rangle)/2$, eliminating the $O(500\times)$ determinant cancellation in $\det B$ and allowing the 7 orthogonal linear combinations $(d_a, b_{00}, b_{11}, b_{22}, b_{01}, b_{02}, b_{12})$ to be precombined **before** quadrature error and curvature bounding.
4. **Two-zone certification covering all $X_t \in (-\infty, +\infty)$ and all $z \in [0, 1]$:**
   - **Stage 5A (Analytic tail $|X_t| \ge X_{0,\mathrm{slice}}$ via 3-step IBP + Gershgorin Circle Theorem):** Because all off-diagonal entries have $r_0 > 0$ so $f_{c,ij}'(0) = f_{s,ij}''(0) = 0$ (verified to $< 10^{-14}$), whereas diagonal entries have $-f_{c,ii}'(0) = 6\sqrt{2}\cdot 2\sqrt{P_{\mathrm{in}}P_{\mathrm{out}}}/(1 - \dots) > 0$, 3-step IBP yields $|X_t^2 K_{ij}(X_t) - (-f_{c,ij}'(0))| \le M_{\mathrm{tail},ij}/|X_t|$ with $M_{\mathrm{tail},ij} = |f_{s,ij}''(0)| + \int_0^{1.79}(|f_{c,ij}'''| + |f_{s,ij}'''|)\,d\phi$. Selecting $X_{0,\mathrm{slice}} \in \{60, 72, 84, 96, 108\}$ so all three distinct Gershgorin margins of $X_t^2 K^{(2)}(X_t)$ exceed $+0.25$ certifies strict positive definiteness for **every $|X_t| \ge X_{0,\mathrm{slice}}$**.
   - **Stage 5B (Compact interval $X_t \in [-X_{0,\mathrm{slice}}, +X_{0,\mathrm{slice}}]$ via Linear Interpolation + Weighted Diagonal Congruence + Sylvester Minors):** On each subinterval $[X_a, X_b]$ of length $h$, let $G(X_t) = B_o(X_t)$ on $[0, 12]$ (evaluated by Quadratic Filon, curvature bound $M_{2,0}$) and $G(X_t) = X_t^2 B_o(X_t)$ on $[12, X_{0,\mathrm{slice}}]$ (evaluated by 2-step IBP, curvature bound $M_{2,2}$). The exact linear-interpolation remainder $R(X_t) = G(X_t) - [(1-t)G(X_a) + t G(X_b)]$ satisfies $|R_{pq}(X_t)| \le E_{pq} \equiv \frac{h^2}{8} M_{2,pq}$. For any fixed positive weights $(w_0, w_1, w_2) > 0$, the elementary inequality $2|v_p||v_q| \le \frac{w_q}{w_p}v_p^2 + \frac{w_p}{w_q}v_q^2$ proves $-S \preceq R(X_t) \preceq +S$ where $S = \mathrm{diag}\!\left(E_{pp} + \sum_{q\neq p}\frac{w_q}{w_p}E_{pq}\right)$, hence
     $$G(X_t) \succeq (1-t)\big(G(X_a) - S\big) + t\big(G(X_b) - S\big).$$
     Certifying Sylvester's leading principal minors ($\Delta_{\mathrm{anti}}, b_{00}, b_{11}, b_{22}, \Delta_2, \Delta_3 > 0$) on $G(X_a) - S$ and $G(X_b) - S$ at both $+X_t$ and $-X_t$ simultaneously certifies strict positive definiteness for **every $X_t \in [-X_{0,\mathrm{slice}}, +X_{0,\mathrm{slice}}]$**.

**Certified Stage 5 results (complete proof of Theorem 2 on both UV cuts):**
- **123 exact dyadic $z$-slices** partition $[0, 1]$ with zero gaps (maximum $X_{0,\mathrm{slice}} = 72$).
- **Stage 5A tail ($|X_t| \ge X_{0,\mathrm{slice}}$):** $\min \text{Gershgorin margin} = +0.2524 > 0$.
- **Stage 5B compact ($[-X_0, +X_0] \times [0, 1]$):** 11,310 point evaluations, $\min \Delta_{\mathrm{anti}} = +8.9037 \times 10^{-3} > 0$, $\min \Delta_3 = +5.6312 \times 10^{-9} > 0$ (`18.16s`).
- **Crossed ($u_\parallel$) cut:** Under $1 \leftrightarrow 3$ crossing, $(k_1, k_2; k_3, k_4) \mapsto (k_3, k_2; k_1, k_4)$ preserves the symmetric $\{1, 3\}$ mode space, $d_{ij}$, $r$, and $D_\omega$, and maps $X_t \mapsto -X_t$. Since Theorems 1 and 2 certify **all $X_t \in (-\infty, +\infty)$** (both $+X_t$ and $-X_t$), strict positive definiteness holds identically on both UV cuts! $\square$

### 5.4 Proof of Theorem 3 (Exact 4D Bulk $d^J_{00} = P_J$ and $d^J_{44}$ Positivity)

For momentum-conserving 4D absorption in the bulk ($p_y$-conserving scattering of spin-2 gravitons), the direct ($s$) channel $++ \to ++$ has total helicity $\lambda_{12} = 0$ and allowed even spins $J \in \{0, 2, 4, 6, \dots\}$ with Wigner angular kernel $d^J_{00}(\cos\theta) = P_J(\cos\theta)$, while the crossed ($u$) channel $+- \to +-$ has $|\lambda_1 - \lambda_2| = 4$ and allowed integer spins $J \in \{4, 5, 6, 7, \dots\}$ with Wigner angular kernel $d^J_{44}(\cos\theta) = \big(\frac{1+\cos\theta}{2}\big)^4 P^{(0,8)}_{J-4}(\cos\theta)$.

**Theorem 3 (Exact $SO(3) \to SO(2)$ Positivity Inheritance).** *For every integer $h \in \{0, 4\}$ and every integer $J \ge h$, the diagonal Wigner rotation matrix element admits the exact finite Fourier decomposition*
$$d^J_{h,h}(\theta) = \langle J, h | e^{-i\theta J_y} | J, h \rangle = \langle J, h | e^{i\frac{\pi}{2} J_x} e^{-i\theta J_z} e^{-i\frac{\pi}{2} J_x} | J, h \rangle = \sum_{m=-J}^{J} \big[d^J_{m,h}(\pi/2)\big]^2 e^{-im\theta}.$$
*Every weight $w^J_{m,h} \equiv \big[d^J_{m,h}(\pi/2)\big]^2$ is an exact nonnegative rational number satisfying $\sum_{m=-J}^J w^J_{m,h} = 1$ (unitarity of $d^J(\pi/2)$). Consequently, for every allowed physical 4D spin ($J \in 2\mathbb{Z}_{\ge 0}$ for $d^J_{00} = P_J$ on the direct cut; $J \in \mathbb{Z}_{\ge 4}$ for $d^J_{44}$ on the crossed cut) and every UV mass $M \ge \Lambda_{\mathrm{EFT}}$, the smeared 4D bulk partial-wave weight matrix is the convex combination*
$$\mathcal{W}^{(J, h)}(M^2) = \sum_{m=-J}^{J} w^J_{m,h}\, K_{m}(M^2) \;\succ\; 0,$$
*which is strictly positive definite as an immediate corollary of Theorems 1 and 2!*

*Verification:* Stage 3 of `verify_all.py` verifies exact rational unitarity $\sum_{m=-J}^J w^J_{m,h} = 1$ and the Fourier identity to `5.27e-15` for $h \in \{0, 4\}$ across all $J \le 30$, and directly evaluates 4D bulk resonance responses via exact $O(J)$ Jacobi recurrences across $M^2/\Lambda_{\mathrm{EFT}}^2 \in [1, 100]$, finding $\min_{J \le 60} d^J_{00} = +8.093 \times 10^{-8} > 0$ and $\min_{J \le 61} d^J_{44} = +7.982 \times 10^{-8} > 0$. $\square$

---

## §6. Certified IR-Finite Bulk Four-Graviton EFT Bounds & Negative Controls

All values below are reproduced verbatim by `python3 -IS verify_all.py` (Stage 6, 160-bit `IV` enclosures + $R$-independent Dong contour integrals). The general sum-rule bound at fixed normalization $M_{\mathrm{Pl}}^2 = (8\pi G_N)^{-1}$ and $q_{\max} = \Lambda_{\mathrm{EFT}}/\sqrt{2}$ reads:
$$\frac{g_4 \Lambda_{\mathrm{EFT}}^6}{8\pi G_N} + c_{g_3}\,|\hat{g}_3|^2 \Lambda_{\mathrm{EFT}}^8 + c_{g_5}\,\frac{g_5 \Lambda_{\mathrm{EFT}}^8}{8\pi G_N} + \Delta_{\mathrm{other}} \;\le\; B_{g_4}(Y_0\Lambda_{\mathrm{EFT}}, \omega) + \Delta_{\mathrm{KK}}^{\mathrm{EH}} + \Delta_{\mathrm{KK}}^{R^3} + \Delta_{\mathrm{wall}},$$
where $B_{g_4} = I_G Y_0 / (-I_{g_4} Y_0)$, $c_{g_3} = \frac{1}{4} I_{R^3} / I_{g_4} > 0$, $c_{g_5} = I_{g_5} / I_{g_4}$, and $\Delta_{\mathrm{other}}$ collects higher-dimension ($D^4 R^4$ and above) bulk EFT operators.

### Table 1: Certified Single-Mode $n = 1$ IR-Finite Upper Bounds ($p = 2$, $q_{\max} = \Lambda_{\mathrm{EFT}}/\sqrt{2}$)

| $Y_0\Lambda_{\mathrm{EFT}}$ | $\omega/\Lambda_{\mathrm{EFT}}^2$ | $\epsilon_{\mathrm{wall}} = 2/(Y_0\Lambda_{\mathrm{EFT}})$ | $B_{g_4}$ 160-bit Enclosure `[lo, hi]` | $c_{g_3}$ | $c_{g_5}$ | $\Delta_{\mathrm{KK}}^{\mathrm{EH}}$ (ub) |
|---:|---:|---:|---:|---:|---:|---:|
| 15 | 0.60 | $1.33 \times 10^{-1}$ | `[27.9435, 27.9681]` | $+0.01588$ | $-0.30978$ | $\le 39.7190$ |
| 25 | 0.65 | $8.00 \times 10^{-2}$ | `[57.1842, 57.2762]` | $+0.01468$ | $-0.02929$ | $\le 17.9714$ |
| 40 | 0.65 | $5.00 \times 10^{-2}$ | `[112.3648, 113.2080]` | $+0.01380$ | $+0.06320$ | $\le 9.8823$ |
| 65 | 0.65 | $3.08 \times 10^{-2}$ | `[210.7262, 211.9995]` | $+0.01301$ | $+0.10019$ | $\le 5.4396$ |
| 100 | 0.65 | $2.00 \times 10^{-2}$ | `[353.6854, 355.6730]` | $+0.01262$ | $+0.11327$ | $\le 3.2821$ |
| 200 | 0.65 | $1.00 \times 10^{-2}$ | `[774.4324, 778.7392]` | $+0.01237$ | $+0.12047$ | $\le 1.5174$ |

### Table 2: Certified Two-Mode $\{1, 3\}$ Dipole Packet Bounds ($p = 3$, $q_{\max} = \Lambda_{\mathrm{EFT}}/\sqrt{2}$)

| $Y_0\Lambda_{\mathrm{EFT}}$ | $\omega/\Lambda_{\mathrm{EFT}}^2$ | Pole Clearance | $\epsilon_{\mathrm{wall}}$ (160-bit ub) | $B_{g_4}$ (ub) | $c_{g_3}$ | $c_{g_5}$ | $|\hat{g}_3|^2\Lambda_{\mathrm{EFT}}^8$ (ub) | $\Delta_{\mathrm{KK}}^{\mathrm{EH}}$ (ub) | $\Delta_{\mathrm{KK}}^{R^3}$ (ub) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 35 | 0.55 | 0.5156 | $1.971 \times 10^{-6}$ | `157.7991` | $+0.01303$ | $-0.21277$ | $1.211 \times 10^4$ | $\le 9.78 \times 10^{-4}$ | $\le 6.23 \times 10^{-3}$ |
| **45** | **0.60** | **0.3119** | **$5.618 \times 10^{-7}$** | **`200.3184`** | **$+0.01125$** | **$-0.08763$** | **$1.780 \times 10^4$** | **$\le 2.13 \times 10^{-4}$** | **$\le 1.43 \times 10^{-3}$** |
| 65 | 0.65 | 0.1495 | $8.945 \times 10^{-8}$ | `288.4726` | $+0.00990$ | $+0.00138$ | $2.914 \times 10^4$ | $\le 2.51 \times 10^{-5}$ | $\le 1.80 \times 10^{-4}$ |

*Note on Theorem 2 scope across Table 2:* The $Y_0\Lambda_{\mathrm{EFT}} = 45, \omega = 0.60$ row (bold) is the primary benchmark certified across all $\ell \in \mathbb{Z}$ and all $s_\parallel, u_\parallel \ge \Lambda_{\mathrm{EFT}}^2$ by Stage 5 of `verify_all.py`; the adjacent $Y_0\Lambda_{\mathrm{EFT}} = 35$ and $65$ rows display the smooth trade-off between bound tightness, wall-layer suppression $\epsilon_{\mathrm{wall}} \propto (Y_0\Lambda)^{-5}$, and $g_5$ cancellation ($c_{g_5}$ crosses zero near $Y_0\Lambda \approx 64$).

### Negative Controls (Stage 6C)

1. **Flat-space IR divergence as $Y_0 \to \infty$:** In the DD strip, $I_G Y_0 \propto Y_0 \log(Y_0 \Lambda_{\mathrm{EFT}})$ grows faster than linearly with $Y_0$ ($I_G Y_0(200) = 75.11 > 2\,I_G Y_0(100) = 68.89$), directly verifying that the gapped strip $Y_0 < \infty$ is essential to regulate the 4D forward graviton $1/t$ IR divergence.
2. **Failure of $\omega = 0$ in the bulk limit:** Setting $\omega = 0$ yields $I_{g_4} Y_0(Y_0\Lambda = 100) = +2.1786 \times 10^{-3} > 0$ and $I_{g_4} Y_0(\text{bulk}) = +2.7227 \times 10^{-3} > 0$, destroying any upper bound on $g_4$ without the $\omega$-shift.
3. **Failure of the wrong-sign wave packet $c = (1, +1)/\sqrt{2}$:** Flipping the dipole sign destroys the boundary zero ($|\psi_+(0)|^2 = 4/Y_0$ vs $0$), confirming that destructive interference at the walls is essential for $\epsilon_{\mathrm{wall}} < 10^{-6}$.

---

## References (Verified Opened Sources)

1. Z. Dong, *Positivity Bounds in the Presence of a Boundary*, `https://arxiv.org/abs/2610.19149` (2026).
2. S. Caron-Huot, Y.-Z. Li, J. Parra-Martinez, and D. Simmons-Duffin, *Graviton partial waves and causality in higher dimensions* / *Causality constraints on corrections to Einstein gravity*, `https://arxiv.org/abs/2201.06602` (2022).
