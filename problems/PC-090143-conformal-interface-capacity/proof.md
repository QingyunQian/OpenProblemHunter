# Partial Resolution and Major Structural Theorems for PC-90143: Entanglement Capacity vs. Entropy Across Conformal Interfaces

## Executive Summary & Scope

**Problem (PC-90143 / GitHub Issue #1783, Kusuki–Suzuyama–Tang Conjecture [1, Eq. (4)]).** Let two unitary $1+1$-dimensional CFTs with central charges $c_L, c_R$ be joined by a conformal interface $\mathcal{I}$ at $x = 0$ on $[-L, L]$ with fixed conformal outer boundary conditions, and take $A = [0, L]$ with modular Hamiltonian $K_A = -\log \rho_A$ (natural log). When the universal logarithmic coefficients in $\ell = \log(L/\epsilon)$ exist,
$$
S_A = \operatorname{Tr}(\rho_A K_A) = \frac{c_{\mathrm{eff}}}{6}\ell + o(\ell), \qquad
C_A = \operatorname{Tr}(\rho_A K_A^2) - S_A^2 = \frac{c_{\mathrm{cap}}}{6}\ell + o(\ell),
$$
does every unitary conformal interface satisfy $c_{\mathrm{cap}} \ge c_{\mathrm{eff}}$?

**Honest status.** The full non-perturbative conjecture for arbitrary interacting finite-$c$ unitary conformal interfaces remains **open** (and Theorem 6 below explains structurally why scale invariance, UV $1/n$ Cardy asymptotics, and infinite divisibility alone cannot imply it). However, we prove **six new theorems** (five positive structural theorems plus a spectral no-go obstruction) that substantially surpass the prior best-known results in [1], [2], [3], and the proposer's notes [4], including complete resolutions of the primary open holographic and free-field extensions highlighted in [1], [2], and `#1783`, together with an **explicit disproof** of Basu–Jejjala's holographic upper bound $c_{\mathrm{cap}} \le c_{\mathrm{eff}}^2 / c_{LR}$ within canonical linearly stable two-scalar Einstein gravity:

1. **Theorem 1 (Complete Asymmetric Multi-Scalar & Non-Monotonic Holographic Walls with Curved Target Space $G_{IJ}(\phi)$).** Directly from the 3D Euclidean Einstein–multi-scalar equations (without assuming reflection symmetry, equal central charges $c_L = c_R$, single-scalar matter, flat target space, or monotonicity $\phi_0'(\mu) > 0$), we:
   - Derive from first principles the exact asymmetric axis flux equation and physical boundary conditions at unequal asymptotic AdS$_3$ radii $L_- \ne L_+$ ($c_L \ne c_R$), closing the model-assumption gap left open in the proposer's note `response.md` [4].
   - Establish an exact covariant **adiabatic–entropic reduction** and **Woodbury stability identity** for arbitrary $N \ge 1$ canonical scalars with arbitrary positive-definite target-space metric $G_{IJ}(\phi)$ and arbitrary smooth potential $V(\phi)$.
   - Prove that linear AdS$_2$ Breitenlohner–Freedman stability at all spectral values $k_p^2 \ge \frac{9}{4}$ reduces via operator monotonicity to the single threshold condition $\mathbf{S}_\perp(\frac{9}{4}) > 0$, which unconditionally implies $\mathcal{J}_N \le \mathcal{J}_1$ and hence
     $$
     c_{\mathrm{cap}} \;\ge\; c_{\mathrm{cap}}^{(1\text{-scalar})} \;\ge\; c_{\mathrm{eff}}\left[1 + \frac{(B_+ - B_-)^2}{(B_+ + B_-)(B_+ + B_- - 2/s_*)}\right] \;\ge\; c_{\mathrm{eff}}.
     $$
   - Extend $c_{\mathrm{cap}} \ge c_{\mathrm{eff}}$ by a smooth $\epsilon \to 0$ limit to linearly stable non-monotonic / even single-scalar walls where $\phi_0'(\mu)$ has isolated zeros (including localized defect bumps with $\phi_0'(0) = 0$).

2. **Theorem 2 (Disproof of Basu–Jejjala's Upper Bound $c_{\mathrm{cap}} \le c_{\mathrm{eff}}^2 / c_{LR}$ in Linearly Stable 2-Scalar Holography).** Although Basu–Jejjala [2] proved $c_{\mathrm{cap}} \le c_{\mathrm{eff}}^2 / c_{LR}$ for single-scalar walls and showed free fermions violate it, we prove that even within classical 3D Einstein gravity coupled to two canonical scalars (flat metric $G_{IJ} = \delta_{IJ}$, NEC satisfied everywhere, explicit global $C^\infty$ potential $V(\phi_1, \phi_2)$ with BF-safe marginal AdS$_3$ vacua $m_1^2 = m_2^2 = 0$), a smooth, strictly AdS$_2$-stable turning wall ($\lambda_{\min}(\mathbf{S}_U(\frac{9}{4})) \approx +0.13920 > 0$) has negative scalar subtraction $\mathcal{J}_2 \approx -0.17032 < 0$ and violates the upper bound by $+11.2\%$:
   $$
   \frac{c_{\mathrm{eff}}}{c} = 0.866025 < \frac{c_{\mathrm{cap}}^{(1)}}{c} \approx 0.982878 < \frac{c_{\mathrm{eff}}^2}{c\,c_{LR}} = 1.140519 < \frac{c_{\mathrm{cap}}^{(2)}}{c} \approx 1.268260.
   $$
   We also exhibit an explicit asymmetric ($c_R / c_L = 8/3$) linearly stable 2-scalar wall exceeding its asymmetric harmonic zero-$\mathcal{J}$ transport value $s_*\mathcal{H}(B_+, B_-)$ while obeying Theorem 1. Thus the upper bound $c_{\mathrm{cap}} \le c_{\mathrm{eff}}^2 / c_{LR}$ is a single-scalar artifact, whereas Kusuki–Suzuyama–Tang's lower bound $c_{\mathrm{cap}} \ge c_{\mathrm{eff}}$ is robustly protected by AdS$_2$ linear stability.

3. **Theorem 3 (Exact Closed-Form Capacity for Arbitrary $K$-Brane Asymmetric Holographic Interfaces).** Generalizing the $K = 2$ double-brane calculation of [1] to any $K \ge 1$ pure-tension thin branes separating $K + 1$ locally AdS$_3$ regions of arbitrary radii $L_0, \dots, L_K$ with global minimum $L_C$ in any interior or exterior region, we prove Kirchhoff flux conservation across every non-minimal interior region and derive the exact closed-form formula
   $$
   c_{\mathrm{eff}} = \frac{3L_C}{2G_N}, \qquad c_{\mathrm{cap}} = c_{\mathrm{eff}}\,L_C\,\mathcal{H}(B_+, B_-) > c_{\mathrm{eff}},
   $$
   where $B_- = L_0^{-1} + \sum_{i=1}^C 8\pi G_N \sigma_i > L_C^{-1}$ and $B_+ = L_K^{-1} + \sum_{i=C+1}^K 8\pi G_N \sigma_i > L_C^{-1}$ by telescoping the Israel junction triangle inequalities. This reproduces the exact zero-relaxation ($\mathcal{J} = 0$) limit of Theorem 1.

4. **Theorem 4 (Multi-Channel Free Boson & Free Fermion Interfaces with Arbitrary $c_L \ne c_R$ and All-Index Escort Bound).** For any linear-scattering conformal interface joining $N_L$ left and $N_R$ right free bosons (on arbitrary compact Narain tori $T^{N_L} \times T^{N_R}$) or Majorana/Dirac fermions with arbitrary scattering matrix $S \in O(N_L + N_R)$ or $U(N_L + N_R)$, the cosine–sine (CS) decomposition decouples the oscillator replica partition function into $r = \min(N_L, N_R)$ independent channels with transmissions $s_k^2 \in \operatorname{spec}(T_{LR}^\dagger T_{LR})$, proving the full escort capacity bound $C(n) \ge \widetilde{S}(n)$ (equivalently convexity of $\tilde{q}(n^2) = -n E_0(n)$ in $n^2$) for **all** $n > 0$, with equality $c_{\mathrm{cap}} = c_{\mathrm{eff}}$ if and only if $T_{LR}^\dagger T_{LR}$ is an orthogonal projection ($s_k \in \{0, 1\}$ for all $k$).

5. **Theorem 5 (General Unitary 2D CFT Universal Identities).** Without holographic or free-field assumptions:
   - **(5a) All-$n$ Symmetric-Interval Rényi Curvature:** Under the regulator-removal hypothesis (Assumption (A)) of Gramaglia–Karch–Ooguri–Wang [3], for every compact unitary 2D CFT conformal interface and every integer $n \ge 1$,
     $$
     \left.\partial_a \partial_b \log\operatorname{Tr}\big(\rho_{[-a,b]}^n\big)\right|_{a=b=\ell} = \frac{c_{LR}}{24\ell^2}\left(n - \frac{1}{n}\right),
     $$
     yielding (under Carlson continuation to $n=1$) $G'(0) = \Phi'(0) = \frac{c_{LR}}{6}$ and the exact integral representation $c_{\mathrm{cap}} - c_{\mathrm{eff}} = 6 \int_0^\infty [G''(X) - \Phi''(X)]\,dX$.
   - **(5b) Universal Weak-Transmission Asymptotics Around Any Factorized Interface:** Perturbing any pair of decoupled unitary BCFTs by a marginal bilocal boundary operator $\delta I = g \int dy\,\psi_L(y)\psi_R(y)$ with arbitrary $\Delta_L \in (0,1)$, $\Delta_R = 1 - \Delta_L$, the leading $O(g^{2n})$ connected ring contribution depends solely on universal boundary two-point functions and gives
     $$
     c_{\mathrm{eff}} = 6g^2\Big[\log\frac{1}{g^2} + O(1)\Big], \qquad
     c_{\mathrm{cap}} = 6g^2\Big[\Big(\log\frac{1}{g^2}\Big)^2 + O\!\Big(\log\frac{1}{g^2}\Big)\Big], \qquad
     \frac{c_{\mathrm{cap}}}{c_{\mathrm{eff}}} = \log\frac{1}{g^2} + O(1) \to +\infty.
     $$

6. **Theorem 6 (Thermodynamic / Spectral No-Go Obstruction).** We construct explicit genuine quantum density-matrix families $\rho_A(\ell) = \rho_{\mathrm{CFT}}(\ell) \otimes \rho_q^{\otimes \lfloor b\ell \rfloor}$ and infinitely divisible Poisson-convolved cumulant generating functions $f(n) = \frac{c_0}{12}(n^{-1} - n) + b(e^{-\alpha n} - n e^{-\alpha})$ ($\alpha \in (0, \frac{1+\sqrt{5}}{2})$) that simultaneously satisfy exact scale invariance $F_\lambda(n) = \frac{1}{1+\lambda}F(n)$, Cardy UV $1/n$ asymptotics, linear IR min-entropy asymptotics, and complete monotonicity/convexity, yet strictly violate $c_{\mathrm{cap}} \ge c_{\mathrm{eff}}$. We also show why the general quantum BKM Cramér–Rao bound $C_A \ge (\partial_\lambda S|_0)^2 / \partial_\lambda^2 D(\sigma(\lambda)\|\rho_A)|_0$ collapses to a tautology under global sorted-spectrum pinching. Any full general proof of PC-90143 must therefore use local Virasoro/modular-bootstrap dynamics beyond global scale invariance and abstract quantum information theory.

All algebraic derivations, numerical computations, and negative controls are independently verified in `verify_all.py` (captured in `verification_output.txt`, exit code 0 under `python3 -I`).

---

## Section 1. Theorem 1: Complete Asymmetric Multi-Scalar & Non-Monotonic Holographic Walls

### 1.1 Action, Asymmetric Background, and Exact Physical Hypotheses

Consider 3D Euclidean Einstein gravity coupled to $N \ge 1$ canonical scalar fields $\phi = (\phi^1, \dots, \phi^N)$ with a smooth positive-definite Riemannian target-space metric $G_{IJ}(\phi)$ and smooth potential $V(\phi)$:
$$
I = -\frac{1}{16\pi G}\int d^3x\sqrt{g}\,\Big[R - G_{IJ}(\phi) g^{\mu\nu}\partial_\mu\phi^I\partial_\nu\phi^J - V(\phi)\Big] + I_{\mathrm{bdy}}.
\tag{1.1}
$$
Consider a smooth static domain-wall background in $\mathbb{H}^2$-sliced coordinates adapted to the interface entangling point:
$$
ds_0^2 = d\mu^2 + f(\mu)\big(dv^2 + \cosh^2 v\,d\tau^2\big), \qquad f(\mu) = e^{2A(\mu)}, \qquad \phi^I = \phi_0^I(\mu),
\tag{1.2}
$$
with **no reflection symmetry assumed** and **arbitrary unequal asymptotic AdS$_3$ radii** $L_- > 0$ ($\mu \to -\infty$, $c_L = \frac{3L_-}{2G}$) and $L_+ > 0$ ($\mu \to +\infty$, $c_R = \frac{3L_+}{2G}$). Setting $a_\pm := 1/L_\pm > 0$:
1. As $\mu \to \pm\infty$, $f(\mu) \sim c_\pm^2 e^{2 a_\pm |\mu|}$, $\pm A'(\pm\infty) = a_\pm$, $V(\phi_0(\mu)) \to -2 a_\pm^2$, and the scalar profile approaches asymptotic AdS$_3$ vacua $\phi_\pm$ with normalizable/source-fixed decay $|\phi_0'(\mu)|_G \sim B_{\phi,\pm} e^{-\Delta_\pm a_\pm |\mu|}$ ($\Delta_\pm > 1$ in standard quantization, or $\Delta_\pm = 1$ at the BF bound with vanishing logarithmic source).
2. The warp factor $f(\mu)$ achieves a unique global minimum at $\mu = 0$ (by translation in $\mu$), with $s_* := \sqrt{f(0)} > 0$ and $A'(0) = 0$. The central geodesic $\mu = v = 0$ is the Ryu–Takayanagi surface, giving $c_{\mathrm{eff}} = \frac{3 s_*}{2G}$.
3. First assume the background scalar speed $\sqrt{\Phi(\mu)} := \sqrt{G_{IJ}(\phi_0)\phi_0'^I\phi_0'^J} > 0$ everywhere (isolated zeros are treated in Corollary 1.5).

The background Einstein and scalar equations read:
$$
\Phi = G_{IJ}\phi_0'^I\phi_0'^J = \frac{1}{f} - A'' > 0, \qquad
V(\phi_0) = -\frac{1}{f} - A'' - 2(A')^2, \qquad
D_\mu\phi_0'^I + \frac{f'}{f}\phi_0'^I = \frac{1}{2} G^{IJ}\partial_J V(\phi_0),
\tag{1.3}
$$
where $D_\mu X^I = \partial_\mu X^I + \Gamma^I_{JK}(\phi_0)\phi_0'^J X^K$ is the target-space covariant derivative along $\phi_0(\mu)$. Define the left and right inverse-warp integrals
$$
B_\pm := \int_0^\infty \frac{d\mu}{f(\pm\mu)} = a_\pm + \int_0^\infty \Phi(\pm\mu)\,d\mu < \infty,
\qquad
c_{LR} = \frac{3}{G(B_+ + B_-)},
\tag{1.4}
$$
and let $\mathcal{H}(x, y) := \frac{2xy}{x+y}$ denote the harmonic mean.

**Replica branch hypothesis.** As in [2, §§S1, S3, S9], we assume the existence and dominance of a $\mathbb{Z}_n$-replica-symmetric cosmic-brane saddle differentiable at $n = 1$ with fixed asymptotic scalar sources, fixed boundary conformal arc lengths on both asymptotic boundaries $\mu \to \pm\infty$, and bounded physical lapse perturbation toward the interface endpoints $|v| \to \infty$.

### 1.2 Covariant Adiabatic–Entropic Reduction

Along the background curve $\phi_0(\mu)$, choose an orthonormal Fermi–Walker frame $\{T^I(\mu), N_\alpha^I(\mu)\}_{\alpha=1}^{N-1}$ with $T^I = \phi_0'^I / \sqrt{\Phi}$, $G_{IJ} T^I N_\alpha^J = 0$, $G_{IJ} N_\alpha^I N_\beta^J = \delta_{\alpha\beta}$, and zero normal-bundle twist ($G_{IJ} N_\beta^I D_\mu N_\alpha^J = 0$). Then:
$$
D_\mu T^I = \sum_{\alpha=1}^{N-1} \omega_\alpha(\mu) N_\alpha^I, \qquad
D_\mu N_\alpha^I = -\omega_\alpha(\mu) T^I,
\tag{1.5}
$$
defining the covariant **turning vector** $\vec\omega(\mu) = (\omega_1(\mu), \dots, \omega_{N-1}(\mu))$. Projecting the background scalar equation (1.3) onto $T^I$ and $N_\alpha^I$ yields
$$
V_T := T^I\partial_I V = 2\Big((\sqrt{\Phi})' + \frac{f'}{f}\sqrt{\Phi}\Big), \qquad
V_\alpha := N_\alpha^I\partial_I V = 2\sqrt{\Phi}\,\omega_\alpha.
\tag{1.6}
$$

Perturb the $\mathbb{Z}_n$-quotient geometry to first order in $\delta := n - 1$ in the **uniform adiabatic gauge**, where the tangent scalar fluctuation vanishes ($G_{IJ} T^I \delta\phi^J = 0$) and the off-diagonal metric perturbation $g_{\mu v}$ is set to zero:
$$
ds^2 = (1 + 2\delta\,\eta)\,d\mu^2 + f(1 + 2\delta\,h_v)\,dv^2 + f\cosh^2 v\,(1 + 2\delta\,h_\tau)\,d\tau^2, \qquad
\delta\phi^I(\mu, v) = \sum_{\alpha=1}^{N-1} u_\alpha(\mu, v)\,N_\alpha^I(\mu).
\tag{1.7}
$$
By Dong's cosmic-brane area formula [2, Eq. (S10)], $\frac{c_{\mathrm{cap}}}{c_{\mathrm{eff}}} = -h_\tau(0, 0)$.

Let $h_v = \psi + \partial_v^2 E$, $h_\tau = \psi + t_v \partial_v E$ ($t_v = \tanh v$), $\chi = 2\psi + \Delta_2 E$ ($\Delta_2 = \partial_v^2 + t_v\partial_v$), and $\Psi := 2\psi + f' E'$. Define the **composite adiabatic variable**
$$
\tilde\zeta(\mu, v) := f\Phi\eta + 2f\sqrt{\Phi}\,(\vec\omega \cdot \vec u).
\tag{1.8}
$$

**Lemma 1.1 (Exact Linearized Multi-Scalar Einstein System).** *Away from the cosmic brane at $(\mu, v) = (0, 0)$, the linearized trace-reversed Einstein equations $E_{ab} := R_{ab} - G_{IJ}\partial_a\phi^I\partial_b\phi^J - V g_{ab} = 0$ and the covariant linearized scalar equations reduce identically to:*
1. *Unchanged metric constraint equations:*
   $$
   (f E')' = -\eta, \qquad \psi' = \frac{f'}{2f}\eta - E', \qquad \Psi' = -2f\Phi E', \qquad (f h_\tau')' = \frac{1}{2}(f'\eta)' + \eta - t_v \partial_v \eta.
   \tag{1.9}
   $$
2. *Modified fourth Einstein constraint and exact adiabatic scalar equation:*
   $$
   (2 - \Delta_2)\Psi = 2\tilde\zeta, \qquad \chi' = \frac{f'}{f}\eta + \frac{\tilde\zeta'}{f\Phi}, \qquad (2 - \Delta_2)\psi = \tilde\zeta + A'\frac{\tilde\zeta'}{\Phi}.
   \tag{1.10}
   $$
3. *Coupled master system for $(\tilde\zeta, \vec u)$:*
   $$
   -\left(\frac{\tilde\zeta'}{\Phi}\right)' + \frac{2 - \Delta_2}{f\Phi}\tilde\zeta - \frac{2(2 - \Delta_2)}{\sqrt{\Phi}}(\vec\omega\cdot\vec u) = 2\pi s_*\,\delta(\mu)\delta(v),
   \tag{1.11}
   $$
   $$
   -(f u_\alpha')' - \Delta_2 u_\alpha + f\sum_{\beta=1}^{N-1}\Big(\frac{1}{2}\nabla_\alpha\nabla_\beta V - \Phi R_{\alpha T\beta T} - 3\omega_\alpha\omega_\beta\Big) u_\beta + \frac{2\omega_\alpha}{\sqrt{\Phi}}\tilde\zeta = 0,
   \tag{1.12}
   $$
   *where $R_{\alpha T\beta T} := R_{IJKL} N_\alpha^I T^J N_\beta^K T^L$ is the target-space Riemann curvature tensor.*

*Proof.* Using (1.5) and $G_{IJ} T^I N_\alpha^J = 0$, the first-order scalar variations are:
- $\delta(G_{IJ}\partial_\mu\phi^I\partial_\mu\phi^J) = 2\sqrt{\Phi}\,G_{IJ} T^I(u_\alpha' N_\alpha^J - \omega_\alpha u_\alpha T^J) = -2\sqrt{\Phi}(\vec\omega\cdot\vec u)$;
- $\delta(V g_{\mu\mu}) = 2V_0\eta + V_\alpha u_\alpha = 2V_0\eta + 2\sqrt{\Phi}(\vec\omega\cdot\vec u)$, which **cancels identically** against the kinetic variation in $E_{\mu\mu}$;
- $\delta(G_{IJ}\partial_\mu\phi^I\partial_v\phi^J) = 0$, so $E_{\mu v}$ has no $\vec u$ term;
- $\delta(V g_{vv})/f = 2V_0 h_v + 2\sqrt{\Phi}(\vec\omega\cdot\vec u)$ and $\delta(V g_{\tau\tau})/(f\cosh^2 v) = 2V_0 h_\tau + 2\sqrt{\Phi}(\vec\omega\cdot\vec u)$, which cancel in $E_{\tau\tau}/(f\cosh^2 v) - E_{vv}/f$ and add $+4f\sqrt{\Phi}(\vec\omega\cdot\vec u)$ to $f(E_{\mu\mu} - E_{vv}/f - E_{\tau\tau}/(f\cosh^2 v))$.

Hence (1.9) is completely unchanged from [2, Eqs. (S14)–(S17)], while the fourth Einstein combination gives $2(\Delta_2 - 2)\psi + f'\chi' - (f'' - 2)\eta + 4f\sqrt{\Phi}(\vec\omega\cdot\vec u) = 0$, yielding $(2 - \Delta_2)\Psi = 2\tilde\zeta$. For the tangent projection of the linearized scalar equation, differentiating $V_\alpha = 2\sqrt{\Phi}\omega_\alpha$ along $\phi_0$ gives $T^I N_\alpha^J \nabla_I\nabla_J V = \frac{1}{\sqrt{\Phi}}(V_\alpha' + \omega_\alpha V_T)$, and all $\vec u, \vec u'$ terms assemble into the exact total derivative $\partial_\mu(2f\sqrt{\Phi}\,\vec\omega\cdot\vec u)$, producing $\chi' = \frac{f'}{f}\eta + \frac{\tilde\zeta'}{f\Phi}$. Substituting this into the fourth Einstein equation gives $(2-\Delta_2)\psi = \tilde\zeta + A'\frac{\tilde\zeta'}{\Phi}$. Eliminating $E'$ via $\Psi' = -2f\Phi E'$ and $(fE')' = -\eta$ yields $-(\tilde\zeta'/\Phi)' + (2-\Delta_2)\eta = 0$, which becomes (1.11) upon substituting $\eta = \frac{\tilde\zeta - 2f\sqrt{\Phi}(\vec\omega\cdot\vec u)}{f\Phi}$. Finally, projecting the covariant linearized scalar equation onto $N_\alpha^I$ gives
$$
-(f u_\alpha')' - \Delta_2 u_\alpha + f\Big(\frac{1}{2}\nabla_\alpha\nabla_\beta V - \Phi R_{\alpha T\beta T} + \omega_\alpha\omega_\beta\Big) u_\beta + 2f\sqrt{\Phi}\omega_\alpha \eta = 0;
$$
substituting $\eta = \frac{\tilde\zeta - 2f\sqrt{\Phi}(\vec\omega\cdot\vec u)}{f\Phi}$ combines $+\omega_\alpha\omega_\beta - 4\omega_\alpha\omega_\beta = -3\omega_\alpha\omega_\beta$, proving (1.12). Both the 3D Ricci-tensor check (to $10^{-31}$) and the curved-target-space Riemann term are independently verified in `verify_all.py` §1. $\square$

### 1.3 First-Principles Derivation of Asymmetric Axis Matching & Endpoint Conditions

We now close the exact gap noted in the proposer's `response.md` [4] by deriving the distributional axis equation (with zero point source) and both asymmetric endpoint limits directly from 3D Einstein–multi-scalar gravity without reflection symmetry.

**Lemma 1.2 (Distributional Axis Equation and Asymmetric Boundary Limits).**
1. *(Zero cosmic-brane source in the axis equation.)* Along the replica-quotient cosmic brane of tension $T_n = \frac{n-1}{4Gn}$ at $(\mu, v) = (0, 0)$, the codimension-2 brane stress-energy has $T_{\tau\tau}^{\mathrm{brane}} = -T_n g_{\tau\tau}\delta^{(2)}_\perp$ and $T_{ab}^{\mathrm{brane}} = 0$. The trace-reversed source $8\pi G(T_{\mu\nu}^{\mathrm{brane}} - g_{\mu\nu} T^{\mathrm{brane}})$ gives
   $$
   E_{\mu\mu}^{\mathrm{brane}} = \frac{2\pi\delta}{s_*}\delta(\mu)\delta(v), \qquad
   \frac{E_{vv}^{\mathrm{brane}}}{f} = \frac{2\pi\delta}{s_*}\delta(\mu)\delta(v), \qquad
   \frac{E_{\tau\tau}^{\mathrm{brane}}}{f\cosh^2 v} = 0.
   $$
   Therefore, in the linear combination producing the axis equation (1.9), the cosmic-brane $\delta$-sources **cancel identically**:
   $$
   E_{\mu\mu}^{\mathrm{brane}} + \frac{E_{\tau\tau}^{\mathrm{brane}}}{f\cosh^2 v} - \frac{E_{vv}^{\mathrm{brane}}}{f} = 0.
   $$
   Furthermore, because $E_{\tau\tau}^{\mathrm{brane}} = 0$ (no point source in $\Delta_\gamma N = -VN$), the physical lapse $N(\mu, v) = \sqrt{f}\cosh v(1 + \delta h_\tau)$ is $C^1$ across $\mu = 0$. Meanwhile, near the conical defect $\eta(\mu, v) = -\frac{1}{2}\log(\mu^2 + s_*^2 v^2) + \text{reg}$ (whereas $\vec u$ is regular because $\delta\phi^I$ is smooth on the $n$-fold cover and the uniform-adiabatic coordinate shift only shifts $\delta\phi^I$ along $T^I$). Since $A'(0) = 0$, $A'(\mu)\eta(\mu, 0) = O(\mu\log|\mu|) \to 0$ continuously as $\mu \to 0$, and $\eta(\mu, 0) \in L^1_{\mathrm{loc}}(\mathbb{R})$. Hence
   $$
   \big[f(h_\tau' - A'\eta)\big]' = \eta(\mu, 0) \qquad \text{distributionally on all of } \mathbb{R}, \text{ with no } \delta(\mu) \text{ source.}
   \tag{1.13}
   $$
2. *(Master-equation point source.)* Applying $-(\partial_\mu\frac{1}{\Phi}\partial_\mu) + \frac{2-\Delta_2}{f\Phi}$ to $\tilde\zeta = f\Phi\eta + 2f\sqrt{\Phi}(\vec\omega\cdot\vec u)$ gives $-s_*^2(\partial_\mu^2 + s_*^{-2}\partial_v^2)\eta + \text{reg} = +2\pi s_*\,\delta(\mu)\delta(v)$ in (1.11), and zero point source in (1.12).
3. *(Asymmetric boundary limits at $\mu \to \pm\infty$.)* On the source-preserving branch at each end $\sigma \in \{+, -\}$ independently, $\tilde\zeta = O(e^{-2\Delta_\sigma a_\sigma|\mu|}) \to 0$ and $\vec u$ is normalizable, while $\tilde\zeta'/\Phi$ has a finite limit as $\mu \to \sigma\infty$. Projecting $(2-\Delta_2)\psi = \tilde\zeta + A'\frac{\tilde\zeta'}{\Phi}$ against the decaying angular Green's function $w_0(v)/\pi = (2-\Delta_2)^{-1}\delta(v)$ (where $w_0(v) = 1 - \sinh|v|\operatorname{arccot}(\sinh|v|)$), the fixed conformal arc length condition $\delta\ell_{\mathrm{arc},\sigma} = [\operatorname{sech} v\,\partial_v E_{\sigma\infty}]_{-\infty}^\infty = 0$ together with boundedness of $h_{\tau,\sigma\infty}(v)$ as $|v|\to\infty$ removes the growing homogeneous mode $H_0(v) = 1 + \sinh v\arctan(\sinh v)$ at **both** ends $\sigma = \pm$ independently. Defining the angular projections
   $$
   \tilde z(\mu) := \frac{1}{\pi}\int_{-\infty}^\infty dv\,\cosh v\,w_0(v)\,\tilde\zeta(\mu, v), \qquad
   \tilde j(\mu) := \frac{\tilde z'(\mu)}{\Phi(\mu)},
   \tag{1.14}
   $$
   we obtain rigorously at **both** ends (for arbitrary $a_+ \ne a_-$):
   $$
   h_\tau(\mu, 0) - A'(\mu)\tilde j(\mu) \longrightarrow 0 \qquad (\mu \to \pm\infty), \qquad
   \tilde j'(\mu) = \eta(\mu, 0) - 2s_*\,\delta(\mu).
   \tag{1.15}
   $$
4. *(Exact harmonic matching.)* Set $H(\mu) := h_\tau(\mu, 0) - \tilde z(\mu) - A'(\mu)\tilde j(\mu)$. Since $A'(0) = 0$, $H$ is continuous at $\mu = 0$, vanishes at $\pm\infty$ by (1.15), and satisfies (using $A'' + \Phi = 1/f$):
   $$
   f H' = f(h_\tau' - A'\eta) - \tilde j, \qquad (f H')' = 2s_*\,\delta(\mu).
   $$
   In the compact coordinate $x(\mu) = \int_0^\mu \frac{d\mu'}{f(\mu')} \in (-B_-, B_+)$, $H$ is continuous and piecewise affine with $H(-B_-) = H(B_+) = 0$ and slope jump $+2s_*$ at $x = 0$, forcing $H(0) = -s_*\mathcal{H}(B_+, B_-)$. Therefore:
   $$
   \frac{c_{\mathrm{cap}}}{c_{\mathrm{eff}}} = -h_\tau(0, 0) = s_*\,\mathcal{H}(B_+, B_-) - \tilde z(0).
   \tag{1.16}
   $$

### 1.4 The Woodbury Stability Theorem & Operator-Monotonicity Criterion

Expand in even eigenfunctions of $-\Delta_2$ on $\mathbb{H}^2$ with spectral parameter $k_p^2 = p^2 + \frac{9}{4} \ge \frac{9}{4}$ ($p \ge 0$) and normalized spectral probability measure $d\nu(p) = \frac{\pi\rho(p)}{k_p^2}\,dp$ ($\int_0^\infty d\nu = 1$, cf. [2, (S43)–(S50)] and [4, `response.md` §1]). For each $k_p^2 \ge \frac{9}{4}$, define the self-adjoint radial operators on $L^2(\mathbb{R}, d\mu)$ (with decaying boundary conditions at $\pm\infty$):
$$
\mathcal{L}_z(k_p^2) := -\partial_\mu\frac{1}{\Phi}\partial_\mu + \frac{k_p^2}{f\Phi} > 0, \qquad
\mathbf{C} := \frac{2\vec\omega}{\sqrt{\Phi}} : L^2(\mathbb{R}) \to L^2(\mathbb{R})^{N-1},
\tag{1.17}
$$
$$
\big(\mathbf{L}_\perp(k_p^2)\big)_{\alpha\beta} := \big[-\partial_\mu(f\partial_\mu) + (k_p^2 - 2)\big]\delta_{\alpha\beta} + f\Big(\frac{1}{2}\nabla_\alpha\nabla_\beta V - \Phi R_{\alpha T\beta T} - 3\omega_\alpha\omega_\beta\Big).
\tag{1.18}
$$
Equations (1.11)–(1.12) read, for the radial Green's pair $(\widetilde G_p(\cdot, 0), \vec U_p(\cdot))$ normalized by $\tilde z(0) = 2 s_* \int_0^\infty \widetilde G_p(0, 0)\,d\nu(p)$:
$$
\mathcal{L}_z \widetilde G_p - k_p^2 \mathbf{C}^\dagger \vec U_p = \delta_0, \qquad
\mathbf{L}_\perp \vec U_p + \mathbf{C}\widetilde G_p = 0.
\tag{1.19}
$$

**Lemma 1.3 (Exact Physical Stability Operator & Operator Monotonicity).** *Eliminating $\widetilde G_p$ from the homogeneous (sourceless) system gives the exact physical transverse stability operator:*
$$
\mathbf{S}_\perp(k^2) := \mathbf{L}_\perp(k^2) + k^2\,\mathbf{C}\,\mathcal{L}_z(k^2)^{-1}\,\mathbf{C}^\dagger.
\tag{1.20}
$$
*For any sourceless normalizable perturbation with AdS$_2$ mass-squared $m_2^2 = \Delta_2 = 2 - k^2$, violation of the AdS$_2$ Breitenlohner–Freedman bound $m_2^2 \ge -\frac{1}{4}$ corresponds precisely to $k^2 > \frac{9}{4}$. Moreover, $\mathbf{S}_\perp(k^2)$ is strictly operator-increasing in $k^2 > 0$:*
$$
\frac{d}{d(k^2)}\mathbf{S}_\perp(k^2) = \mathbf{1} + \mathbf{C}\,\mathcal{L}_z(k^2)^{-1}\!\left(-\partial_\mu\frac{1}{\Phi}\partial_\mu\right)\!\mathcal{L}_z(k^2)^{-1}\,\mathbf{C}^\dagger \;\ge\; \mathbf{1} \;>\; 0.
\tag{1.21}
$$
*Consequently, the multi-scalar wall is linearly AdS$_2$-BF stable at all $k^2 \ge \frac{9}{4}$ ($\mathbf{S}_\perp(k^2) > 0$ for all $k^2 \ge \frac{9}{4}$) **if and only if** the single threshold operator satisfies $\mathbf{S}_\perp\!\left(\frac{9}{4}\right) > 0$.*

*Proof.* Since $\mathcal{L}_z(k^2) = K_z + k^2 M_z$ with $K_z = -\partial_\mu\frac{1}{\Phi}\partial_\mu \ge 0$ and $M_z = (f\Phi)^{-1} > 0$, differentiating $k^2 \mathcal{L}_z(k^2)^{-1}$ yields
$$
\frac{d}{d(k^2)}\big(k^2\mathcal{L}_z^{-1}\big) = \mathcal{L}_z^{-1} - k^2\mathcal{L}_z^{-1} M_z \mathcal{L}_z^{-1} = \mathcal{L}_z^{-1}(\mathcal{L}_z - k^2 M_z)\mathcal{L}_z^{-1} = \mathcal{L}_z^{-1} K_z \mathcal{L}_z^{-1} \ge 0.
$$
Since $\frac{d}{d(k^2)}\mathbf{L}_\perp(k^2) = \mathbf{1}$, (1.21) follows immediately. $\square$

**Theorem 1.4 (Woodbury Stability Theorem & Unconditional Asymmetric Multi-Scalar Capacity Bound).** *For any smooth asymmetric $N$-scalar domain wall (1.1)–(1.3) satisfying the linear AdS$_2$ stability condition $\mathbf{S}_\perp\!\left(\frac{9}{4}\right) > 0$, the exact diagonal Green's function obeys the Woodbury identity*
$$
\widetilde G_p(0, 0) = G_p^{(1)}(0, 0) - k_p^2\,\Big\langle \mathbf{C}\,\mathcal{L}_z(k_p^2)^{-1}\delta_0 \;\Big|\; \mathbf{S}_\perp(k_p^2)^{-1} \;\Big|\; \mathbf{C}\,\mathcal{L}_z(k_p^2)^{-1}\delta_0 \Big\rangle \;\le\; G_p^{(1)}(0, 0) \qquad \forall p \ge 0,
\tag{1.22}
$$
*where $G_p^{(1)}(0, 0) = \langle\delta_0 | \mathcal{L}_z(k_p^2)^{-1} | \delta_0\rangle$ is the 1-scalar Green's function for the same warp factor $f(\mu)$. Integrating against $2\,d\nu(p)$ gives $\mathcal{J}_N \le \mathcal{J}_1 \le \mathcal{H}(B_+ - 1/s_*, B_- - 1/s_*)$, and therefore*
$$
\frac{c_{\mathrm{cap}}}{c_{\mathrm{eff}}} = s_*\big(\mathcal{H}(B_+, B_-) - \mathcal{J}_N\big) \;\ge\; \frac{c_{\mathrm{cap}}^{(1\text{-scalar})}}{c_{\mathrm{eff}}} \;\ge\; 1 + \frac{(B_+ - B_-)^2}{(B_+ + B_-)(B_+ + B_- - 2/s_*)} \;\ge\; 1.
\tag{1.23}
$$
*Equality $c_{\mathrm{cap}} = c_{\mathrm{eff}}$ holds only in the pure AdS$_3$ transparent limit ($\Phi \equiv 0$, $c_L = c_R$). Notice that the lower bound (1.23) is valid even when $\mathbf{L}_\perp(k_p^2)$ has negative eigenvalues and $\widetilde G_p(0, 0) < 0$!*

*Proof.* Solve the first equation of (1.19) for $\widetilde G_p = \mathcal{L}_z^{-1}\delta_0 + k_p^2 \mathcal{L}_z^{-1}\mathbf{C}^\dagger \vec U_p$ and substitute into the second equation:
$$
\big(\mathbf{L}_\perp + k_p^2\mathbf{C}\mathcal{L}_z^{-1}\mathbf{C}^\dagger\big)\vec U_p = -\mathbf{C}\mathcal{L}_z^{-1}\delta_0 \implies \vec U_p = -\mathbf{S}_\perp(k_p^2)^{-1}\mathbf{C}\mathcal{L}_z^{-1}\delta_0.
$$
Evaluating $\widetilde G_p(0, 0) = \langle\delta_0 | \mathcal{L}_z^{-1}\delta_0\rangle + k_p^2\langle\mathbf{C}\mathcal{L}_z^{-1}\delta_0 | \vec U_p\rangle$ gives (1.22) directly (without ever requiring $\mathbf{L}_\perp$ to be invertible!). By Lemma 1.3, $\mathbf{S}_\perp(\frac{9}{4}) > 0 \implies \mathbf{S}_\perp(k_p^2) > 0$ for all $p \ge 0$, so the subtracted quadratic form in (1.22) is nonnegative, yielding $\mathcal{J}_N := 2\int_0^\infty \widetilde G_p(0, 0)\,d\nu \le 2\int_0^\infty G_p^{(1)}(0, 0)\,d\nu =: \mathcal{J}_1$.

Finally, by the one-sided running-maximum variational bound of Basu–Jejjala [2, §S5] combined with concavity of the harmonic mean $\mathcal{H}(R_+, R_-)$ as in [4, `response.md` §3]: on each half-line $\sigma \in \{+, -\}$, the half-line compliance $R_\sigma(k_p^2)$ obeys $\int_0^\infty R_\sigma\,d\nu \le B_\sigma - 1/s_*$, while $2 G_p^{(1)}(0, 0) = \mathcal{H}(R_+, R_-)$. By Jensen's inequality for the concave increasing function $\mathcal{H}$,
$$
\mathcal{J}_1 = \int_0^\infty \mathcal{H}(R_+, R_-)\,d\nu \le \mathcal{H}\!\left(\int R_+\,d\nu, \int R_-\,d\nu\right) \le \mathcal{H}(B_+ - 1/s_*, B_- - 1/s_*).
$$
Substituting $\mathcal{J}_N \le \mathcal{J}_1$ into (1.16) and using the exact algebraic identity $s_*[\mathcal{H}(B_+, B_-) - \mathcal{H}(B_+ - 1/s_*, B_- - 1/s_*)] = 1 + \frac{(B_+ - B_-)^2}{(B_+ + B_-)(B_+ + B_- - 2/s_*)}$ yields (1.23). $\square$

**Corollary 1.5 (Non-Monotonic & Even Single-Scalar Walls).** *Let $(f(\mu), \phi_0(\mu))$ be a smooth linearly AdS$_2$-stable single-scalar domain wall in which $\phi_0'(\mu)$ has isolated zeros (for example, an even localized-defect scalar bump with $\phi_0(-\mu) = \phi_0(\mu)$, $\phi_0'(0) = 0$). Then $c_{\mathrm{cap}} \ge c_{\mathrm{eff}}$ continues to hold.*

*Proof.* Embed the 1-scalar background into a 2-scalar system by adding an auxiliary decoupled massless field $\phi_{\mathrm{aux}}(\mu) = \epsilon\tanh\mu$ with $f_\epsilon$ adjusted at $O(\epsilon^2)$ so $\Phi_\epsilon(\mu) = (\phi_0')^2 + \epsilon^2\operatorname{sech}^4\mu > 0$ everywhere. Because the unperturbed wall is strictly linearly stable ($\lambda_{\min}(\mathbf{S}_\perp(\frac{9}{4})) > 0$), stability persists for all sufficiently small $\epsilon > 0$. Applying Theorem 1.4 at each $\epsilon > 0$ and letting $\epsilon \to 0^+$ (by continuous dependence of the resolvent and $B_\pm, s_*$) gives $c_{\mathrm{cap}} \ge c_{\mathrm{eff}}$. $\square$

---

## Section 2. Theorem 2: Disproof of the 1-Scalar Holographic Upper Bound $c_{\mathrm{cap}} \le c_{\mathrm{eff}}^2 / c_{LR}$

Basu and Jejjala [2, Eq. (4)] proved that for reflection-symmetric single-scalar walls, $c_{\mathrm{cap}} \le c_{\mathrm{eff}}^2 / c_{LR}$ (because $G_p^{(1)}(0, 0) > 0 \implies \mathcal{J}_1 > 0$), and showed that free fermions violate this upper bound. Theorem 1.4 reveals a sharp structural contrast: while $\mathbf{S}_\perp(\frac{9}{4}) > 0$ protects the **lower** bound $c_{\mathrm{cap}} \ge c_{\mathrm{eff}}$ universally, it does **not** force $\mathbf{L}_\perp(\frac{9}{4}) > 0$! Because $\mathbf{L}_\perp$ contains $-3f\omega^2$ whereas $\mathbf{S}_\perp = \mathbf{L}_\perp + k_p^2\mathbf{C}\mathcal{L}_z^{-1}\mathbf{C}^\dagger$ adds $+k_p^2\mathbf{C}\mathcal{L}_z^{-1}\mathbf{C}^\dagger \approx +4f\omega^2$ (net $+f\omega^2 > 0$ at large $k_p^2$), strong turning in field space drives $\mathbf{L}_\perp(\frac{9}{4})$ negative while keeping $\mathbf{S}_\perp(\frac{9}{4}) > 0$ strictly stable—making $\widetilde G_p(0, 0) < 0$ and $\mathcal{J}_2 < 0$.

**Theorem 2.1 (Explicit Smooth Linearly Stable 2-Scalar Counterexample to $c_{\mathrm{cap}} \le c_{\mathrm{eff}}^2 / c_{LR}$).** *Consider 3D Euclidean Einstein gravity coupled to two canonical scalars $(\phi_1, \phi_2)$ with flat target space $G_{IJ} = \delta_{IJ}$, Janus warp factor*
$$
f(\mu) = \frac{1 + \kappa\cosh(2\mu)}{2}, \qquad \kappa = \frac{1}{2}, \qquad \Phi(\mu) = \frac{3}{8 f(\mu)^2},
$$
*and turning profile $\theta(\mu) = \omega_0\tanh\mu$ with $\omega_0 = \frac{3}{2} < \frac{\pi}{2}$ (so $\omega(\mu) = \frac{3}{2}\operatorname{sech}^2\mu$ and $\phi_1'(\mu) = \sqrt{\Phi(\mu)}\cos\theta(\mu) > 0$ everywhere, defining a global embedded $C^\infty$ graph $\phi_2 = F(\phi_1)$ on $(-\phi_{1,\infty}, \phi_{1,\infty})$). Define the global $C^\infty$ potential*
$$
V(\phi_1, \phi_2) = -2 + a_1(\mu(\phi_1))\big(\phi_2 - F(\phi_1)\big) + \frac{1}{2}a_2(\mu(\phi_1))\big(\phi_2 - F(\phi_1)\big)^2,
\tag{2.1}
$$
*where $a_1(\mu) = 2\cos\theta(\mu)\sqrt{\Phi(\mu)}\,\omega(\mu)$ and $a_2(\mu) = \cos^2\theta\big[2\tan\theta\,\frac{a_1'}{\phi_1'} + \sin^2\theta\sec^2\theta\,\frac{\omega a_1}{\phi_1'}\big]$. Then:*
1. *$(\phi_1(\mu), \phi_2(\mu), f(\mu))$ is an exact smooth solution of the nonlinear 2-scalar Einstein equations (1.3) with $V_{NN}(\mu) \equiv 0$, obeying the null energy condition everywhere, with asymptotic AdS$_3$ vacua $\vec\phi_\pm = (\pm 0.58716117, 0.60690810)$ satisfying $V(\vec\phi_\pm) = -2$, $\nabla V(\vec\phi_\pm) = 0$, and $\nabla^2 V(\vec\phi_\pm) = 0$ (BF-safe marginal scalars $\Delta_1 = \Delta_2 = 2$).*
2. *The background is strictly linearly AdS$_2$-stable on the full line $(-\infty, \infty)$ (both even and odd perturbations): in the Schrödinger-conjugated form $U = \sqrt{f}\,u$, $\lambda_{\min}\big(\mathbf{S}_U(\frac{9}{4})\big) = +0.139205 > 0$ (even though $\lambda_{\min}(\mathbf{L}_U(\frac{9}{4})) = -2.858316 < 0$).*
3. *The exact 2-scalar subtraction is strictly negative, $\mathcal{J}_2 = -0.170322 < 0$ (compared to $\mathcal{J}_1 = +0.210189$), yielding:*
   $$
   \frac{c_{\mathrm{eff}}}{c} = \frac{\sqrt{3}}{2} \approx 0.866025 \;<\; \frac{c_{\mathrm{cap}}^{(1)}}{c} \approx 0.982878 \;<\; \frac{c_{\mathrm{eff}}^2}{c\,c_{LR}} = 1.140519 \;<\; \frac{c_{\mathrm{cap}}^{(2)}}{c} \approx 1.268260,
   $$
   *strictly violating Basu–Jejjala's upper bound by $+0.12774\,c$ ($+11.2\%$) while strictly satisfying $c_{\mathrm{cap}} > c_{\mathrm{eff}}$.*

*Verification & controls (`verify_all.py` §2).* Using stretched-grid Schrödinger conjugation ($\mu = \alpha\sinh\xi$, condition number $O(10^3)$), the 1-scalar benchmark matches Basu–Jejjala Table S1 (`0.98287`) to $8 \times 10^{-6}$, grid refinement from $M=160$ to $M=260$ shifts $\mathcal{J}_2$ by $< 5 \times 10^{-5}$, and direct finite-difference evaluation of $V(\phi_1, \phi_2)$ verifies the nonlinear background EOMs to $3.7 \times 10^{-9}$. As a negative control, increasing $\omega_0$ to $2.0$ crosses the tachyon threshold ($\lambda_{\min}(\mathbf{S}_U(\frac{9}{4})) = -1.05536 < 0$), confirming that linear stability is the exact boundary of Theorem 1.4.

We also test an **asymmetric** ($c_R / c_L = 8/3$) 2-scalar wall on the proposer's cubic warp factor $F(x) = \frac{1}{3}(1+x)(\frac{3}{2}-x)(1-\frac{x}{3})$ ($B_- = 1$, $B_+ = \frac{3}{2}$, $s_* = \sqrt{2}$) with $\omega(x) = 4.2\,F(x)^2$: at $1$-scalar ($\omega = 0$) we recover $J_1 = 0.168371$ (proposer certified interval $[0.1683837, 0.1684178]$) and $c_{\mathrm{cap}}^{(1)} / c_{\mathrm{eff}} = 1.458944$; turning on the second scalar preserves strict AdS$_2$ stability ($\lambda_{\min}(\mathbf{S}_u(\frac{9}{4})) = +0.530895 > 0$) while giving $J_2 = -0.116697 < 0$ and $c_{\mathrm{cap}}^{(2)} / c_{\mathrm{eff}} = 1.862091 > s_*\mathcal{H}(B_+, B_-) = 1.697056 > 1.092099$ (Theorem 1 lower bound).

---

## Section 3. Theorem 3: Exact Closed-Form Capacity for Arbitrary $K$-Brane Holographic Interfaces

Consider $K \ge 1$ pure-tension thin branes $Q_1, \dots, Q_K$ of tensions $\sigma_1, \dots, \sigma_K > 0$ joining $K + 1$ locally AdS$_3$ regions $j = 0, 1, \dots, K$ of radii $L_0, \dots, L_K$ (with common Newton constant $G_N$). Denote $R_i := 8\pi G_N \sigma_i$. The Israel junction conditions requiring an AdS$_2$ induced metric on every brane read
$$
\left|\frac{1}{L_i} - \frac{1}{L_{i-1}}\right| < R_i < \frac{1}{L_i} + \frac{1}{L_{i-1}} \qquad (i = 1, \dots, K).
\tag{3.1}
$$
Let $C \in \{0, 1, \dots, K\}$ be the region achieving the unique global minimum $L_C = \min_{0 \le j \le K} L_j$ and retaining its axis $r = L_C\sqrt{m_C(n)}$ (which hosts the RT/cosmic brane at $n=1$ and near $n=1$, yielding $c_{\mathrm{eff}} = \frac{3L_C}{2G_N}$ and $c_{\mathrm{cap}} = -\frac{3L_C}{4G_N}m_C'(1) = -\frac{1}{2}m_C'(1)\,c_{\mathrm{eff}}$).

**Theorem 3.1 (Arbitrary $K$-Brane Capacity Formula and Strict Lower Bound).** *Define the left and right total inverse-warp parameters*
$$
B_- := \frac{1}{L_0} + \sum_{i=1}^C R_i, \qquad B_+ := \frac{1}{L_K} + \sum_{i=C+1}^K R_i
\tag{3.2}
$$
*(with empty sums equal to zero when $C = 0$ or $C = K$). Then for every $K \ge 1$ and every $C \in \{0, \dots, K\}$:*
$$
c_{\mathrm{cap}} = c_{\mathrm{eff}}\,L_C\,\mathcal{H}(B_+, B_-) = \frac{2 L_C\,c_{\mathrm{eff}}}{B_-^{-1} + B_+^{-1}} \;>\; c_{\mathrm{eff}}, \qquad
c_{LR} = \frac{3}{G_N(B_+ + B_-)}, \qquad
c_{\mathrm{cap}} \le \frac{c_{\mathrm{eff}}^2}{c_{LR}}.
\tag{3.3}
$$

*Proof.* Parametrize region $j$ by mass $m_j(n)$ with $m_j(1) = 1$, and define the linearized flux across brane $Q_i$ (from region $i-1$ to region $i$) by $\delta q_i := \frac{\delta m_i - \delta m_{i-1}}{2 R_i}$. By the exact first-order angle variations of [1, Eqs. (S33)–(S35)], for every non-minimal interior region $j \in \{1, \dots, K-1\}\setminus\{C\}$:
- If region $j$ does **not** retain its axis, its two bounding branes $Q_j, Q_{j+1}$ have opposite signs of $k^{(0)}$, so the $\mp\frac{\pi}{2}\delta m_j$ terms cancel in $\delta(\Delta_{j,j} + \Delta_{j,j+1}) = 0$, leaving $\frac{\pi}{L_j}(\delta q_{j+1} - \delta q_j) = 0$.
- If region $j$ **does** retain a smooth axis, $\sqrt{m_j}(\Delta_{j,j} + \Delta_{j,j+1}) = 2\pi$ has $\Delta_{j,j} = \Delta_{j,j+1} = \pi$ at $n=1$; differentiating cancels $\frac{1}{2}(2\pi)\delta m_j$ against $(-\frac{\pi}{2} - \frac{\pi}{2})\delta m_j$, again yielding $\frac{\pi}{L_j}(\delta q_{j+1} - \delta q_j) = 0$.

Thus **Kirchhoff current conservation** holds identically along each chain:
- Left chain ($1 \le i \le C$): $\delta q_1 = \dots = \delta q_C =: I_L$. If $C > 0$, fixed exterior width $\delta W_0 = -\frac{\pi}{2}\delta m_0 + \frac{\pi}{L_0}\delta q_1 = 0$ gives $\delta m_0 = \frac{2}{L_0}I_L$; summing $\delta m_i - \delta m_{i-1} = 2 R_i I_L$ gives $\delta m_C = 2 B_- I_L$, so $I_L = \frac{\delta m_C}{2 B_-}$.
- Right chain ($C+1 \le i \le K$): $-\delta q_{C+1} = \dots = -\delta q_K =: I_R$. If $C < K$, $\delta W_K = 0$ similarly gives $I_R = \frac{\delta m_C}{2 B_+}$.
- At the cosmic-brane region $C$: if $0 < C < K$, $\delta[\sqrt{m_C}(\Delta_{C,C} + \Delta_{C,C+1})] = \frac{\pi}{L_C}(I_L + I_R) = -2\pi\delta n$. If $C = 0$ (exterior minimum, including the $K=1$ single-brane interface!), $\sqrt{m_0}(\pi + \Delta_{0,1}) = \frac{2\pi}{n}$ differentiates to $\frac{\pi}{2}\delta m_0 + \frac{\pi}{L_0} I_R = -2\pi\delta n$, which is identical upon setting $I_L := \frac{L_0}{2}\delta m_0 = \frac{\delta m_0}{2 B_-}$ with $B_- = \frac{1}{L_0}$ (and analogously for $C = K$).

In every case, $\frac{m_C'(1)}{2}(B_-^{-1} + B_+^{-1}) = -2 L_C$, yielding $c_{\mathrm{cap}}/c_{\mathrm{eff}} = -\frac{1}{2}m_C'(1) = L_C \mathcal{H}(B_+, B_-)$. Finally, telescoping the Israel junction bounds (3.1) gives
$$
B_- = \frac{1}{L_0} + \sum_{i=1}^C R_i > \frac{1}{L_0} + \sum_{i=1}^C\left(\frac{1}{L_i} - \frac{1}{L_{i-1}}\right) = \frac{1}{L_C}, \qquad
B_+ = \frac{1}{L_K} + \sum_{i=C+1}^K R_i > \frac{1}{L_K} + \sum_{i=C+1}^K\left(\frac{1}{L_{i-1}} - \frac{1}{L_i}\right) = \frac{1}{L_C},
$$
(with strict inequality on at least one side when $C \in \{0, K\}$, since $K \ge 1$). Hence $\mathcal{H}(B_+, B_-) > \frac{1}{L_C}$ and $c_{\mathrm{cap}} > c_{\mathrm{eff}}$, while $\mathcal{H}(B_+, B_-) \le \frac{B_+ + B_-}{2}$ gives $c_{\mathrm{cap}} \le c_{\mathrm{eff}}^2 / c_{LR}$. Verified against direct numerical linear-system solves for $K = 1, 2, 4, 5$ (both interior and exterior $C$) to $10^{-12}$ in `verify_all.py` §3. $\square$

---

## Section 4. Theorem 4: Multi-Channel Free Boson & Free Fermion Interfaces ($c_L \ne c_R$) and All-Index Escort Bound

**Theorem 4.1 (Multi-Channel Free CFTs with Arbitrary $N_L, N_R$ and Arbitrary $n > 0$).** *Consider a conformal linear-scattering interface joining $N_L$ left and $N_R$ right free bosons (possibly compactified on arbitrary Narain lattices $\Gamma_L, \Gamma_R$ with $c_L = N_L, c_R = N_R$), or $N_L$ left and $N_R$ right free Majorana ($c_\alpha = N_\alpha/2$) or Dirac ($c_\alpha = N_\alpha$) fermions, defined by a conformal scattering matrix*
$$
S = \begin{pmatrix} R_L & T_{LR} \\ T_{RL} & R_R \end{pmatrix} \in O(N_L + N_R) \quad (\text{or } U(N_L + N_R) \text{ for complex/Dirac fields}).
$$
*Let $r = \min(N_L, N_R)$ and let $s_1, \dots, s_r \in [0, 1]$ be the singular values of the transmission block $T_{LR}$ (equivalently $s_k^2$ are the eigenvalues of $T_{LR}^\dagger T_{LR}$ on its $r$-dimensional support). Then:*
1. *For every real replica index $n > 0$, the leading logarithmic coefficient $F(n)/\ell$ decomposes additively into $r$ independent single-channel interfaces of transmissions $s_k^2$ (any Narain zero-mode lattice sum contributes only $O(1)$ as $\ell \to \infty$).*
2. *Every escort state $\rho_A(n) = \rho_A^n / \operatorname{Tr}\rho_A^n$ ($n > 0$) obeys the capacity-over-entropy bound*
   $$
   C(n) - \widetilde{S}(n) = \frac{\ell}{\pi^2}\sum_{k=1}^r \int_0^\infty \frac{n^2 \omega_k(x)\big(\omega_k(x) - x\omega_k'(x)\big)}{(\sinh \text{ or } \cosh)^2(n\omega_k(x))}\,dx + o(\ell) \;\ge\; 0
   \tag{4.1}
   $$
   *(multiplied by 2 for Dirac fermions), where $\omega_k(x) = \operatorname{arsinh}(\sinh x / s_k)$ (bosons) or $\operatorname{arcosh}(\cosh x / s_k)$ (fermions). Equivalently, $\tilde q(n^2) := -n E_0(n)$ is globally convex in $n^2 > 0$ and $\frac{S_n/\ell}{1 + 1/n}$ is monotonically nonincreasing for all $n > 0$.*
3. *At $n = 1$, $c_{\mathrm{cap}} \ge c_{\mathrm{eff}}$, with **exact equality** $c_{\mathrm{cap}} = c_{\mathrm{eff}}$ if and only if $s_k \in \{0, 1\}$ for all $k = 1, \dots, r$, i.e., if and only if $T_{LR}^\dagger T_{LR}$ is an orthogonal projection.*

*Proof.* Conformal flux conservation $T_L - \bar T_L = T_R - \bar T_R$ at $x = 0$ is equivalent to $S^\dagger S = I_{N_L + N_R}$. By the CS decomposition of $O(N_L + N_R)$ (or $U(N_L + N_R)$), there exist independent bulk rotations $U_L, V_L \in O(N_L)$ (or $U(N_L)$) on the left and $U_R, V_R \in O(N_R)$ (or $U(N_R)$) on the right—which are exact symmetries of the free bulk Hamiltonians $H_L, H_R$ and preserve the entanglement spectrum of $\rho_A$—bringing $S$ into block-diagonal form consisting of $r$ independent $2 \times 2$ blocks with transmission amplitudes $s_k \in [0, 1]$ plus $|N_L - N_R|$ decoupled totally reflecting $1 \times 1$ blocks. For compact bosons on $T^{N_L} \times T^{N_R}$, the closed-channel replica partition function factorizes as $Z_n(\ell) = Z_n^{\mathrm{osc}}(\ell) Z_n^{\mathrm{zero}}(\ell)$, where $Z_n^{\mathrm{zero}}(\ell) = \sum_{\vec v \in \Lambda_n} e^{-\ell Q_n(\vec v)}$ with $Q_n \ge 0$ and $Q_n(\vec 0) = 0$ obeys $\frac{1}{\ell}\log Z_n^{\mathrm{zero}}(\ell) \to 0$. For each single channel $k$ with $s_k \in (0, 1]$, integrating $\widetilde S_k(n) = \frac{\ell}{\pi^2}\int_0^\infty h(2n\omega_k(x))\,dx$ by parts using $h'(z) = -\frac{z}{4\sinh^2(z/2)}$ (boson) or $-\frac{z}{4\cosh^2(z/2)}$ (fermion) with vanishing boundary terms gives
$$
\frac{\widetilde S_k(n)}{\ell} = \frac{1}{\pi^2}\int_0^\infty \frac{n^2 x\,\omega_k'(x)\,\omega_k(x)}{(\sinh \text{ or } \cosh)^2(n\omega_k(x))}\,dx, \qquad
\frac{C_k(n)}{\ell} = \frac{1}{\pi^2}\int_0^\infty \frac{n^2 \omega_k(x)^2}{(\sinh \text{ or } \cosh)^2(n\omega_k(x))}\,dx,
$$
yielding (4.1). For bosons, $\omega_k(0) = 0$ and $\omega_k''(x) = -\frac{(1-s_k^2)s_k\sinh x}{(s_k^2 + \sinh^2 x)^{3/2}} < 0$ for $0 < s_k < 1$ implies $\omega_k(x) - x\omega_k'(x) > 0$ for all $x > 0$; for fermions, $\omega_k(x) > x$ and $0 < \omega_k'(x) = \frac{\sinh x}{\sqrt{\sinh^2 x + 1 - s_k^2}} < 1$ gives $\omega_k(x) - x\omega_k'(x) > 0$ for all $x > 0$. Both vanish identically iff $s_k \in \{0, 1\}$, establishing the exact projection characterization. Verified in `verify_all.py` §4. $\square$

---

## Section 5. Theorem 5: General Unitary 2D CFT Universal Identities

### 5.1 Exact All-$n$ Symmetric-Interval Rényi Curvature

For an interval $[-a, b]$ straddling a conformal interface at $x = 0$, parametrize $X := \log\frac{(a+b)^2}{4ab} = \log\cosh^2 u$. By [3, Eqs. (2), (S30)],
$$
F_{[-a,b]}(n) := \log\operatorname{Tr}\rho_{[-a,b]}^n = -\Delta_L(n)\log\frac{2a}{\epsilon} - \Delta_R(n)\log\frac{2b}{\epsilon} + (1 - n)F_n(u), \qquad
\Delta_\alpha(n) = \frac{c_\alpha}{12}\left(n - \frac{1}{n}\right).
$$
Expanding $S(a, b) = -F'_{[-a,b]}(1)$ and $C(a, b) = F''_{[-a,b]}(1)$ gives
$$
S(a, b) = \frac{c_L}{6}\log\frac{2a}{\epsilon} + \frac{c_R}{6}\log\frac{2b}{\epsilon} + \log g + \Phi(X), \qquad
C(a, b) = \frac{c_L}{6}\log\frac{2a}{\epsilon} + \frac{c_R}{6}\log\frac{2b}{\epsilon} + G(X),
\tag{5.1}
$$
with $\Phi(0) = G(0) = 0$ (since at $a = b$ the boundary entropy $\log g$ enters $F(n)$ linearly as $(1-n)\log g$), $\Phi'(\infty) = \frac{c_{\mathrm{eff}}}{6}$, and $G'(\infty) = \frac{c_{\mathrm{cap}}}{6}$ (from the leading boundary twist operator $\widehat\Delta_*(n)$ in the BOPE [3, §E]).

**Theorem 5.1 (Universal All-$n$ Symmetric-Interval Rényi Curvature).** *For any conformal interface between compact unitary 2D CFTs satisfying the regulator-removal Assumption (A) of [3] on the $n$-sheeted cylinder of period $2\pi n$, and for every integer $n \ge 1$:*
$$
\left.\partial_a \partial_b F_{[-a,b]}(n)\right|_{a=b=\ell} = \frac{c_{LR}}{24\ell^2}\left(n - \frac{1}{n}\right).
\tag{5.2}
$$
*Under Carlson analytic continuation in $n$ to $n = 1$, both entropy and capacity share the identical universal slope at the symmetric interval:*
$$
G'(0) = \Phi'(0) = \frac{c_{LR}}{6}, \qquad c_{\mathrm{cap}} - c_{\mathrm{eff}} = 6\int_0^\infty \big[G''(X) - \Phi''(X)\big]\,dX.
\tag{5.3}
$$

*Proof.* Under the conformal map $w = s + i\tau = \log\frac{z + \ell}{\ell - z}$ [3, Eq. (8)], the $n$-sheeted replica manifold for the symmetric interval $[-\ell, \ell]$ is a cylinder of circumference $\beta = 2\pi n$ with the interface along the straight line $s = 0$. Moving $-a = -\ell - \delta a$ and $b = \ell + \delta b$ via disjoint smooth profiles $\xi_L(s)$ (supported in $s < 0$) and $\xi_R(s)$ (supported in $s > 0$) with $\int \xi_\alpha'(s)\,ds = 1$ inserts $\delta I = \delta a\,V_L^{(n)} + \delta b\,V_R^{(n)}$ with $V_{LR}^{(n)} = 0$, where
$$
V_\alpha^{(n)} = \frac{1}{2\pi\ell}\int ds\,\xi_\alpha'(s)\int_0^{2\pi n} d\tau\,\big[(1 + \cosh w) T_\alpha(w) + (1 + \cosh\bar w)\bar T_\alpha(\bar w)\big].
$$
On the infinite cylinder of period $2\pi n$ (Assumption (A)), mixed-chirality correlators vanish and conformal symmetry fixes the connected stress-tensor two-point function across the straight interface uniquely for $s_1 < 0 < s_2$:
$$
\langle T_L(w_1) T_R(w_2)\rangle_{\beta=2\pi n, c} = \frac{c_{LR}}{2\big[2n\sinh\!\left(\frac{w_1 - w_2}{2n}\right)\big]^4} = \frac{c_{LR}}{12 n^4}\sum_{k=2}^\infty k(k^2 - 1)\,e^{\frac{k}{n}(w_1 - w_2)}.
$$
Because $1 + \cosh(s + i\tau) = 1 + \frac{1}{2}e^s e^{i\tau} + \frac{1}{2}e^{-s} e^{-i\tau}$ contains only integer frequencies $m \in \{0, \pm 1\}$ in $\tau$, the integral over $\tau_1, \tau_2 \in [0, 2\pi n]$ selects **exclusively** the single harmonic $k = n$ (zero for $n = 1$, confirming $\partial_a\partial_b\log Z_1 = 0$; nonzero for every integer $n \ge 2$). In the $k = n$ term, $e^{s_1 - s_2} \cdot \frac{1}{2}e^{-s_1} \cdot \frac{1}{2}e^{s_2} = \frac{1}{4}$ is independent of $s_1, s_2$, and integrating over $\tau_1, \tau_2$ and $s_1, s_2$ gives (including the equal antiholomorphic term):
$$
\left.\partial_a\partial_b F_{[-a,b]}(n)\right|_{a=b=\ell} = \langle V_L^{(n)} V_R^{(n)}\rangle_{\beta=2\pi n, c} = 2\cdot\frac{1}{(2\pi\ell)^2}\cdot\frac{c_{LR}}{12 n^4}\cdot n(n^2 - 1)\cdot\frac{1}{4}(2\pi n)^2 = \frac{c_{LR}}{24\ell^2}\left(n - \frac{1}{n}\right).
$$
Since $\left.\partial_a\partial_b X\right|_{a=b=\ell} = -\frac{1}{2\ell^2}$, the coefficient of $X$ in $F_{[-a,b]}(n)$ is $-\frac{c_{LR}}{12}(n - \frac{1}{n})$; differentiating once and twice at $n = 1$ gives $\Phi'(0) = G'(0) = \frac{c_{LR}}{6}$ and (5.3). Verified numerically for $n = 1, \dots, 5$ to $10^{-12}$ in `verify_all.py` §5. $\square$

### 5.2 Universal Weak-Transmission Asymptotics Around Any Factorized Interface

**Theorem 5.2 (Weakly Coupled Unitary BCFTs).** *Let $\mathrm{CFT}_L$ and $\mathrm{CFT}_R$ be any two unitary 2D CFTs with conformal boundary conditions $|B_L\rangle, |B_R\rangle$ at $x = 0$, coupled by a marginal bilocal boundary primary $\delta I = g \int_{-\infty}^\infty dy\,\psi_L(y)\psi_R(y)$ with arbitrary $\Delta_L \in (0, 1)$, $\Delta_R = 1 - \Delta_L$ (normalized so $\langle\psi_\alpha(y_1)\psi_\alpha(y_2)\rangle_{\mathrm{UHP}} = |y_1 - y_2|^{-2\Delta_\alpha}$), along a weak conformal interface branch as $g \to 0$. Then the leading connected ring contribution to $F(n)$ at order $O(g^{2n})$ involves **only** universal boundary two-point functions (no four- or higher-point functions enter), giving*
$$
\frac{F(n)}{\ell} = \int_{-\infty}^\infty \frac{d\omega}{2\pi}\Big[\big(g^2 W_{\Delta_L}(\omega)\big)^n - n g^2 W_{\Delta_L}(\omega)\Big] + o(g^{2n}, g^2), \qquad
W_{\Delta_L}(\omega) := \frac{|\Gamma(\Delta_L + i\omega)|^2\,|\Gamma(1 - \Delta_L + i\omega)|^2}{\Gamma(2\Delta_L)\Gamma(2 - 2\Delta_L)},
\tag{5.4}
$$
*with $\int_{-\infty}^\infty \frac{d\omega}{2\pi} W_{\Delta_L}(\omega) = 1$ identically for all $\Delta_L \in (0, 1)$. Differentiating at $n = 1$ yields*
$$
c_{\mathrm{eff}} = 6 g^2\!\left[\log\frac{1}{g^2} + 1 - \mathcal{I}_1(\Delta_L)\right] + o(g^2), \qquad
c_{\mathrm{cap}} = 6 g^2\!\left[\Big(\log\frac{1}{g^2}\Big)^2 - 2\mathcal{I}_1(\Delta_L)\log\frac{1}{g^2} + \mathcal{I}_2(\Delta_L)\right] + o(g^2),
\tag{5.5}
$$
*where $\mathcal{I}_m(\Delta_L) = \int_{-\infty}^\infty \frac{d\omega}{2\pi} W_{\Delta_L}(\omega)(\log W_{\Delta_L}(\omega))^m$. Consequently, $\frac{c_{\mathrm{cap}}}{c_{\mathrm{eff}}} = \log\frac{1}{g^2} + O(1) \to +\infty$ universally.*

*Proof.* On the $n$-sheeted replica cylinder $w = u + i\theta$ ($u \in [0, \ell]$, $\theta \in [0, 2\pi n)$), the unperturbed ($g = 0$) factorized geometry splits into $2n$ alternating decoupled strips $R_1, L_1, R_2, L_2, \dots, R_n, L_n$ of width $\pi$, separated by $2n$ interface lines $\theta_m = \frac{\pi}{2} + m\pi$ ($m = 0, \dots, 2n-1$). Same-line contractions cancel identically between $\log Z_n$ and $n\log Z_1$. For any connected diagram linking all $2n$ strips around the $\theta$-circle, at least one insertion of $g\psi_L\psi_R$ is required on each of the $2n$ lines, giving a unique leading ring diagram at order $O(g^{2n})$ with combinatorial factor $\frac{(2n)!}{(2n)!} = 1$. On each strip of width $\pi$, mapping to the upper half plane $\zeta = e^w$ fixes the opposite-edge boundary two-point function universally to $K_\Delta(u_1 - u_2) = (2\cosh\frac{u_1 - u_2}{2})^{-2\Delta}$, whose Fourier transform is $\widehat K_\Delta(\omega) = \frac{|\Gamma(\Delta + i\omega)|^2}{\Gamma(2\Delta)}$. Since each strip receives exactly two insertions (one on each edge), no four-point function appears at this order. Convolution around the $2n$-step ring yields $\ell \int \frac{d\omega}{2\pi} [g^2 \widehat K_{\Delta_L}(\omega)\widehat K_{\Delta_R}(\omega)]^n$. Subtracting $n$ times the $n=1$ term gives (5.4), which is holomorphic and bounded in $\operatorname{Re} n \ge 1$ and matches the exact Majorana fermion ($s = 2\pi g$, $\Delta_L = \Delta_R = \frac{1}{2}$) to $O(s^2)$ (relative error $2.5 \times 10^{-10}$ in $c_{\mathrm{cap}}$ at $s = 10^{-4}$, verified in `verify_all.py` §5). $\square$

---

## Section 6. Theorem 6: Spectral No-Go Obstruction & BKM Cramér–Rao Analysis

To clarify precisely what hypotheses a general non-perturbative proof of PC-90143 must use, we prove an exact obstruction ruling out any proof based solely on scale invariance, Cardy UV asymptotics, and abstract quantum-information inequalities.

**Theorem 6.1 (Spectral & Thermodynamic No-Go Theorem).**
1. *Let $\rho_A(\ell) := \rho_{\mathrm{CFT}}(\ell) \otimes \rho_q^{\otimes \lfloor b\ell \rfloor}$ where $\rho_{\mathrm{CFT}}(\ell)$ is the vacuum reduced density matrix of a homogeneous 2D CFT of central charge $c_0 > 0$ on $[0, L]$, $b > 0$, and $\rho_q = \operatorname{diag}(p, 1-p)$ is a single-qubit state (for example $p = \frac{1}{2}$). Then $\rho_A(\ell)$ is a genuine finite-dimensional (at fixed cutoff) positive-definite density matrix with integer eigenvalue multiplicities whose leading cumulant generating function $f(n) := \lim_{\ell\to\infty} \frac{1}{\ell}\log\operatorname{Tr}\rho_A(\ell)^n = \frac{c_0}{12}(n^{-1} - n) + b\log(p^n + (1-p)^n)$ obeys:*
   - *exact convexity $f''(n) > 0$ and normalization $f(1) = 0$;*
   - *exact Cardy UV $1/n$ asymptotics $\lim_{n\to 0^+} n f(n) = \frac{c_0}{12} > 0$;*
   - *exact linear IR min-entropy asymptotics $f(n) \sim -n(\frac{c_0}{12} - b\log\max(p, 1-p))$ as $n \to \infty$;*
   - *exact rescaling $f_\lambda(n) = \frac{1}{1+\lambda}f(n)$ under $\ell \mapsto \frac{\ell}{1+\lambda}$;*
   *yet at $p = \frac{1}{2}$, $c_{\mathrm{eff}} = c_0 + 6b\log 2 > c_0 = c_{\mathrm{cap}}$, strictly violating $c_{\mathrm{cap}} \ge c_{\mathrm{eff}}$.*
2. *Similarly, the infinitely divisible Poisson-convolved cumulant generating function $f(n) = \frac{c_0}{12}(n^{-1} - n) + b(e^{-\alpha n} - n e^{-\alpha})$ ($c_0, b, \alpha > 0$) obeys all four properties above yet satisfies*
   $$
   c_{\mathrm{cap}} - c_{\mathrm{eff}} = 6 b e^{-\alpha}\big(\alpha^2 - \alpha - 1\big) < 0 \qquad \forall\,\alpha \in \left(0, \frac{1 + \sqrt{5}}{2}\right).
   \tag{6.1}
   $$
3. *(Quantum BKM Cramér–Rao bound and pinching obstruction.)* *For any smooth family of states $\sigma(\lambda)$ on $\mathcal{H}_A$ with $\sigma(0) = \rho_A$, the Gibbs variational principle $F(n) = \sup_\sigma [S(\sigma) - n\operatorname{Tr}(\sigma K_A)]$ yields*
   $$
   C_A \;\ge\; \frac{\big(\left.\partial_\lambda S(\sigma(\lambda))\right|_{\lambda=0}\big)^2}{\left.\partial_\lambda^2 D\big(\sigma(\lambda)\,\|\,\rho_A\big)\right|_{\lambda=0}} = \frac{\big(\operatorname{Tr}(\sigma'(0) K_A)\big)^2}{g_{\mathrm{BKM}}(\sigma'(0), \sigma'(0))}.
   \tag{6.2}
   $$
   *For the conformally dilated interface state $\sigma(\lambda) \propto e^{-\frac{\pi(1+\lambda)}{2}H_R}\widehat{\mathcal{I}}^\dagger e^{-\pi(1+\lambda)H_L}\widehat{\mathcal{I}} e^{-\frac{\pi(1+\lambda)}{2}H_R}$, exact scale invariance gives $F_{\sigma(\lambda)}(n) = \frac{1}{1+\lambda}F(n) + o(\ell)$ and $\partial_\lambda S|_0 = -S_A$. However, global sorted-eigenvalue pinching of $\sigma(\lambda)$ into the eigenbasis of $\rho_A$ yields classical Fisher information $g_{\mathrm{diag}} = \mathbb{E}_{\rho_A}[(E'(0))^2] = \frac{S_A^2}{C_A}$, collapsing (6.2) to the tautology $C_A \ge C_A$, while unpinched $\sigma(\lambda)$ suffers a large off-diagonal basis-rotation penalty $g_{\mathrm{off}}$ (verified explicitly on the Dirac fermion interface).*

*Proof.* Parts (1)–(2) follow by direct differentiation (verified in `verify_all.py` §5). For (6.2), setting $F_{\mathrm{trial}}(n) = S(\sigma(\alpha(n-1))) - n\operatorname{Tr}(\sigma(\alpha(n-1))K_A)$ satisfies $F(n) \ge F_{\mathrm{trial}}(n)$ with equality in value and first derivative at $n=1$; taking $\partial_n^2|_{n=1}$ gives $C_A \ge -2\alpha\operatorname{Tr}(\sigma'(0)K_A) - \alpha^2 g_{\mathrm{BKM}}(\sigma'(0), \sigma'(0))$, and maximizing over $\alpha \in \mathbb{R}$ gives (6.2). Under global sorted-spectrum tracking $\frac{1}{1+\lambda}\Sigma((1+\lambda)\varepsilon_i(\lambda)) = \Sigma(\varepsilon_i(0))$ (where $\Sigma(\varepsilon) = \inf_{n>0}[f(n) + n\varepsilon]$), differentiating at $\lambda = 0$ gives $\varepsilon'(0) = \frac{\Sigma(\varepsilon)}{\Sigma'(\varepsilon)} - \varepsilon$. Expanding around the $n=1$ saddle point ($\Sigma'(\varepsilon_*) = 1$, $\Sigma(\varepsilon_*) = \varepsilon_* = S_A/\ell$, $\Sigma''(\varepsilon_*) = -\ell/C_A$) gives $\varepsilon'(0) = \frac{S_A}{C_A}\delta\varepsilon + O(\delta\varepsilon^2)$, whence $g_{\mathrm{diag}} = \ell^2(\frac{S_A}{C_A})^2\operatorname{Var}(\delta\varepsilon) = \frac{S_A^2}{C_A}$. $\square$

---

## References

All references below were directly opened and inspected in this session (see `sources.md`):
- [1] Y. Kusuki, K. Suzuyama, and Y. Tang, *Entanglement Requires Fluctuations at Conformal Interfaces*, arXiv:2610.02309v1 (1 Oct 2026).
- [2] P. Basu and V. Jejjala, *Bounds on entanglement fluctuations at holographic interfaces*, arXiv:2611.29699v1 (22 Nov 2026).
- [3] E. Gramaglia, A. Karch, H. Ooguri, and M. Wang, *Entanglement Across A Conformal Interface Is Bounded Below By Energy Transmission*, arXiv:2611.39186v1 (29 Nov 2026).
- [4] X. Zhang and Z. Cui, *Physics Commons Proposal PC-90143 (GitHub Issue #1783) and companion repository materials* (`README.md`, `statement.md`, `response.md`, `example.md`, `free.py`, `shoot.py`, `trace.jsonl`, commit `d02f54f985d7ecb33c681b95bd3dea9ec7242204`, 16 Dec 2026).
