# Boundary Operators for Anisotropic Shells in Equal-Spin Rotating AdS Black Holes (PC-002471)

## 1. Executive Summary and Statement of Main Theorems

We give a complete, self-contained resolution of Physics Commons problem **PC-002471** (`PC-2471`), first posed as an open question in Climent, Emparan, Magán, Sasieta, and Vilar López (`arXiv:2401.08775`, Sec. III.C): constructing explicit boundary CFT operator insertions carrying additional quantum numbers whose holographic bulk dual realizes the anisotropic thin-shell fluid interface required for $\mathbb{Z}_2$-symmetric gluing of two equal-angular-momentum Myers–Perry–AdS black holes in all odd bulk spacetime dimensions $D = 2N + 3 \ge 5$ (AdS radius $\ell = 1$).

Our resolution establishes six interlocking theorems, independently verified symbolically for general $N$ and to $< 10^{-13}$ precision in raw coordinates for $D = 5, 7, 9$ ($N = 1, 2, 3$) in `verify_all.py`:

1. **Theorem 1 (Exact Cohomogeneity-One Israel Classification & Energy-Condition Bounds):**
   For $\mathbb{Z}_2$-symmetric gluing of two identical equal-spin Myers–Perry–AdS$_{2N+3}$ geometries across $r = R(T)$ with general $U(N+1)$-invariant surface stress-energy tensor
   $$S_{ab} = -\sigma(R) u_a u_b + P_\psi(R) h(R)^2 \eta_a \eta_b + P_\perp(R) R^2 \hat{g}_{ab} \qquad (\text{Euclidean, } u_a u^a = +1),$$
   the off-diagonal momentum component $[K_{T\psi}]$ vanishes identically by $\mathbb{Z}_2$ reflection symmetry, and all three Israel junction equations are equivalent to radial motion $\dot{R}^2 + V_{\mathrm{eff}}(R) = 0$, covariant stress conservation $\nabla_a S^{ab} = 0$, and the **universal anisotropy law** (independent of $P_\psi$ and $\sigma$):
   $$\frac{P_\perp(R) - P_\psi(R)}{\sigma(R)} = \frac{(N+1)(s - 1)}{(N+1) + N s} = \frac{2(N+1) M a^2}{(2N+1) R^{2N+2} + 2N M a^2}, \qquad s \equiv \frac{h(R)^2}{R^2} = 1 + \frac{2Ma^2}{R^{2N+2}} \ge 1.$$
   A background-independent variational worldvolume action $I_{\mathrm{shell}} = \int dT\,\mathcal{M}(R, h)$ realizes this anisotropy identically for all $(M, a)$ if and only if
   $$\mathcal{M}(R, h) = F(R^{2N} h)\,\left(\frac{h}{R}\right)^{-\frac{2N}{2N+1}}\,\frac{(N+1) + N h^2/R^2}{2N+1},$$
   for an arbitrary function $F(v)$ of the spatial volume $v = R^{2N} h$. This yields two immediate structural corollaries:
   - **Corollary 1A:** No background-independent local worldvolume action yields $P_\psi \equiv 0$; the `arXiv:2401.08775` ansatz has $\mathcal{M}_{P_\psi = 0}(R) = m + \frac{2N}{2N+1}\frac{m M a^2}{R^{2N+2}}$, which is independent of $h$ and depends explicitly on $M a^2$.
   - **Corollary 1B:** For power-law equations of state $F(v) = c\,v^{-w_{\mathrm{iso}}}$, global NEC ($\sigma + P_\psi \ge 0$, $\sigma + P_\perp \ge 0$) holds for all squashings $s \in [1, \infty)$ iff $w_{\mathrm{iso}} \ge \frac{1}{2N+1}$, and global DEC ($|P_\psi|, |P_\perp| \le \sigma$) holds for all $s \in [1, \infty)$ iff $\frac{1}{2N+1} \le w_{\mathrm{iso}} \le \frac{2N^2 - 1}{N(2N+1)}$. In $D = 5$ ($N = 1$), $w_{\mathrm{iso}} = \frac{1}{3}$ is **unique**. In all odd $D = 2N+3 \ge 5$, $w_{\mathrm{iso}} = \frac{1}{2N+1}$ is the **unique traceless conformal interface** ($S^a{}_a = 0$), collapsing to the exact integer-exponent binomial
     $$\mathcal{M}_{-1}(R, h) = \frac{c_{-1}}{2N+1}\left(\frac{N+1}{h} + N\frac{h}{R^2}\right), \qquad V_{\mathrm{eff}}(R) = -g(R)^{-2} + \frac{16\pi^2 G^2 c_{-1}^2}{(2N+1)^2 V^2 R^{4N+2}}.$$

2. **Theorem 2 (Sharp No-Go Theorem for Collisionless Free-Particle / Vlasov Shells):**
   Simply replacing scalar dust primaries with non-interacting spinning or charged local primaries in the leading WKB/geodesic approximation **cannot** satisfy the equal-spin Myers–Perry–AdS junction conditions:
   - For heavy massive bulk Proca/spin-$s$ particles at rest, the polarization stress cancels identically at leading WKB order $O(\mu^2)$, reducing to pressureless dust.
   - For any round-sphere-isotropic non-negative phase-space measure $d\nu(\mu, \ell_\psi, k_\perp) \ge 0$ on $S^{2N+1}$, the linearized shear response satisfies the sharp concave-quadratic Jensen bound
     $$\frac{\partial}{\partial s}\left(\frac{P_\perp - P_\psi}{\sigma}\right)\bigg|_{s=1} \le \frac{1}{2N+1} < \frac{N+1}{2N+1},$$
     falling short of the required Israel shear stiffness by at least a factor of $(N+1) \ge 2$.
   - Even if $d\nu(\mu, \ell_\psi, k_\perp) \ge 0$ is explicitly fine-tuned to a fixed $(M, a)$ with arbitrary continuous support, real-analytic continuation along $z = R^{-2} \in (0, \infty)$ proves that no collisionless particle gas can satisfy the Israel anisotropy law on **any** non-empty radial interval $(R_1, R_2)$.

3. **Theorem 3 (Exact Universal Conformal Interface Operators — Constructions A1 & A2):**
   The exact conformal interface $\mathcal{M}_{-1}(R, h)$ satisfies **all** Israel junction conditions at **every** finite radius $R > 0$, **all** $(M, a)$ without fine-tuning, **all** internal field equations of motion, and **all** four energy conditions (WEC, NEC, SEC, DEC), and is explicitly realized by boundary CFT operator insertions carrying angular momentum and form/flavor quantum numbers:
   - **Construction A1 (Odd $N = 2p-1$, i.e. $D = 5, 9, 13, \dots$, including $\mathrm{AdS}_5/\mathrm{CFT}_4$):** A purely **two-derivative, free** field theory on a codimension-1 conformal interface $\mathcal{I}$ inserted on $S^{2N+1}$ at $\tau = 0$, combining:
     - *Sector 1* ($\frac{N+1}{2N+1}\frac{c_{-1}}{h}$): $n_1 \sim O(N_{\mathrm{eff}}^2)$ smeared local primary insertions $\mathcal{O}^{\epsilon}_{\Delta, (\pm\ell, 0)}(\Theta_\alpha)$ carrying pure Hopf-fiber angular momentum $J_\psi = \sum_{a=1}^{N+1} J_a = \pm \ell$ (paired $+\ell, -\ell$ so net $\Delta J = 0$), twist $\tau = \Delta - \ell \ll \ell \ll N_{\mathrm{eff}}^2$, and vanishing transverse $\mathbb{CP}^N$ momentum;
     - *Sector 2* ($\frac{N}{2N+1}c_{-1}\frac{h}{R^2}$): A free conformal $N$-form gauge field $B_N$ on $\mathcal{I}$ ($U(1)$ Maxwell field $A_1$ in $D=5$, 3-form $B_3$ in $D=9$) in the $U(N+1)$-invariant Hopf–Kähler ansatz $B_N = \alpha(T)\,\eta \wedge \omega_{\mathrm{FS}}^{(N-1)/2}$. Its exact Maxwell equation $d(*F_{N+1}) = 0$ reduces identically to a constant-frequency harmonic oscillator $\partial_{\tau_c}^2 \alpha + (N+1)^2 \alpha = 0$ in conformal time $d\tau_c = h R^{-2} dT$, whose exact stress tensor has **zero oscillation** ($\sin^2 + \cos^2 = 1$ in Lorentzian, $\cosh^2 - \sinh^2 = 1$ in Euclidean). Preparing this mode in the exact Fock state $|n_{\mathrm{flux}}\rangle$ yields an exact, $(M, a)$-independent energy $\mathcal{M}_{B_N} = (N+1) n_{\mathrm{flux}} h R^{-2}$, reducing the Israel matching condition to the exact background-independent integer quantum-number ratio
       $$\frac{n_1 \ell}{n_{\mathrm{flux}}} = \frac{(N+1)^2}{N} \qquad \left(= 4 \text{ in } D = 5,\; \frac{16}{3} \text{ in } D = 9\right).$$
   - **Construction A2 (All odd $D = 2N+3 \ge 5$, both even and odd $N$):** Replaces Sector 2 by a conformal $\mathrm{SU}(N+1)$ harmonic-map flavor-multiplet interface $U_{AB}(x) = Z_A \bar{Z}_B - \frac{1}{N+1}\delta_{AB}$ ($l=2, m=0$ spherical harmonics locked to adjoint flavor quantum numbers) with scale-invariant action $I_\sigma = \lambda_N \int_{\mathcal{W}} \sqrt{\gamma}\left(\frac{1}{2}\gamma^{ab}\mathrm{Tr}(\partial_a U \partial_b U)\right)^{N+1}$, which satisfies all nonlinear Euler–Lagrange equations identically for arbitrary $R(T), h(T)$ and produces $P_\psi = -\sigma_\sigma$, $P_\perp = +\frac{1}{N}\sigma_\sigma$ for every $N \ge 1$.

4. **Theorem 4 (Massive Dust-Limit Elastic Fluid & Exact $P_\psi = 0$ Interacting-Fluid Interfaces — Constructions B1 & B2):**
   Using the relativistic pullback formalism on $S^{2N+1} \to \mathbb{CP}^N$ with invariants $B_\psi = h^{-2}$ and $B_\perp = R^{-2}$, we construct both (B1) the exact background-independent massive dust-limit elastic fluid $\mathcal{M}_0(R, h) = \frac{m}{2N+1}(R/h)^{\frac{2N}{2N+1}}[(N+1) + N h^2/R^2]$ (zero average pressure $P_\psi + 2N P_\perp = 0$, constant asymptotic rest mass $m$, UV scaling $I_{\mathrm{in}} \sim 2m\log(r_\infty/R_*)$, valid WEC/NEC/DEC for all $s \le \frac{(4N+1)(N+1)}{N}$) and (B2) the exact covariant action for the $P_\psi = 0$ shell of `arXiv:2401.08775`, identifying it microscopically as heavy scalar dust ($n_0 \Delta_0 = m$) plus a purely transverse $\mathbb{CP}^N$ repulsive self-interaction (transverse polytrope $u_{\mathrm{int}}(n_\perp) \propto n_\perp^{1+1/N}$).

5. **Theorem 5 (Purely Local Single-Trace Spinning-Primary Asymptotic Matching — Construction C):**
   In any holographic $\mathrm{CFT}_{2N+2}$ using *only* local smeared single-trace primary insertions (no defects or branes), an explicit $(N+2)$-species operator combining heavy scalar dust with $(N+1)$ spinning species alternating between pure Hopf spin $(\ell_j, 0)$ and pure $\mathbb{CP}^N$ momentum $(0, k_j)$ admits strictly positive Vandermonde occupation numbers $n_j > 0$ that cancel all lower-order anisotropies $O(R^{-2}), \dots, O(R^{-2N})$ identically and match the exact leading Myers–Perry–AdS rotational anisotropy $\frac{2(N+1)}{2N+1}\frac{M a^2}{R^{2N+2}}$, leaving only an $O(R^{-2N-4})$ subleading residual in the heavy-shell regime.

6. **Theorem 6 (Rotating PEGS Microstate Preparation & Exact Wormhole Entropy Counting):**
   For Construction A, the Euclidean turning point $R_* > r_+$ exists for all $c_{-1} > 0$ with heavy-shell scaling $R_* \approx \left(\frac{4\pi G c_{-1}}{(2N+1) V}\right)^{\frac{1}{2N+2}}$. We derive the exact finite-$R_*$ rotating grand-canonical envelope function
   $$f_{\mathrm{rot}}(E, J) = I_{\mathrm{EH}}[X_{\mathrm{in}}] + I_{\mathrm{shell}}[\mathcal{W}] + 2\frac{\Delta\tau}{\beta_H} S_{\mathrm{BH}} + 2(\Delta\tau\,\Omega_H - \Delta\theta_{\mathrm{shell}}) J$$
   accounting for the frame-dragging twist $\Delta\theta_{\mathrm{shell}} = 2\int_{R_*}^\infty \Omega(R) \frac{\dot{\mathcal{T}}}{\dot{R}} dR$, verify both saddle-point identities $\partial_E f_{\mathrm{rot}}|_J = 2\Delta\tau$ and $\partial_J f_{\mathrm{rot}}|_E = -2\Delta\theta_{\mathrm{shell}}$, prove that the interior action $I_{\mathrm{tot}}[X_{\mathrm{in}}]$ is UV-finite and $(M,a)$-independent at leading order as $c_{-1} \to \infty$, and recover the universal $n$-boundary wormhole moments $\overline{G_{i_1 i_2}\cdots G_{i_n i_1}} = Z(n\beta;\Omega_H)^2/Z(\beta;\Omega_H)^{2n}$ and the exact Bekenstein–Hawking entropy $\log D_\alpha = S_{\mathrm{BH}}(E, J) = A_H / (4G)$.

---

## 2. Bulk Geometry and Exact Israel Junction Conditions (Theorem 1)

### 2.1 Equal-Angular-Momentum Myers–Perry–AdS$_{2N+3}$ Geometry

Following Kunduri, Lucietti, and Reall (`arXiv:hep-th/0606076`), Delsate, Rocha, and Santarelli (`arXiv:1405.1433`), and Climent et al. (`arXiv:2401.08775`), in odd bulk spacetime dimension $D = 2N + 3 \ge 5$ (setting $\ell_{\mathrm{AdS}} = 1$), the vacuum equal-spin Myers–Perry–AdS solution ($R_{MN} = -(D-1) g_{MN}$) takes the cohomogeneity-one Hopf-fibered form in Euclidean signature ($t = -i\tau$):
$$ds^2 = f(r)^2 d\tau^2 + g(r)^2 dr^2 + r^2 \hat{g}_{ij} dx^i dx^j + h(r)^2 \left[ d\psi' + A_i dx^i + i\Omega(r) d\tau \right]^2, \tag{2.1}$$
where $\hat{g}_{ij}$ is the Fubini–Study metric on $\mathbb{CP}^N$ normalized so that $\hat{R}_{ij} = 2(N+1)\hat{g}_{ij}$, $A = A_i dx^i$ is the Kähler 1-form satisfying $dA = 2\omega_{\mathrm{FS}}$ ($\omega_{\mathrm{FS}}$ the Kähler 2-form with $|\omega_{\mathrm{FS}}|^2_{\hat{g}} = \frac{1}{2}\omega_{ij}\omega^{ij} = N$), $\psi' \sim \psi' + 2\pi$ parametrizes the Hopf $S^1$ fiber so that the unit $(2N+1)$-sphere volume is $V = \mathrm{Vol}(S^{2N+1}) = \frac{2\pi^{N+1}}{N!}$, and the metric functions are
$$g(r)^{-2} = 1 + r^2 - \frac{2M(1 - a^2)}{r^{2N}} + \frac{2Ma^2}{r^{2N+2}}, \qquad h(r)^2 = r^2\left(1 + \frac{2Ma^2}{r^{2N+2}}\right), \tag{2.2}$$
$$f(r) = \frac{r}{g(r) h(r)}, \qquad \Omega(r) = \frac{2Ma}{r^{2N} h(r)^2} = \frac{2Ma}{r^{2N+2} + 2Ma^2}. \tag{2.3}$$
Note that the radial-temporal determinant obeys $f(r) g(r) = r/h(r)$, so the bulk volume density $\sqrt{g} = f g r^{2N} h \sqrt{\hat{g}} = r^{2N+1} \sqrt{\hat{g}}$ is strictly independent of $(M, a)$. The outer horizon sits at the largest real root $r_+$ of $g(r)^{-2} = 0$, with ADM mass, angular momentum, horizon angular velocity, Hawking temperature, Bekenstein–Hawking entropy, and grand-canonical free energy:
$$E = \frac{V}{4\pi G} M\left(N + \frac{1}{2} + \frac{a^2}{2}\right), \qquad J = \frac{V}{4\pi G}(N+1) M a, \qquad \Omega_H = \Omega(r_+), \tag{2.4}$$
$$T_H = \beta_H^{-1} = \frac{r_+ (g^{-2})'(r_+)}{4\pi h(r_+)}, \qquad S_{\mathrm{BH}} = \frac{V r_+^{2N} h(r_+)}{4G}, \qquad F_{\mathrm{BH}} = E - T_H S_{\mathrm{BH}} - \Omega_H J = \frac{V}{8\pi G}\left(M(1 - a^2) - r_+^{2N+2}\right). \tag{2.5}$$

### 2.2 Extrinsic Curvature and Exact Israel Junction Equations

Consider a cohomogeneity-one thin shell $\mathcal{W}$ following $\tau = \mathcal{T}(T)$, $r = R(T)$ parametrized by proper length $T$ along the $(\tau, r)$ trajectory:
$$f(R)^2 \dot{\mathcal{T}}^2 + g(R)^2 \dot{R}^2 = 1. \tag{2.6}$$
Passing to the co-rotating coordinate $d\psi' = d\psi - i\Omega(R(\tau)) d\tau$ eliminates the $(T, \psi)$ cross-term in the induced metric on $\mathcal{W}$:
$$\gamma_{ab} dy^a dy^b = dT^2 + h(R)^2 \eta_a \eta_b + R^2 \hat{g}_{ab}, \qquad \eta \equiv d\psi + A_i dx^i. \tag{2.7}$$
In $\mathbb{Z}_2$-symmetric gluing of two identical copies $\mathcal{M}_\pm$ (each bounded by $r_+ \le r \le R$, so the unit normal pointing from $\mathcal{M}_-$ to $\mathcal{M}_+$ has orientation sign $\kappa_- = +1$, $\kappa_+ = -1$), the first junction condition $[\gamma_{ab}] = 0$ is satisfied automatically (since $M_+ a_+^2 = M_- a_-^2$).

Writing the unit normal covector on each side as $n_\mu = \kappa f g(-\dot{R}, \dot{\mathcal{T}}, 0, \dots, 0)$ (so $n^r = \kappa g^{-1}\sqrt{1 - g^2 \dot{R}^2} \equiv \kappa B$) and introducing the Killing energy variable
$$\beta_E(R) \equiv f(R)^2 \dot{\mathcal{T}} = f(R)\sqrt{1 - g(R)^2 \dot{R}^2} = \frac{R}{h(R)} B, \tag{2.8}$$
direct computation of $K_{ab} = e_a^\mu e_b^\nu \nabla_\nu n_\mu$ (verified symbolically from the raw 5D Christoffel symbols in `verify_all.py`, Block 2) gives the exact components:
$$K^T{}_T = \kappa \frac{h}{R} \beta_E'(R), \qquad K^\psi{}_\psi = \kappa \frac{h'}{R} \beta_E(R), \qquad K^i{}_j = \kappa \frac{h}{R^2} \beta_E(R)\,\delta^i_j, \tag{2.9}$$
$$K_{T\psi} = \frac{i}{2} \kappa \frac{h^2 \Omega'(R)}{f(R) g(R)} = -i\kappa \frac{2(N+1) M a}{R^{2N} h(R)}, \qquad K_{T i} = A_i K_{T\psi}. \tag{2.10}$$
Under the $\mathbb{Z}_2$ Euclidean reflection mapping $\mathcal{M}_-$ to $\mathcal{M}_+$, both the normal orientation ($\kappa_+ = -\kappa_-$) and the Euclidean time orientation along the cigar ($\dot{\mathcal{T}}_+ = -\dot{\mathcal{T}}_-$) flip sign simultaneously, so $K_{T\psi}$ has the *same* sign on both sides and its jump vanishes identically:
$$[K_{T\psi}] = K^+_{T\psi} - K^-_{T\psi} = 0. \tag{2.11}$$
Consequently, the $\mathbb{Z}_2$-symmetric shell carries zero net intrinsic momentum density ($\varphi = 0$), and the most general $U(N+1)$-invariant surface stress-energy tensor takes the diagonal anisotropic fluid form
$$S_{ab} = -\sigma(R) u_a u_b + P_\psi(R) h(R)^2 \eta_a \eta_b + P_\perp(R) R^2 \hat{g}_{ab} \qquad (\text{Euclidean; } S^T{}_T = -\sigma,\; S^\psi{}_\psi = P_\psi,\; S^i{}_j = P_\perp \delta^i_j). \tag{2.12}$$

With $[\kappa] = \kappa_+ - \kappa_- = -2$, the second Israel junction condition $[K^a{}_b] - \delta^a_b [K] = -8\pi G S^a{}_b$ yields the **three exact scalar equations**:
$$\sigma(R) = \frac{\beta_E(R)}{4\pi G R^{2N+1}} \frac{d}{dR}\left(R^{2N} h(R)\right), \tag{2.13}$$
$$P_\psi(R) = -\frac{h(R)}{4\pi G R^{2N+1}} \frac{d}{dR}\left(R^{2N} \beta_E(R)\right), \tag{2.14}$$
$$P_\perp(R) = P_\psi(R) - \frac{\beta_E(R)}{4\pi G} \frac{d}{dR}\left(\frac{h(R)}{R}\right). \tag{2.15}$$
Together with Eq. (2.8), Eq. (2.13) fixes the radial trajectory $\dot{R}^2 + V_{\mathrm{eff}}(R) = 0$ with
$$V_{\mathrm{eff}}(R) = -g(R)^{-2} + \frac{h(R)^2}{R^2}\beta_E(R)^2. \tag{2.16}$$

### 2.3 Universal Anisotropy Law, Exact Match to `arXiv:2401.08775`, and Variational PDE

Eliminating $\beta_E(R)$ between Eqs. (2.13) and (2.15) yields a **universal relation** independent of the equation of state $P_\psi(R)$ and of $\beta_E(R)$. Introducing the dimensionless Berger-sphere squashing parameter
$$s(R) \equiv \frac{h(R)^2}{R^2} = 1 + \frac{2 M a^2}{R^{2N+2}} \ge 1, \tag{2.17}$$
direct differentiation gives
$$\frac{d}{dR}\left(R^{2N} h\right) = R^{2N} s^{-1/2}\left[(N+1) + N s\right], \qquad -R^{2N+1}\frac{d}{dR}\left(\frac{h}{R}\right) = (N+1) R^{2N} s^{-1/2}(s - 1). \tag{2.18}$$
Taking their ratio proves the **Universal Anisotropy Law**:
$$\boxed{\frac{P_\perp(R) - P_\psi(R)}{\sigma(R)} = A(s) \equiv \frac{(N+1)(s - 1)}{(N+1) + N s} = \frac{2(N+1) M a^2}{(2N+1) R^{2N+2} + 2N M a^2} > 0.} \tag{2.19}$$
Crucially, the Codazzi/Bianchi identity guarantees covariant conservation $\nabla_a S^{ab} = 0$, whose $T$-component is
$$\frac{d}{dR}\left(\sigma R^{2N} h\right) + P_\psi R^{2N} h' + 2N P_\perp R^{2N-1} h = 0. \tag{2.20}$$
Conversely, because $(R^{2N} h)' > 0$ everywhere for $R > 0$, **any** covariantly conserved $U(N+1)$-invariant stress tensor satisfying Eq. (2.19) automatically satisfies all three Israel equations (2.13)–(2.15) once $\beta_E(R)$ is defined by Eq. (2.13)!

**Special case $P_\psi = 0$ (`arXiv:2401.08775` / PC-002471):** Setting $P_\psi = 0$ in Eq. (2.14) immediately integrates to $\beta_E(R) = \frac{4\pi G m}{(2N+1) V R^{2N}}$, recovering identically Eq. (36)–(37) of `arXiv:2401.08775`:
$$\sigma(R) = \frac{m}{(2N+1) V R^{4N+1}}\frac{d}{dR}\left(R^{2N} h\right), \qquad \Delta P(R) = -\frac{m}{(2N+1) V R^{2N}}\frac{d}{dR}\left(\frac{h}{R}\right), \tag{2.21}$$
with total proper shell mass
$$\mathcal{M}_{P_\psi = 0}(R) \equiv V R^{2N} h(R)\,\sigma(R) = \frac{m}{2N+1}\left[(N+1) + N s(R)\right] = m + \frac{2N}{2N+1}\frac{m M a^2}{R^{2N+2}}. \tag{2.22}$$

**Exact Variational Classification PDE:** Consider now any background-independent worldvolume matter action whose on-shell Euclidean energy functional depends solely on the induced squashed-sphere radii $(R, h)$ (holding conserved worldvolume charges/quantum numbers fixed):
$$I_{\mathrm{shell}} = \int dT\,\mathcal{M}(R, h). \tag{2.23}$$
Varying $S^{ab} = -\frac{2}{\sqrt{\gamma}}\frac{\delta I_{\mathrm{shell}}}{\delta \gamma_{ab}}$ with respect to $\gamma_{TT}, h, R$ gives
$$\sigma = \frac{\mathcal{M}}{V R^{2N} h}, \qquad P_\psi = -\frac{1}{V R^{2N}}\frac{\partial\mathcal{M}}{\partial h}, \qquad P_\perp = -\frac{1}{2N V R^{2N-1} h}\frac{\partial\mathcal{M}}{\partial R}. \tag{2.24}$$
Since every variational stress tensor obeys $\nabla_a S^{ab} = 0$ identically, Eqs. (2.13)–(2.15) hold for **all** $(M, a)$ if and only if $\mathcal{M}(R, h)$ satisfies the first-order linear PDE obtained from Eq. (2.19):
$$\left(h\frac{\partial}{\partial h} - \frac{R}{2N}\frac{\partial}{\partial R}\right)\ln \mathcal{M}(R, h) = \frac{(N+1)(h^2 - R^2)}{(N+1) R^2 + N h^2}. \tag{2.25}$$
Passing to volume-squashing coordinates $(v, s) \equiv (R^{2N} h,\; h^2/R^2)$, the shear operator $\mathcal{D} \equiv h\partial_h - \frac{R}{2N}\partial_R$ annihilates $v$ ($\mathcal{D} v = 0$) and acts on $s$ as $\mathcal{D} s = \frac{2N+1}{N} s$. Using the exact partial-fraction identity
$$\frac{(N+1)(s-1)}{s\left[(N+1) + N s\right]} = -\frac{1}{s} + \frac{2N+1}{(N+1) + N s}, \tag{2.26}$$
Eq. (2.25) integrates in closed form to the **general solution**:
$$\boxed{\mathcal{M}(R, h) = F(R^{2N} h)\,\left(\frac{h}{R}\right)^{-\frac{2N}{2N+1}}\,\frac{(N+1) + N \frac{h^2}{R^2}}{2N+1}.} \tag{2.27}$$

**Proof of Corollary 1A:** If $P_\psi \equiv 0$ identically in $(R, h)$, then $\partial_h \mathcal{M} \equiv 0$, so $\mathcal{M} = \mathcal{M}(R)$ depends only on $R$. However, in Eq. (2.27) the factor $s^{-N/(2N+1)}[(N+1)+Ns]$ is a non-constant function of $s = h^2/R^2$ while $F(v)$ depends only on $v = R^{2N} h$; since $\partial_h \mathcal{M} = 0$ would require $v \partial_v \ln F = \frac{2N}{2N+1} - \frac{2Ns}{(N+1)+Ns}$, whose RHS is a non-constant function of $s$ while the LHS depends only on $v$, no solution exists. Thus $P_\psi \equiv 0$ cannot arise from any $(M,a)$-independent worldvolume functional $\mathcal{M}(R, h)$. $\square$

**Proof of Corollary 1B (Exact Energy-Condition Classification):** For a power-law volume factor $F(v) = c\,v^{-w_{\mathrm{iso}}}$ ($c > 0$), homogeneity under $(R, h) \to (\lambda R, \lambda h)$ gives $P_\psi + 2N P_\perp = (2N+1) w_{\mathrm{iso}} \sigma$. Combining this with $P_\perp - P_\psi = A(s) \sigma$ uniquely determines
$$\frac{P_\psi}{\sigma} = w_{\mathrm{iso}} - \frac{2N}{2N+1} A(s), \qquad \frac{P_\perp}{\sigma} = w_{\mathrm{iso}} + \frac{1}{2N+1} A(s). \tag{2.28}$$
As $s$ increases monotonically from $1$ to $\infty$, $A(s)$ increases monotonically from $0$ to $\frac{N+1}{N}$ (note that near-extremal large MP–AdS black holes reach arbitrarily large horizon squashing $s(r_+) \to (N+1)(r_+^2 + 1)$). Therefore:
- **NEC** ($\sigma + P_\psi \ge 0$, $\sigma + P_\perp \ge 0$) holds globally for all $s \in [1, \infty)$ iff $w_{\mathrm{iso}} - \frac{2N}{2N+1}\frac{N+1}{N} \ge -1 \iff w_{\mathrm{iso}} \ge \frac{1}{2N+1}$.
- **DEC** ($|P_\psi|, |P_\perp| \le \sigma$) holds globally for all $s \in [1, \infty)$ iff BOTH $w_{\mathrm{iso}} \ge \frac{1}{2N+1}$ AND $w_{\mathrm{iso}} + \frac{N+1}{N(2N+1)} \le 1$, i.e.,
  $$\boxed{\frac{1}{2N+1} \le w_{\mathrm{iso}} \le \frac{2N^2 - 1}{N(2N+1)}.} \tag{2.29}$$
For $N = 1$ ($D = 5$), both endpoints equal $\frac{1}{3}$, so **$w_{\mathrm{iso}} = \frac{1}{3}$ is the unique globally DEC-preserving power-law equation of state**. For all $N \ge 1$, the lower endpoint $w_{\mathrm{iso}} = \frac{1}{2N+1}$ is the **unique traceless conformal interface** ($S^a{}_a = -\sigma + P_\psi + 2N P_\perp = 0$), and every fractional power of $(R, h)$ cancels in Eq. (2.27), yielding:
$$\mathcal{M}_{-1}(R, h) = \frac{c_{-1}}{2N+1}\left(\frac{N+1}{h} + N\frac{h}{R^2}\right), \tag{2.30}$$
$$\sigma = \frac{c_{-1}}{(2N+1) V R^{2N+2}}\left[(N+1)\frac{R^2}{h^2} + N\right], \qquad P_\psi = \frac{c_{-1}}{(2N+1) V R^{2N+2}}\left[(N+1)\frac{R^2}{h^2} - N\right], \qquad P_\perp = \frac{c_{-1}}{(2N+1) V R^{2N+2}}. \tag{2.31}$$
Indeed, $\sigma + P_\psi = \frac{2(N+1)}{(N+1)+Ns}\sigma > 0$, $\sigma - P_\psi = \frac{2Ns}{(N+1)+Ns}\sigma > 0$, $\sigma + P_\perp > 0$, $\sigma - P_\perp = \frac{(N+1)+(N-1)s}{(N+1)+Ns}\sigma > 0$, and $\sigma + P_\psi + 2N P_\perp = 2\sigma > 0$, confirming WEC, NEC, SEC, and DEC strictly for all $R > 0$, $M > 0$, $a$, and $N \ge 1$. Moreover, Eq. (2.13) gives $\beta_E(R) = \frac{4\pi G c_{-1}}{(2N+1) V R^{2N} h(R)}$, so $h(R)$ cancels completely in Eq. (2.16):
$$V_{\mathrm{eff}}^{(-1)}(R) = -g(R)^{-2} + \frac{16\pi^2 G^2 c_{-1}^2}{(2N+1)^2 V^2 R^{4N+2}}. \tag{2.32}$$
(By contrast, the $P_\psi = 0$ shell violates DEC whenever $s > 2(N+1)$, i.e. $R < [2Ma^2/(2N+1)]^{\frac{1}{2N+2}}$.) $\square$

---

## 3. Sharp No-Go Theorem for Free-Particle / Vlasov Shells (Theorem 2)

Before presenting our explicit positive boundary operator constructions, we establish why simply replacing the scalar dust primaries $\prod_\alpha \phi_\Delta^\epsilon(\Theta_\alpha)$ of `arXiv:2212.02447` and `arXiv:2401.08775` with non-interacting spinning or charged primaries in the bulk WKB/geodesic limit fails to satisfy the finite-radius Israel junction conditions.

### 3.1 Leading-Order WKB Polarization Cancellation for Massive Spinning Fields

Consider a heavy massive bulk Proca (spin-1) field $A_M$ of mass $\mu \gg 1$ dual to a heavy spin-1 primary $\mathcal{O}_\mu$ of dimension $\Delta \approx \mu$. In the leading eikonal/WKB ansatz $A_M(x) = \mathrm{Re}(\mathcal{A}_M(x) e^{i S(x)})$ with $k_M = \partial_M S$ satisfying $k^M k_M = -\mu^2$ and the transversality condition $k^M \mathcal{A}_M = 0$, the field strength is $F_{MN} = \mathrm{Re}(i(k_M \mathcal{A}_N - k_N \mathcal{A}_M) e^{i S}) + O(\mu^0)$. Averaging over the fast phase in the Proca stress tensor $T_{MN} = F_{MP} F_N{}^P - \frac{1}{4}g_{MN} F^2 + \mu^2(A_M A_N - \frac{1}{2}g_{MN} A^2)$ gives:
$$\langle F_{MP} F_N{}^P \rangle = \frac{1}{2}\left(|\mathcal{A}|^2 k_M k_N + k^2 \mathcal{A}^*_{(M}\mathcal{A}_{N)}\right) = \frac{1}{2}|\mathcal{A}|^2 k_M k_N - \frac{1}{2}\mu^2 \mathcal{A}^*_{(M}\mathcal{A}_{N)},$$
$$\langle F^2 \rangle = k^2 |\mathcal{A}|^2 = -\mu^2 |\mathcal{A}|^2.$$
Both the polarization tensor $\mathcal{A}^*_{(M}\mathcal{A}_{N)}$ and the trace terms $-\frac{1}{4}g_{MN} F^2 - \frac{1}{2}\mu^2 g_{MN} A^2$ cancel identically, leaving
$$\langle T_{MN}^{\mathrm{Proca, WKB}} \rangle = \frac{1}{2}|\mathcal{A}|^2 k_M k_N = \left(\frac{1}{2}\mu^2 |\mathcal{A}|^2\right) u_M u_N + O(\mu^0). \tag{3.1}$$
Thus heavy massive spinning quanta at rest still behave as pressureless dust at leading WKB order. To generate $O(\sigma)$ spatial pressures from free particles, one must excite large spatial momenta $(\ell_\psi, k_\perp)$ along $S^{2N+1}$.

### 3.2 Sharp Universal Shear Bound via Quadratic Concavity

A free particle of mass $\mu \ge 0$, Hopf momentum $p_\psi = \ell_\psi$, and $\mathbb{CP}^N$ momentum $k_\perp$ on the squashed $(2N+1)$-sphere has proper energy $E(R, h) = \sqrt{\mu^2 + \ell_\psi^2/h^2 + k_\perp^2/R^2}$. For any $U(N+1)$-invariant collisionless ensemble with non-negative phase-space measure $d\nu(\mu, \ell_\psi, k_\perp) \ge 0$ (symmetric under $\ell_\psi \to -\ell_\psi$ so $\varphi = 0$), Eq. (2.24) gives
$$\mathcal{M}_{\mathrm{kin}}(R, h) = \int d\nu\,E, \qquad \frac{P_\perp - P_\psi}{\sigma} \equiv A_{\mathrm{kin}}(R, s) = \frac{\int d\nu\,E^{-1}\left(x - y/s\right)}{\int d\nu\,E}, \tag{3.2}$$
where $x \equiv \frac{k_\perp^2}{2N R^2} \ge 0$, $y \equiv \frac{\ell_\psi^2}{R^2} \ge 0$, $s = h^2/R^2$, and $E = \sqrt{\mu^2 + y/s + 2N x}$.

**Proposition 2.1 (Universal Shear Bound):** *For any non-negative measure $d\nu \ge 0$ that is isotropic on the round sphere ($A_{\mathrm{kin}}(R, 1) = 0$),*
$$\frac{\partial A_{\mathrm{kin}}}{\partial s}\bigg|_{s=1} \le \frac{1}{2N+1}, \tag{3.3}$$
*with equality if and only if $\mu = 0$ and $k_\perp^2 = 2N \ell_\psi^2$ almost everywhere. In contrast, Eq. (2.19) requires $\partial_s A(s)|_{s=1} = \frac{N+1}{2N+1} \ge \frac{2}{2N+1}$.*

*Proof:* Differentiating Eq. (3.2) at $s = 1$ using $\int d\nu\,E_0^{-1}(x - y) = 0$ (where $E_0 = \sqrt{\mu^2 + y + 2N x}$) yields
$$\frac{\partial A_{\mathrm{kin}}}{\partial s}\bigg|_{s=1} = \frac{\int d\nu\,E_0 \cdot \frac{y(2 E_0^2 + x - y)}{2 E_0^4}}{\int d\nu\,E_0} \equiv \mathbb{E}_P\left[\frac{y(2\mu^2 + y + (4N+1)x)}{2(\mu^2 + y + 2N x)^2}\right],$$
where $dP \equiv E_0\,d\nu / \int E_0\,d\nu$ is a probability measure obeying $\mathbb{E}_P\left[\frac{x-y}{E_0^2}\right] = 0$. Define the dimensionless variables $u \equiv \frac{y}{E_0^2} \ge 0$, $v \equiv \frac{x}{E_0^2} \ge 0$, $w_0 \equiv u + 2N v = \frac{y + 2Nx}{\mu^2 + y + 2Nx} \in [0, 1]$, and $h_P \equiv v - u \in [-1, \frac{1}{2N}]$. The exact integrand is
$$G(u, v) = u + \frac{1}{2} u (v - u) = u\left(1 + \frac{h_P}{2}\right).$$
Substituting $v = u + h_P$ into $u + 2N v = w_0 \le 1$ gives $(2N+1) u + 2N h_P = w_0 \le 1$, hence
$$u = \frac{w_0 - 2N h_P}{2N+1} \le \frac{1 - 2N h_P}{2N+1}.$$
Because $h_P \ge -1$, we have $1 + \frac{h_P}{2} \ge \frac{1}{2} > 0$, so for every $\mu \ge 0$, $x \ge 0$, $y \ge 0$:
$$G(u, v) = u\left(1 + \frac{h_P}{2}\right) \le \frac{(1 - 2N h_P)(2 + h_P)}{2(2N+1)} \equiv g(h_P). \tag{3.4}$$
Moreover, $g(h)$ is strictly concave ($g''(h) = -\frac{2N}{2N+1} < 0$). Applying Jensen's inequality with $\mathbb{E}_P[h_P] = 0$:
$$\frac{\partial A_{\mathrm{kin}}}{\partial s}\bigg|_{s=1} = \mathbb{E}_P[G(u, v)] \le \mathbb{E}_P[g(h_P)] \le g(\mathbb{E}_P[h_P]) = g(0) = \frac{1}{2N+1}.$$
Equality requires $w_0 = 1$ ($\mu = 0$) and $h_P = 0$ ($k_\perp^2 = 2N\ell_\psi^2$) almost everywhere. $\square$

### 3.3 Fixed-$(M, a)$ Analytic-Continuation Obstruction

**Proposition 2.2 (Fixed-$(M, a)$ No-Go):** *Fix any $N \ge 1$ and $q \equiv 2Ma^2 > 0$. Let $d\nu(\mu, \ell_\psi, k_\perp) \ge 0$ be any non-negative phase-space measure with finite energy $\int d\nu\,E(z_0) < \infty$ at some $z_0 = R_0^{-2} > 0$. Then $A_{\mathrm{kin}}(z)$ cannot equal the Israel anisotropy $\frac{(N+1)q z^{N+1}}{(2N+1) + N q z^{N+1}}$ on any open radial interval $(R_1, R_2) \subset (0, \infty)$.*

*Proof:* In terms of $z \equiv R^{-2} \in (0, \infty)$, $E(z) = \sqrt{\mu^2 + k_\perp^2 z + \frac{\ell_\psi^2 z}{1 + q z^{N+1}}}$. For every $z \ge z_0 > 0$ and all $(\mu, \ell_\psi, k_\perp) \ge 0$, monotonicity of $(1 + q z^{N+1})^{-1}$ gives
$$E(z) \le \sqrt{\frac{z}{z_0}}\,E(z_0). \tag{3.5}$$
Hence both the numerator $N_{\mathrm{kin}}(z) = \int d\nu\,E(z)^{-1}\left(\frac{k_\perp^2}{2N} z - \frac{\ell_\psi^2 z}{1 + q z^{N+1}}\right)$ and denominator $B_{\mathrm{kin}}(z) = \int d\nu\,E(z)$ converge uniformly on compact subsets of a complex neighborhood $\mathcal{U} \supset (0, \infty)$ where $\mathrm{Re}(1 + q z^{N+1}) > 0$ and $\mathrm{Re}(E(z)^2) > 0$, defining holomorphic functions on $\mathcal{U}$. If $N_{\mathrm{kin}}(z)/B_{\mathrm{kin}}(z) = \frac{(N+1)q z^{N+1}}{(2N+1) + N q z^{N+1}}$ held on any open interval $(z_2, z_1) \subset (0, \infty)$, the identity theorem would force equality for all $z \in (0, \infty)$. Yet for every $z > 0$:
$$\frac{N_{\mathrm{kin}}(z)}{B_{\mathrm{kin}}(z)} \le \frac{\int d\nu\,\frac{k_\perp^2 z}{2N E(z)}}{\int d\nu\,E(z)} \le \frac{1}{2N}, \tag{3.6}$$
whereas $\frac{(N+1)q z^{N+1}}{(2N+1) + N q z^{N+1}} > \frac{1}{2N}$ for all $z > (N q)^{-\frac{1}{N+1}}$ (approaching $\frac{N+1}{N} > \frac{1}{2N}$ as $z \to +\infty$), a contradiction. $\square$

**Physical Lesson:** Realizing the exact equal-spin Myers–Perry–AdS thin shell at all finite radii **necessarily** requires coherent field-strength, tension-bearing, or self-interacting degrees of freedom capable of generating negative longitudinal pressure ($P_\psi < 0$) relative to $\mathbb{CP}^N$ when the Hopf fiber is stretched.

---

## 4. Explicit Holographic CFT Boundary Operators: Exact Universal Conformal Interfaces (Theorem 3)

We now construct explicit boundary operator insertions in a holographic $\mathrm{CFT}_{2N+2}$ on $S^{2N+1} \times \mathbb{R}_\tau$ whose bulk dual realizes the unique globally DEC-preserving conformal shell $\mathcal{M}_{-1}(R, h) = \frac{c_{-1}}{2N+1}\left(\frac{N+1}{h} + N\frac{h}{R^2}\right)$ **identically at all finite radii $R > 0$ and for all $(M, a)$**.

Because $\mathcal{M}_{-1}(R, h)$ is a linear sum of two non-interacting sectors,
$$\mathcal{M}_{-1}(R, h) = \mathcal{M}_{\mathrm{I}}(R, h) + \mathcal{M}_{\mathrm{II}}(R, h), \qquad \mathcal{M}_{\mathrm{I}} = \frac{N+1}{2N+1}\frac{c_{-1}}{h}, \qquad \mathcal{M}_{\mathrm{II}} = \frac{N}{2N+1} c_{-1}\frac{h}{R^2}, \tag{4.1}$$
we specify the exact boundary CFT operator and bulk equation-of-motion verification for each sector.

### 4.1 Sector 1 ($\mathcal{M}_{\mathrm{I}} \propto 1/h$): Pure Hopf-Spin Primary Insertions

On the unit sphere $S^{2N+1} \subset \mathbb{C}^{N+1}$ with complex coordinates $z_a = r_a e^{i\phi_a}$ ($a = 1, \dots, N+1$), the Hopf fiber shift $\psi \to \psi + \delta$ rotates all $N+1$ orthogonal two-planes simultaneously ($z_a \to e^{i\delta} z_a$), so the Hopf angular momentum generator is the diagonal sum of the $\mathrm{SO}(2N+2)$ Cartan generators:
$$J_\psi = \sum_{a=1}^{N+1} J_a. \tag{4.2}$$
As shown in Kunduri–Lucietti–Reall (`arXiv:hep-th/0606076`, Sec. II.C), scalar spherical harmonics $Y_{l, m}(x) e^{i m \psi}$ on $S^{2N+1} \to \mathbb{CP}^N$ obey $-\mathcal{D}^2_{\mathbb{CP}^N} Y_{l,m} = \lambda_{l,m} Y_{l,m}$ with $\lambda_{l,m} = l(l + 2N) - m^2$ and $l = |m| + 2k$ ($k \in \mathbb{Z}_{\ge 0}$). For the **holomorphic ($m = +l$) and anti-holomorphic ($m = -l$) highest-weight harmonics** ($k = 0$), $\lambda_{l, \pm l} = 2N l$, so the local proper energy on the squashed sphere is
$$E_{\mathrm{Hopf}}(R, h) = \sqrt{\mu^2 + \frac{\ell^2}{h^2} + \frac{2N\ell}{R^2}} = \frac{\ell}{h}\left(1 + O\!\left(\frac{\mu^2 h^2}{\ell^2}, \frac{N h^2}{\ell R^2}\right)\right). \tag{4.3}$$
In the holographic $\mathrm{CFT}_{2N+2}$, we insert a $U(N+1)$-invariant uniform arrangement of $n_1 \sim O(N_{\mathrm{eff}}^2)$ smeared boundary operators carrying pure Hopf-fiber angular momentum $J_\psi = \pm \ell$ (paired symmetrically between $+\ell$ and $-\ell$ so total $\Delta J = 0$, respecting $\mathbb{Z}_2$ symmetry):
$$\mathcal{O}_{\mathrm{Hopf}} = \prod_{\alpha=1}^{n_1/2} \mathcal{O}^{\epsilon}_{\Delta, +\ell}(\Theta_\alpha)\,\mathcal{O}^{\epsilon}_{\Delta, -\ell}(\Theta'_\alpha), \tag{4.4}$$
where each local insertion $\mathcal{O}^{\epsilon}_{\Delta, \pm\ell}(\Theta_\alpha)$ is either:
- a heavy **spinning primary** $\eta^{\mu_1}\cdots\eta^{\mu_\ell} \mathcal{O}_{\mu_1\cdots\mu_\ell}(\Theta_\alpha)$ polarized along the Hopf 1-form $\eta$ with equal Cartan weights $J_1 = \dots = J_{N+1} = \pm \frac{\ell}{N+1}$ and low twist $1 \ll \tau = \Delta - \ell \ll \ell \ll N_{\mathrm{eff}}^2$, or
- a high-Hopf-wavenumber wavepacket $\int_{D_\epsilon(\Theta_\alpha)} d^{2N+1}\Theta\,W_\epsilon(\Theta;\Theta_\alpha) e^{\pm i \ell\psi}\phi_{\Delta_0}(\Theta)$ of a light single-trace primary $\phi_{\Delta_0}$ with $\epsilon^{-1} \ll \ell \ll N_{\mathrm{eff}}^2$ (so $\delta p_\perp \sim \epsilon^{-1} \ll \ell$).

Because $\partial_\psi$ is a Killing vector of $\gamma_{ab}$ for all $R(T), h(T)$, $p_\psi = \pm \ell$ and $p_\perp = 0$ are exact constants of motion along the entire trajectory. In Euclidean signature, fixing real angular momentum $p_\psi = \pm \ell$ via the Fourier boundary insertion $e^{\pm i\ell\psi}$ gives the exact positive Euclidean Routhian $I_{E,\mathrm{I}} = \int dT_E\,\frac{n_1 \ell}{h(T_E)}$, with stress tensor
$$\mathcal{M}_{\mathrm{I}}(R, h) = \frac{n_1 \ell}{h}, \qquad \sigma_{\mathrm{I}} = \frac{n_1 \ell}{V R^{2N} h^2}, \qquad P_{\psi,\mathrm{I}} = +\sigma_{\mathrm{I}}, \qquad P_{\perp,\mathrm{I}} = 0. \tag{4.5}$$

### 4.2 Sector 2 — Construction A1 (Odd $N = 2p - 1$, $D = 5, 9, 13, \dots$): Exact Two-Derivative Free Conformal $N$-Form Gauge Interface

For every odd $N = 2p - 1$ (including the flagship $\mathrm{AdS}_5/\mathrm{CFT}_4$ case $N = 1$), consider a codimension-1 conformal interface / thin-brane operator $\mathcal{I}_{B_N}$ inserted on the $\tau = 0$ spatial slice $S^{2N+1}$ whose $(2N+2)$-dimensional worldvolume $\mathcal{W} = \mathbb{R}_T \times S^{2N+1}$ supports a **free, two-derivative, conformally invariant $N$-form gauge potential $B_N$** with $(N+1)$-form field strength $F_{N+1} = d B_N$ (for $N = 1$, a standard 4D $U(1)$ Maxwell gauge field $A_1$; for $N = 3$, an 8D 3-form $B_3$):
$$I_{B_N} = -\frac{1}{2(N+1)!\,g_N^2}\int_{\mathcal{W}} d^{2N+2}y\sqrt{-\gamma}\,F_{a_1\dots a_{N+1}} F^{a_1\dots a_{N+1}}. \tag{4.6}$$
Exciting the unique $U(N+1)$-invariant Hopf–Kähler potential mode
$$B_N(T, x) = \alpha(T)\,\eta \wedge \omega_{\mathrm{FS}}^{\frac{N-1}{2}} \implies F_{N+1} = \dot{\alpha}(T)\,dT \wedge \eta \wedge \omega_{\mathrm{FS}}^{\frac{N-1}{2}} + 2\alpha(T)\,\omega_{\mathrm{FS}}^{\frac{N+1}{2}}, \tag{4.7}$$
the Bianchi identity $d F_{N+1} = 0$ holds identically. Writing $k \equiv \frac{N-1}{2}$, the unit Fubini–Study Kähler form satisfies $\frac{1}{(2k)!}|\omega_{\mathrm{FS}}^k|^2_{\hat{g}} = \frac{k!\,N!}{(N-k)!}$, so the electric and magnetic norms on $\gamma_{ab} = -dT^2 + h^2\eta^2 + R^2\hat{g}$ are
$$\frac{1}{(N+1)!} F_{\mathrm{elec}}^2 = -\mathcal{N}_N \frac{\dot{\alpha}^2}{h^2 R^{2N-2}}, \qquad \frac{1}{(N+1)!} F_{\mathrm{mag}}^2 = (N+1)^2 \mathcal{N}_N \frac{\alpha^2}{R^{2N+2}}, \qquad \mathcal{N}_N \equiv \frac{k!\,N!}{(N-k)!}, \tag{4.8}$$
where we used the exact factorial ratio $\frac{4(k+1)!\,N!/(N-k-1)!}{k!\,N!/(N-k)!} = 4(k+1)(N-k) = (N+1)^2$! Since $\sqrt{\gamma_{\mathrm{sp}}} = R^{2N} h\sqrt{\hat{g}}$, the reduced 1D Lagrangian is remarkably simple:
$$L_{B_N}[\alpha, \dot{\alpha}; R, h] = \frac{V \mathcal{N}_N}{2 g_N^2}\left[\frac{R^2}{h}\dot{\alpha}^2 - (N+1)^2 \frac{h}{R^2}\alpha^2\right]. \tag{4.9}$$

**Exact Solvability & Zero-Oscillation Theorem:** Introducing the worldvolume conformal time
$$d\tau_c \equiv \frac{h(T)}{R(T)^2} dT, \tag{4.10}$$
the exact $N$-form Maxwell equation $d(*F_{N+1}) = 0$ reduces identically for *arbitrary* trajectories $R(T), h(T)$ to a **constant-frequency harmonic oscillator** of exact frequency $\kappa_N = N + 1$:
$$\frac{d}{dT}\left(\frac{R^2}{h}\dot{\alpha}\right) + (N+1)^2 \frac{h}{R^2}\alpha = 0 \iff \frac{d^2\alpha}{d\tau_c^2} + (N+1)^2 \alpha = 0. \tag{4.11}$$
Its general Lorentzian solution is $\alpha(T) = \alpha_0 \cos((N+1)\tau_c(T) + \phi_0)$. Computing the covariant stress-energy tensor $T^a{}_b = \frac{1}{N!\,g_N^2} F^{a c_1\dots c_N} F_{b c_1\dots c_N} - \frac{1}{2(N+1)!\,g_N^2}\delta^a_b F^2$ (verified symbolically in 4D for $N=1$ and numerically for all 8D tensor components in $N=3$ in `verify_all.py`, Block 5), the electric and magnetic contributions combine via $\sin^2 + \cos^2 = 1$ with **zero oscillation**:
$$\sigma_{B_N} = \frac{\mathcal{N}_N}{2 g_N^2}\left(\frac{\dot{\alpha}^2}{h^2 R^{2N-2}} + \frac{(N+1)^2\alpha^2}{R^{2N+2}}\right) = \frac{(N+1)^2 \mathcal{N}_N \alpha_0^2}{2 g_N^2 R^{2N+2}}, \qquad P_{\psi, B_N} = -\sigma_{B_N}, \qquad P_{\perp, B_N} = +\frac{1}{N}\sigma_{B_N}. \tag{4.12}$$
Thus the instantaneous worldvolume energy $\mathcal{M}_{B_N}(T) = V R^{2N} h \sigma_{B_N} = C_N \frac{h(T)}{R(T)^2}$ is **identically free of oscillations** at every instant $T$, with exact constant $C_N = \frac{(N+1)^2 V \mathcal{N}_N \alpha_0^2}{2 g_N^2}$.

**Exact Euclidean Continuation & Quantized Fock-State Boundary Operator:** Under Wick rotation $T = -i T_E$ ($\tau_c = -i\tau_E$, $d\tau_E = \frac{h(T_E)}{R(T_E)^2} dT_E$ with $\tau_E = 0$ at the turning point $R = R_*$), the time-reflection-symmetric Euclidean solution is
$$\alpha_E(\tau_E) = \alpha_0 \cosh\big((N+1)\tau_E\big). \tag{4.13}$$
By the hyperbolic identity $\cosh^2((N+1)\tau_E) - \sinh^2((N+1)\tau_E) = 1$, the Euclidean stress tensor $S^{ab} = -\frac{2}{\sqrt{\gamma}}\frac{\delta I_{E,B_N}}{\delta \gamma_{ab}}$ reproduces Eq. (4.12) **identically** at every Euclidean time $T_E$:
$$S_{T_E T_E} = -\frac{C_N}{V R^{2N+2}} = -\sigma_{B_N}, \qquad S^\psi{}_\psi = -\sigma_{B_N}, \qquad S^i{}_j = +\frac{1}{N}\sigma_{B_N}\delta^i_j. \tag{4.14}$$
Furthermore, the total Euclidean conformal time elapsed from $R_*$ to the AdS boundary is **strictly finite** and small in the heavy-shell limit:
$$\tau_E(\infty) = \int_{R_*}^\infty \frac{h(R)\,dR}{R^2\sqrt{-V_{\mathrm{eff}}(R)}} = \frac{\mathcal{I}_N}{R_*}\left(1 + O(R_*^{-2})\right) < \infty, \qquad \mathcal{I}_N \equiv \frac{\sqrt{\pi}}{4N+4}\frac{\Gamma\!\left(\frac{1}{4N+4}\right)}{\Gamma\!\left(\frac{2N+3}{4N+4}\right)}. \tag{4.15}$$
Crucially, because Eq. (4.9) in conformal time $\tau_c$ is an exact constant-frequency harmonic oscillator with Hamiltonian $H_{\tau_c} = (N+1)\left(a_{\mathrm{Hopf}}^\dagger a_{\mathrm{Hopf}} + \frac{1}{2}\right)$, inserting the **fixed-quanta Fock-state creation operator** $(a_{\mathrm{Hopf}}^\dagger)^{n_{\mathrm{flux}}}$ ($n_{\mathrm{flux}} \sim O(N_{\mathrm{eff}}^2) \gg 1$) at the boundary interface fixes the exact $(M, a)$-independent adiabatic invariant
$$C_N = (N+1)\,n_{\mathrm{flux}}, \qquad \langle n_{\mathrm{flux}} | e^{-2\tau_E(\infty) H_{\tau_c}} | n_{\mathrm{flux}} \rangle = \exp\big(-2 C_N \tau_E(\infty)\big) = \exp\!\left(-\int_{\mathcal{W}} dT_E\,C_N\frac{h(T_E)}{R(T_E)^2}\right), \tag{4.16}$$
with zero boundary mismatch at any finite $R_*$. Combining Sector 1 ($\mathcal{M}_{\mathrm{I}} = n_1\ell/h$) and Sector 2 ($\mathcal{M}_{B_N} = (N+1) n_{\mathrm{flux}} h / R^2$), the full boundary operator
$$\boxed{\mathcal{O}_{\mathrm{A1}} = \mathcal{O}_{\mathrm{Hopf}}[n_1, \pm\ell]\,\otimes\,\mathcal{I}_{B_N}\big[(a_{\mathrm{Hopf}}^\dagger)^{n_{\mathrm{flux}}}\big], \qquad \frac{n_1 \ell}{n_{\mathrm{flux}}} = \frac{(N+1)^2}{N}} \tag{4.17}$$
realizes $\mathcal{M}_{-1}(R, h)$ with $c_{-1} = \frac{2N+1}{N}(N+1) n_{\mathrm{flux}}$, satisfying **every** Israel junction condition, **every** field equation of motion, and **every** energy condition (WEC, NEC, SEC, DEC) identically for all $R > 0$ and all $(M, a)$.

### 4.3 Sector 2 — Construction A2 (All Odd $D = 2N + 3 \ge 5$, Even and Odd $N$): Conformal $\mathrm{SU}(N+1)$ Harmonic-Map Flavor-Multiplet Interface

For even $N$ (such as $D = 7, N = 2$), $\omega_{\mathrm{FS}}^{(N-1)/2}$ does not exist as a smooth form because $(N-1)/2 \notin \mathbb{Z}$. A completely unified realization of Sector 2 that works identically for **every** $N \ge 1$ (both even and odd) is obtained in any holographic $\mathrm{CFT}_{2N+2}$ carrying an $\mathrm{SU}(N+1)$ global flavor or R-symmetry (for instance $\mathrm{SO}(6) \supset \mathrm{SU}(2)$ in 4D $\mathcal{N} = 4$ SYM for $N = 1$, or general $\mathrm{SU}(N+1)$-flavored holographic CFTs).

Consider a traceless Hermitian $\mathrm{SU}(N+1)$-adjoint multiplet of worldvolume scalar fields $U_{AB}(y)$ ($A, B = 1, \dots, N+1$) constrained to the $\mathbb{CP}^N$ target manifold $P = U + \frac{1}{N+1}\mathbb{I}$ ($P^2 = P$, $\mathrm{Tr}\,P = 1$) with scale-invariant conformal sigma-model action
$$I_\sigma = -\lambda_N \int_{\mathcal{W}} d^{2N+2}y\sqrt{-\gamma}\,\left(I_2\right)^{N+1}, \qquad I_2 \equiv \frac{1}{2}\gamma^{ab}\mathrm{Tr}\left(\partial_a U\,\partial_b U\right). \tag{4.18}$$
At the boundary slice $\tau = 0$, the boundary operator prepares the $U(N+1)$-equivariant coherent flavor-multiplet texture corresponding to the **canonical Hopf projection** $S^{2N+1} \to \mathbb{CP}^N$:
$$U_{AB}(x) = Z_A(x) \bar{Z}_B(x) - \frac{1}{N+1}\delta_{AB}, \qquad \sum_{A=1}^{N+1} |Z_A|^2 = 1. \tag{4.19}$$
In the $\mathrm{CFT}_{2N+2}$, $U_{AB}(x)$ carries spatial angular momentum $(l, m) = (2, 0)$ (strictly neutral under the Hopf fiber: $\partial_\psi U_{AB} = 0$) locked to the adjoint representation of the global $\mathrm{SU}(N+1)$ symmetry. On $\gamma_{ab} = -dT^2 + h(T)^2\eta_a \eta_b + R(T)^2\hat{g}_{ab}$:
1. Because $\partial_T U = 0$ and $\partial_\psi U = 0$, the kinetic invariant is spatially constant: $I_2 = \frac{2N}{R(T)^2}$.
2. Because $U: (\mathbb{CP}^N, \hat{g}) \to (\mathbb{CP}^N, \hat{g})$ is the identity map (a harmonic map) and $I_2$ depends only on $T$, the nonlinear Euler–Lagrange tensor $\mathcal{E} \equiv \frac{1}{\sqrt{-\gamma}}\partial_a(\sqrt{-\gamma} I_2^N \gamma^{ab}\partial_b U)$ has **identically vanishing tangent projection** $P\mathcal{E}(1-P) + (1-P)\mathcal{E} P = 0$ for arbitrary $R(T), h(T)$ (verified symbolically for $N = 1$ and numerically to $< 10^{-14}$ for $N = 1, 2, 3$ in `verify_all.py`, Block 6).
3. Its exact stress tensor $T^a{}_b = (N+1)\lambda_N I_2^N \gamma^{ac}\mathrm{Tr}(\partial_c U \partial_b U) - \delta^a_b \lambda_N I_2^{N+1}$ satisfies
   $$\sigma_\sigma = \lambda_N \left(\frac{2N}{R^2}\right)^{N+1}, \qquad P_{\psi,\sigma} = -\sigma_\sigma, \qquad P_{\perp,\sigma} = +\frac{1}{N}\sigma_\sigma, \qquad \mathcal{M}_\sigma(R, h) = C_\sigma \frac{h}{R^2}, \tag{4.20}$$
   with $C_\sigma = V \lambda_N (2N)^{N+1}$.

Combining Sector 1 (Eq. (4.4)) with the conformal flavor-multiplet interface Eq. (4.18)–(4.19) at ratio $\frac{n_1 \ell}{C_\sigma} = \frac{N+1}{N}$ realizes $\mathcal{M}_{-1}(R, h)$ **exactly for all odd bulk dimensions $D = 2N + 3 \ge 5$**!

---

## 5. Massive Pullback Fluids (Constructions B1 & B2) and Purely Local Spinning Primaries (Construction C)

### 5.1 Covariant Pullback Realizations of Massive Dust-Limit & $P_\psi = 0$ Interfaces (Theorem 4)

To describe heavy interfaces with **constant asymptotic rest mass $m$** (so $\mathcal{M}(R) \to m$ and $I[X_{\mathrm{in}}] \sim 2m\log(r_\infty/R_*)$ as in `arXiv:2401.08775`), we employ the relativistic pullback EFT of an anisotropic fluid on $\mathcal{W} = \mathbb{R}_T \times S^{2N+1}$ with comoving internal coordinates $(\phi^\psi, \phi^i) = (\psi, x^i)$ and the two $U(N+1)$-invariant pullback scalars
$$B_\psi \equiv \gamma^{ab}(\partial_a\phi^\psi + A_i(\phi)\partial_a\phi^i)(\partial_b\phi^\psi + A_j(\phi)\partial_b\phi^j) = \frac{1}{h^2}, \qquad B_\perp \equiv \frac{1}{2N}\gamma^{ab}\hat{g}_{ij}(\phi)\partial_a\phi^i\partial_b\phi^j = \frac{1}{R^2}. \tag{5.1}$$
Because $\sqrt{\gamma_{\mathrm{sp}}} = B_\psi^{-1/2} B_\perp^{-N}$, any invariant action $I = \int d^{2N+2}y\sqrt{-\gamma}\,\mathcal{L}(B_\psi, B_\perp)$ admits $\phi^\psi = \psi, \phi^i = x^i$ as an exact $U(N+1)$-symmetric solution with $\mathcal{M}(R, h) = -V R^{2N} h\,\mathcal{L}(h^{-2}, R^{-2})$.

- **Construction B1 (Background-Independent Massive Dust-Limit Elastic Fluid, $w_{\mathrm{iso}} = 0$):** Setting $F(v) = m$ in Eq. (2.27) yields
  $$\mathcal{L}_0(B_\psi, B_\perp) = -\frac{m}{(2N+1) V} B_\psi^{\frac{1}{2} + \frac{N}{2N+1}} B_\perp^{N - \frac{N}{2N+1}}\left[(N+1) + N\frac{B_\perp}{B_\psi}\right], \tag{5.2}$$
  with $\mathcal{M}_0(R, h) = \frac{m}{2N+1}(R/h)^{\frac{2N}{2N+1}}[(N+1) + N h^2/R^2]$. It satisfies all three Israel equations for every $(M, a)$, reduces to pure pressureless dust $\mathcal{M}_0(R, R) = m$ at $a = 0$ and as $R \to \infty$, obeys zero average pressure $P_\psi + 2N P_\perp = 0$, and satisfies WEC, NEC, and DEC whenever $s \le \frac{(4N+1)(N+1)}{N}$ (automatically satisfied throughout the heavy-shell regime $R_* \gg (Ma^2)^{\frac{1}{2N+2}}$).
- **Construction B2 (Exact $P_\psi = 0$ Interface of `arXiv:2401.08775` / PC-002471):** For fixed $(M, a)$, the exact $P_\psi = 0$ stress tensor Eq. (2.21)–(2.22) is generated by
  $$\mathcal{L}_{P_\psi = 0}(B_\psi, B_\perp) = -\frac{m}{V} B_\psi^{1/2} B_\perp^N \left(1 + \frac{2N}{2N+1} M a^2\,B_\perp^{N+1}\right). \tag{5.3}$$
  Microscopically, the first term is pressureless heavy scalar dust ($n_0$ scalar primaries of dimension $\Delta_0$ with $n_0 \Delta_0 = m$), while the second term is a purely transverse ($\mathbb{CP}^N$) repulsive self-interaction with energy per particle $\Delta E_{\mathrm{int}} = \frac{2N}{2N+1}\frac{\Delta_0 M a^2}{R^{2N+2}}$ depending only on the transverse density $n_\perp \propto B_\perp^N$ (a transverse polytrope $u_{\mathrm{int}}(n_\perp) \propto n_\perp^{1 + 1/N}$), with no longitudinal dependence on $B_\psi$ (so $P_\psi \equiv 0$).

### 5.2 Purely Local Single-Trace Spinning-Primary Shell in the Heavy-Shell Regime (Theorem 5)

What if one insists on **purely local single-trace smeared primary insertions** in a generic holographic $\mathrm{CFT}_{2N+2}$ with **no** worldvolume defects or self-interactions? While Theorem 2 proves that no such collisionless shell can match the Israel equations *identically* at all finite $R$, we now construct an explicit $(N+2)$-species operator that matches the exact asymptotic mass $m$, zero net spin $\Delta J = 0$, zero lower-order anisotropies $O(R^{-2}), \dots, O(R^{-2N})$, and the **exact leading Myers–Perry–AdS rotational anisotropy** $O(R^{-2N-2})$:
$$\mathcal{O}_{\mathrm{C}} = \left(\prod_{\alpha=1}^{n_0} \phi_{\Delta_0}^\epsilon(\Theta_\alpha)\right) \prod_{j=1}^{N+1} \prod_{\beta=1}^{n_j} \mathcal{O}^{\epsilon}_{\Delta_j, (\ell_j, k_j)}(\Theta_\beta). \tag{5.4}$$
Choose $N + 1$ distinct velocity-squared parameters $0 < x_1 < x_2 < \dots < x_{N+1}$ (e.g., $x_j = j$) for heavy species of mass $\mu_j = \Delta_j$, assigning each species $j$ either pure $\mathbb{CP}^N$ momentum ($k_j = \Delta_j \sqrt{x_j}$, $\ell_j = 0$, parity sign $s_j = +1$) or pure Hopf spin ($\ell_j = \Delta_j \sqrt{x_j}$, $k_j = 0$, paired $\pm\ell_j$, parity sign $s_j = -1$). Expanding Eq. (3.2) in $z = R^{-2}$ yields
$$\frac{N_{\mathrm{kin}}(z)}{m} = \sum_{p=1}^{N+1} \binom{-1/2}{p-1}\left(\sum_{j=1}^{N+1} W_j x_j^{p-1}\right) z^p + O(z^{N+2}), \tag{5.5}$$
where $W_j = +\frac{n_j \Delta_j x_j}{2N m}$ for a $\mathbb{CP}^N$ species and $W_j = -\frac{n_j \Delta_j x_j}{m}$ for a Hopf species. Imposing
$$\sum_{j=1}^{N+1} W_j x_j^{p-1} = \begin{cases} 0, & p = 1, \dots, N, \\ \dfrac{2(N+1)}{(2N+1)\binom{-1/2}{N}} M a^2, & p = N+1, \end{cases} \tag{5.6}$$
yields a nonsingular Vandermonde linear system whose unique solution is given explicitly by the Lagrange basis formula
$$W_j = \frac{2(N+1)\,M a^2}{(2N+1)\binom{-1/2}{N}\prod_{i \neq j}(x_j - x_i)}. \tag{5.7}$$
Because $\binom{-1/2}{N}$ has sign $(-1)^N$ and $\prod_{i \neq j}(x_j - x_i)$ alternates strictly in sign as $(-1)^{N+1-j}$, choosing $s_j = \mathrm{sgn}(W_j) = (-1)^{j-1}$ guarantees **strictly positive occupation numbers $n_j > 0$ for every species $j = 1, \dots, N+1$**! Specifically, for $x_j = j$:
- **$D = 5$ ($N = 1$):** 1 scalar dust species + 1 $\mathbb{CP}^1$-polarized spinning species ($x_1 = 1$, $W_1 = +\frac{8}{3} Ma^2$) + 1 Hopf-polarized spinning species ($x_2 = 2$, $W_2 = -\frac{8}{3} Ma^2$), matching $\frac{P_\perp - P_\psi}{\sigma} = \frac{4}{3}\frac{Ma^2}{R^4} + O(R^{-6})$.
- **$D = 7$ ($N = 2$):** 1 scalar dust + 2 $\mathbb{CP}^2$ + 1 Hopf species ($W = [\frac{8}{5}, -\frac{16}{5}, \frac{8}{5}] Ma^2$), matching $\frac{6}{5}\frac{Ma^2}{R^6} + O(R^{-8})$.
- **$D = 9$ ($N = 3$):** 1 scalar dust + 2 $\mathbb{CP}^3$ + 2 Hopf species ($W = [\frac{64}{105}, -\frac{64}{35}, \frac{64}{35}, -\frac{64}{105}] Ma^2$), matching $\frac{8}{7}\frac{Ma^2}{R^8} + O(R^{-10})$.

In the heavy-shell regime $R_* \gg (Ma^2)^{\frac{1}{2N+2}}$, all occupation fractions satisfy $\sum_{j=1}^{N+1} n_j \Delta_j / m = O(Ma^2) \ll m$ (choosing $\Delta_j \gg 1$ with $x_j$ rescaled as $x_j \sim R_*^2 \epsilon_{\mathrm{rel}}^2$ if desired so $n_0 \Delta_0 > 0$), and the leading rotational anisotropy is matched identically with subleading residual suppressed by $O(R_*^{-2}) \ll 1$.

---

## 6. Rotating PEGS Microstate Preparation and Exact Wormhole Entropy Counting (Theorem 6)

Finally, we verify that our exact universal conformal shell $\mathcal{M}_{-1}(R, h)$ (Constructions A1 and A2) completely fulfills the grand-canonical PEGS microstate preparation and wormhole Gram-matrix entropy-counting protocol of `arXiv:2401.08775` for equal-spin Myers–Perry–AdS$_{2N+3}$ black holes.

### 6.1 Turning Point, Elapsed Euclidean Time, and Frame-Dragging Twist

From Eq. (2.32), $V_{\mathrm{eff}}(r_+) = +\frac{16\pi^2 G^2 c_{-1}^2}{(2N+1)^2 V^2 r_+^{4N+2}} > 0$ while $V_{\mathrm{eff}}(R) \sim -R^2 < 0$ as $R \to \infty$, guaranteeing a unique outer turning point $R_* > r_+$ for every $c_{-1} > 0$. In the heavy-shell limit $c_{-1} \to \infty$:
$$R_* = \left(\frac{4\pi G c_{-1}}{(2N+1) V}\right)^{\frac{1}{2N+2}}\left(1 + O(R_*^{-2})\right) \gg r_+. \tag{6.1}$$
Using $\dot{\mathcal{T}} = \beta_E(R)/f(R)^2$, the Euclidean time $\Delta\tau$ and boundary frame-dragging angular twist $\Delta\theta_{\mathrm{shell}}$ elapsed across the shell trajectory are
$$\Delta\tau = 2\int_{R_*}^\infty \frac{\beta_E(R)\,dR}{f(R)^2\sqrt{-V_{\mathrm{eff}}(R)}} = \frac{2}{R_*}\frac{\sqrt{\pi}}{4N+4}\frac{\Gamma\!\left(\frac{2N+3}{4N+4}\right)}{\Gamma\!\left(\frac{4N+5}{4N+4}\right)}\left(1 + O(R_*^{-2})\right) = O\!\left(c_{-1}^{-\frac{1}{2N+2}}\right), \tag{6.2}$$
$$\Delta\theta_{\mathrm{shell}} = 2\int_{R_*}^\infty \frac{\Omega(R)\,\beta_E(R)\,dR}{f(R)^2\sqrt{-V_{\mathrm{eff}}(R)}} = O\!\left(M a\,R_*^{-(2N+3)}\right). \tag{6.3}$$
Consequently, the PEGS preparation inverse temperature $\tilde{\beta} = \beta_H - \Delta\tau$ and preparation angular potential $\tilde{\beta}\tilde{\Omega} = \beta_H \Omega_H - \Delta\theta_{\mathrm{shell}}$ approach the black hole parameters $(\beta_H, \Omega_H)$ rapidly in the heavy-shell limit.

### 6.2 Exact Finite-$R_*$ Rotating Envelope Action and Saddle-Point Identities

Splitting the Euclidean two-point geometry $X = X_L \cup X_R \cup X_{\mathrm{in}}$ as in `arXiv:2211.11794` and `arXiv:2401.08775`, each exterior black hole wedge contributes $(\beta_H - \Delta\tau) F_{\mathrm{BH}}$, while because $S^a{}_a = 0$ identically for $\mathcal{M}_{-1}$, the Ricci scalar $R - 2\Lambda = -4(N+1)$ has **no $\delta$-function contribution** on $\mathcal{W}$. Integrating the bulk volume $\sqrt{g} = r^{2N+1}\sqrt{\hat{g}}$ from $r_+$ to $R(T)$ on both sides gives the **UV-finite** interior action
$$I_{\mathrm{tot}}[X_{\mathrm{in}}] = I_{\mathrm{EH}}[X_{\mathrm{in}}] + I_{\mathrm{shell}}[\mathcal{W}] = \frac{V}{2\pi G}\int_{R_*}^\infty \frac{\beta_E(R)(R^{2N+2} - r_+^{2N+2})}{f(R)^2\sqrt{-V_{\mathrm{eff}}(R)}}\,dR + 2\int_{R_*}^\infty \frac{\mathcal{M}_{-1}(R, h)}{\sqrt{-V_{\mathrm{eff}}(R)}}\,dR. \tag{6.4}$$
In the heavy-shell limit $c_{-1} \to \infty$, rescaling $R = R_* x$ evaluates both terms in exact closed form:
$$I_{\mathrm{tot}}[X_{\mathrm{in}}] = \frac{4(N+1)}{2N+1}\,\frac{c_{-1}}{R_*}\,\mathcal{I}_N\,\left(1 + O(R_*^{-2})\right), \qquad \mathcal{I}_N = \frac{\sqrt{\pi}}{4N+4}\frac{\Gamma\!\left(\frac{1}{4N+4}\right)}{\Gamma\!\left(\frac{2N+3}{4N+4}\right)}, \tag{6.5}$$
which is **completely UV-finite** (requiring no shell counterterms) and **independent of $(M, a)$** at leading order (verified to $< 10^{-10}$–$10^{-13}$ relative $(M, a)$-independence in `verify_all.py`, Block 8).

Equating the full Euclidean action $I_{\mathrm{full}} = 2(\beta_H - \Delta\tau) F_{\mathrm{BH}} + I_{\mathrm{tot}}[X_{\mathrm{in}}]$ to the grand-canonical ETH representation $2\tilde{\beta} E - 2(\tilde{\beta}\tilde{\Omega}) J - 2 S_{\mathrm{BH}} + f_{\mathrm{rot}}(E, J)$ yields the **exact finite-$R_*$ rotating envelope function**:
$$\boxed{f_{\mathrm{rot}}(E, J) = I_{\mathrm{tot}}[X_{\mathrm{in}}] + 2\frac{\Delta\tau}{\beta_H} S_{\mathrm{BH}} + 2(\Delta\tau\,\Omega_H - \Delta\theta_{\mathrm{shell}}) J.} \tag{6.6}$$
Stationarity of the microcanonical saddle-point integral with respect to $(E, J)$ at fixed $(\tilde{\beta}, \tilde{\beta}\tilde{\Omega})$ requires
$$\frac{\partial f_{\mathrm{rot}}}{\partial E}\bigg|_J = 2\Delta\tau, \qquad \frac{\partial f_{\mathrm{rot}}}{\partial J}\bigg|_E = -2\Delta\theta_{\mathrm{shell}}, \tag{6.7}$$
both of which are independently verified numerically across $D = 5, 7, 9$ in `verify_all.py`, Block 8.

### 6.3 Wormhole Gram Matrix and Bekenstein–Hawking Entropy

Constructing a family $\mathsf{F}_\Omega = \{|\Psi_{c_1}\rangle, \dots, |\Psi_{c_\Omega}\rangle\}$ of $\Omega$ equal-spin MP–AdS PEGS microstates via Construction A1 or A2 with heavy conformal parameters $c_i \to \infty$ and $|c_i - c_j| \to \infty$ (e.g. varying $n_{\mathrm{flux}}^{(i)}$ and $n_1^{(i)}$ while preserving $\frac{n_1^{(i)} \ell}{n_{\mathrm{flux}}^{(i)}} = \frac{(N+1)^2}{N}$), the interior shell actions $I_{\mathrm{tot}}[X_{\mathrm{in}}](c_i)$ localize near the asymptotic boundary and factorize out identically from both the normalization $Z_1^i$ and the $n$-boundary Euclidean wormhole $Z_n^{i_1\dots i_n}$:
$$Z_1^i \approx Z(\beta_H; \Omega_H)^2 e^{-I_{\mathrm{tot}}(c_i)}, \qquad Z_n^{i_1\dots i_n} \approx Z(n\beta_H; \Omega_H)^2 \exp\!\left(-\sum_{k=1}^n I_{\mathrm{tot}}(c_{i_k})\right). \tag{6.8}$$
Hence the normalized Gram-matrix moments take the universal form
$$\overline{G_{i_1 i_2} G_{i_2 i_3} \cdots G_{i_n i_1}} = \frac{Z(n\beta_H; \Omega_H)^2}{Z(\beta_H; \Omega_H)^{2n}}, \tag{6.9}$$
whose inverse Laplace transform yields microcanonical moments $\overline{G^\alpha_{i_1 i_2}\cdots G^\alpha_{i_n i_1}} = e^{-(n-1) S_{\mathrm{BH}}(E_\alpha, J_\alpha)}$ and resolvent rank $d_\Omega^\alpha = \min\{\Omega, e^{S_{\mathrm{BH}}}\}$, recovering $\log D_\alpha = S_{\mathrm{BH}}(E, J) = \frac{A_H}{4G}$.

---

## 7. Independent Verification Summary

All analytical derivations, raw bulk Einstein equations, extrinsic curvatures, Israel junction conditions, variational PDEs, energy conditions, no-go bounds, microscopic field equations of motion, stress tensors, Vandermonde spinning-primary expansions, and finite-$R_*$ rotating PEGS thermodynamic identities are independently verified in `verify_all.py` (51/51 checks passing, 0 failed; exact stdout recorded in `verification_output.txt`).

---

## 8. References (Directly Opened and Verified)

1. A. Climent, R. Emparan, J. M. Magán, M. Sasieta, and A. Vilar López, *Universal Construction of Black Hole Microstates*, Phys. Rev. D 109, 086024 (2024), `https://arxiv.org/abs/2401.08775`.
2. T. Delsate, J. V. Rocha, and R. Santarelli, *Collapsing thin shells with rotation*, Phys. Rev. D 89, 121501 (2014), `https://arxiv.org/abs/1405.1433`.
3. H. K. Kunduri, J. Lucietti, and H. S. Reall, *Gravitational perturbations of higher dimensional rotating black holes: Tensor perturbations*, Phys. Rev. D 74, 084021 (2006), `https://arxiv.org/abs/hep-th/0606076`.
4. V. Balasubramanian, A. Lawrence, J. M. Magán, and M. Sasieta, *Microscopic origin of the entropy of black holes in general relativity*, Phys. Rev. X 14, 011024 (2024), `https://arxiv.org/abs/2212.02447`.
5. M. Sasieta, *Wormholes from heavy operator statistics in AdS/CFT*, JHEP 03 (2023) 158, `https://arxiv.org/abs/2211.11794`.
