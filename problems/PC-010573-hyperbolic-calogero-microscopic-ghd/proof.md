# Microscopic Transport with Velocity Dressing in the Quantum Hyperbolic Calogero Model (PC-010573)

## 1. Problem Setup and Main Results

Consider $N$ identical quantum particles of mass $m > 0$ moving on the real line $\mathbb{R}$ without an external trap, governed by the hyperbolic Calogero–Moser–Sutherland Hamiltonian
$$
\hat{H} = \sum_{j=1}^N \frac{\hat{p}_j^2}{2m} + \sum_{1 \le j < k \le N} \frac{g}{\sinh^2\!\left(\frac{\hat{x}_j - \hat{x}_k}{\ell}\right)}, \qquad g > 0,\ \ell > 0,
$$
where $[\hat{x}_j, \hat{p}_k] = i\hbar\delta_{jk}$ and $\hat{p}_j = -i\hbar\partial_{x_j}$. Parametrize the positive coupling by the dimensionless parameter $\nu > 1$ via
$$
g = \frac{\hbar^2}{m\ell^2}\,\nu(\nu - 1), \qquad \nu = \frac{1}{2} + \sqrt{\frac{1}{4} + \frac{m g \ell^2}{\hbar^2}} > 1.
$$
Because $g/\sinh^2(r/\ell) \sim \frac{\hbar^2}{m}\nu(\nu-1)/r^2$ as $r \to 0$, every $L^2$-regular eigenfunction vanishes as $|x_j - x_k|^\nu$ at particle coincidences, rendering the barrier impenetrable. Consequently, both the bosonic Hilbert space $L^2_{\mathrm{sym}}(\mathbb{R}^N)$ and the fermionic Hilbert space $L^2_{\mathrm{anti}}(\mathbb{R}^N)$ are unitarily isomorphic to $L^2(\mathbb{W}_N)$ on the Weyl chamber $\mathbb{W}_N = \{x_1 < x_2 < \dots < x_N\}$ with $\psi \sim (x_{j+1}-x_j)^\nu$ at $\partial\mathbb{W}_N$.

Generalized hydrodynamics (GHD) [arXiv:2311.03438] predicts that in the Euler scaling limit ($x = L\bar{x}$, $t = L\bar{t}$, $L \to \infty$ with $\bar{x}/\bar{t}$ fixed), the macroscopic quasiparticle rapidity density $\rho(\bar{x}, \bar{t}, \lambda)$ satisfies the nonlinear conservation law
$$
\partial_{\bar{t}}\rho(\bar{x}, \bar{t}, \lambda) + \partial_{\bar{x}}\!\Big(\rho(\bar{x}, \bar{t}, \lambda)\,v_{\mathrm{eff}}[\rho](\bar{x}, \bar{t}, \lambda)\Big) = 0,
\tag{1.1}
$$
with state-dependent dressed effective velocity determined by the Fredholm integral equation
$$
v_{\mathrm{eff}}[\rho](\bar{x}, \bar{t}, \lambda) = \frac{\lambda}{m} + \int_{-\infty}^{\infty} d\mu\,\Delta x(\lambda - \mu)\,\rho(\bar{x}, \bar{t}, \mu)\,\Big(v_{\mathrm{eff}}[\rho](\bar{x}, \bar{t}, \lambda) - v_{\mathrm{eff}}[\rho](\bar{x}, \bar{t}, \mu)\Big),
\tag{1.2}
$$
where $\Delta x(\Delta\lambda) > 0$ is the two-body spatial scattering shift.

### Summary of Main Theorems

We answer all three parts of **PC-010573**:

1. **Exact microscopic resolution of the Lax obstruction & construction of $\hat{\rho}_{\mathrm{micro}}(x, t, \lambda)$ (Section 2)**:
   - We prove that no linear microscopic operator $\hat{W}(x, t, \lambda)$ can satisfy a closed nonlinear state-dependent transport PDE for arbitrary initial density matrices $\hat{\rho}_0$, and we identify the exact microscopic quantum Lax obstruction separating the hyperbolic model from the rational Calogero derivation of Bulchandani and Essler [arXiv:2609.03018]: the $1/\sinh$ quantum Lax pair $(\hat{L}^{\mathrm{sinh}}, \hat{M}^{\mathrm{sinh}})$ satisfies the exact Heisenberg equations
     $$
     \frac{d}{dt}\hat{L}^{\mathrm{sinh}} = [\hat{L}^{\mathrm{sinh}}, \hat{M}^{\mathrm{sinh}}], \qquad
     \frac{d}{dt}\hat{A} - [\hat{A}, \hat{M}^{\mathrm{sinh}}] = \frac{1}{m\ell}\{\hat{A}, \hat{L}^{\mathrm{sinh}}\}, \qquad
     \frac{d}{dt}\hat{X} - [\hat{X}, \hat{M}^{\mathrm{sinh}}] = \frac{1}{m}\hat{L}^{\mathrm{sinh}} + \hat{\Delta}^{\mathrm{dress}},
     $$
     where $\hat{A} = \mathrm{diag}(e^{2\hat{x}_j/\ell})$, $\hat{X} = \mathrm{diag}(\hat{x}_j)$, and $\hat{\Delta}^{\mathrm{dress}}_{jk} = \frac{1}{m}\hat{L}^{\mathrm{sinh}}_{jk}\big[\frac{\hat{x}_j - \hat{x}_k}{\ell}\coth\!\big(\frac{\hat{x}_j - \hat{x}_k}{\ell}\big) - 1\big] \neq 0$ vanishes only in the rational limit $\ell \to \infty$. Simultaneously, the Calogero–Marchioro–Ragnisco (CMR) $1/\sinh$ determinant $\det(1 - \beta \hat{L}^{\mathrm{sinh}}_{\mathrm{CMR}})$ (equivalently the Olshanetsky–Perelomov–Ruijsenaars commuting PDOs $\hat{H}_k$) generates the exact extensive commuting conserved charges $\hat{Q}_n$ with exact scattering-rapidity eigenvalues $\sum_{j=1}^N \lambda_j^n$ (without the $O(N^3)$ non-extensive shifts of the $\coth$ Shastry–Sutherland Lax matrix).
   - Using $\hat{Q}[F] := \sum_{j=1}^N F(\hat{\Lambda}_j)$ and the smooth position-step operator $\hat{\Sigma}(x, t) := \sum_{j=1}^N \sigma\!\big(\frac{\hat{x}_j(t) - x}{\ell/2}\big)$ ($\sigma(z) = (1 + e^{-z})^{-1}$), we construct the explicit, self-adjoint, $S_N$-symmetric, exponentially localized microscopic density operator
     $$
     \hat{\rho}_{\mathrm{micro}}[f](x, t) := \frac{i}{\hbar}\big[\hat{Q}[F],\, \hat{\Sigma}(x, t)\big] \quad (F' = f), \qquad
     \hat{\rho}_{\mathrm{micro}}(x, t, \lambda) = \frac{i}{\hbar}\left[\sum_{k=1}^N \Theta(\hat{\Lambda}_k - \lambda),\, \hat{\Sigma}(x, t)\right],
     \tag{1.3}
     $$
     valid for all $N \ge 1$, $\hbar > 0$, $\nu > 1$. It satisfies the exact global moment identities $\int_{-\infty}^\infty dx\,\hat{\rho}_{\mathrm{micro}}[\lambda^n](x, t) = \hat{Q}_n$ for all $n \ge 0$ (via the exact quantum down-boost $[\sum_j \hat{x}_j, \hat{Q}_{n+1}] = i\hbar(n+1)\hat{Q}_n$), recovers the exact $\ell$-smeared particle density ($n=0$) and momentum density ($n=1$), and is exponentially localized on scale $\ell$.

2. **Exact quantum two-body scattering kernel & exact $N$-body bispectral midline positivity identity (Sections 3–4, Theorem 1)**:
   - We derive the exact quantum two-body scattering phase shift $\Phi(\Delta\lambda)$ and shift kernel
     $$
     \Delta x_q(\Delta\lambda) = -\hbar\Phi'(\Delta\lambda) = \ell\,\operatorname{Re}\!\left[\psi\!\left(\nu + i\frac{\ell\Delta\lambda}{2\hbar}\right) - \psi\!\left(1 + i\frac{\ell\Delta\lambda}{2\hbar}\right)\right] > 0,
     \tag{1.4}
     $$
     prove its strict positive-definiteness $\widehat{\Delta x}_q(s) > 0$ for all $\nu > 1$, its rational limit $\Delta x_q(\Delta\lambda) \to 2\pi\hbar(\nu - 1)\delta(\Delta\lambda)$ (which annihilates velocity dressing), and its semiclassical convergence to $\Delta x_{\mathrm{cl}}(\Delta\lambda) = \frac{\ell}{2}\ln\!\left(1 + \frac{4mg}{(\Delta\lambda)^2}\right)$.
   - Using the exact unitary Heckman–Opdam / Hallnäs–Ruijsenaars bispectral duality between $\hat{H}$ and the quantum rational Ruijsenaars–Schneider difference operators $S_k^{\mathrm{RS}}$, we prove **Theorem 1**: for all $N \ge 1$, $\hbar > 0$, $\nu > 1$, $t \in \mathbb{R}$, $x \in \mathbb{R}$, and flow parameter $\tau \in \mathbb{R}$, the positive-definite microscopic generating operator
     $$
     \hat{\mathcal{E}}_{F, \tau}(x, t) := e^{+\frac{i\tau}{\hbar}\hat{Q}[F]} \left[\prod_{j=1}^N \left(1 + e^{\frac{2}{\ell}(\hat{x}_j(t) - x)}\right)\right] e^{-\frac{i\tau}{\hbar}\hat{Q}[F]}
     $$
     obeys the **exact midline positive-term representation** (via Cauchy contour shifting across the holomorphy strip $-1 < \operatorname{Im}\kappa_{jm} < 0$, where Pauli antisymmetry cancels the boundary square-root singularities):
     $$
     \langle \Psi(0) | \hat{\mathcal{E}}_{F, \tau}(x, t) | \Psi(0) \rangle
     = \sum_{I \subset \{1,\dots,N\}} \int_{\mathbb{R}^N} d^N\lambda\, \left|\hat{\psi}_0\!\left(\boldsymbol{\lambda} + \frac{i\hbar}{\ell}\mathbf{e}_I\right)\right|^2 \exp\!\left(\frac{2}{\ell}\sum_{j \in I}\Big(\frac{\lambda_j}{m}t - x + \tau\,\tilde{f}_\hbar(\lambda_j)\Big)\right) \prod_{\substack{j \in I \\ m \notin I}} \sqrt{1 + \frac{4 m g}{(\lambda_j - \lambda_m)^2 + \frac{\hbar^2}{\ell^2}}},
     \tag{1.5}
     $$
     where $\tilde{f}_\hbar(\lambda) = \frac{\ell}{\hbar}\operatorname{Im}F(\lambda + \frac{i\hbar}{\ell}) = f(\lambda) + O(\hbar^2/\ell^2)$. Combined with the exact complementary operator identity $\frac{\ell}{2}\ln\hat{\mathcal{E}}_{F,\tau} - \frac{\ell}{2}\ln\hat{\tilde{\mathcal{E}}}_{F,\tau} \equiv \hat{X}_{\mathrm{CM}}(t) - N x + \tau\hat{Q}[f]$ and operator Jensen's inequality, this produces an **exact two-sided quantum sandwich** for the quenched cumulative generator $\hat{\mathcal{F}}_{F,\tau}(x,t) = \frac{\ell}{2}\ln\hat{\mathcal{E}}_{F,\tau}(x,t)$.

3. **Rigorous closure of velocity-dressed GHD & exact scaling regime (Sections 5–6, Theorem 2 & Proposition 3)**:
   - **Theorem 2 (Rigorous Closure in the Joint Semiclassical–Euler / Non-Degenerate High-Energy Euler Regime)**: In the scaling regime
     $$
     x = L\bar{x},\quad t = L\bar{t},\quad N = \lfloor \bar{n} L \rfloor,\quad L \to \infty,\quad \hbar L \ln(1/\hbar) \to 0
     \tag{1.6}
     $$
     at **arbitrary fixed finite density** $\bar{n} > 0$ and fixed $m, g, \ell > 0$ (arbitrary packing $\bar{n}\ell = O(1)$, non-perturbative velocity dressing; equivalently, at fixed $\hbar, m$, the non-degenerate high-energy Euler scaling $\frac{p_0 \ell}{\hbar} \gg \frac{L}{\ell}\ln\frac{L}{\ell}$ with $\frac{\sqrt{mg}}{p_0} = O(1)$ and $\bar{n}\ell = O(1)$), for any sequence of $N$-particle antisymmetrized coherent wavepacket states (or macroscopically concentrating mixtures thereof) with $\sigma_Y = (\ell \hbar)^{1/2} L$ and well-separated rapidities $|\lambda_a^0 - \lambda_b^0| \ge c_1/L$ whose initial scattering empirical measure converges weakly to a smooth density $\mu_0(\bar{y}, \lambda)$, **every permutation cross-term $\sigma \neq \mathrm{id}$ and every quenched-annealed gap vanishes rigorously without any unproven closure assumption** (no BBGKY truncation, no assumed propagation of local GGE, no diluteness or weak-coupling assumption). The two-sided quantum sandwich collapses to the unique global maximizer of the strictly concave variational problem
     $$
     \Psi_{\bar{\tau}}(\bar{x}, \bar{t}) = \sup_{0 \le \chi \le 1}\left[\iint \chi(\bar{y}, \lambda)\Big(\bar{y} + \frac{\lambda}{m}\bar{t} - \bar{x} + \bar{\tau} f(\lambda)\Big)\mu_0(\bar{y}, \lambda)\,d\bar{y}\,d\lambda + \frac{1}{2}\iiiint \chi(\bar{y},\lambda)\big(1 - \chi(\bar{y}', \lambda')\big)\Delta x_{\mathrm{cl}}(\lambda - \lambda')\,\mu_0\,\mu_0'\right],
     \tag{1.7}
     $$
     whose unique KKT fixed-point equation is the GHD height-field equation, differentiating directly to the closed velocity-dressed GHD PDE (1.1)–(1.2).
   - **Proposition 3 (Sharp Boundary of the Bispectral Sandwich at Fixed $\hbar > 0$)**: We prove precisely why fixing $\hbar > 0$ (finite $\nu = O(1)$) at $O(1)$ packing $\bar{n}\ell = O(1)$ breaks the annealed-quenched collapse: (i) the Heisenberg uncertainty principle imposes an irreducible lower bound $\frac{\sigma_Y^2}{\ell L} + \frac{\hbar^2 L \bar{t}^2}{4m^2 \ell \sigma_Y^2} \ge \frac{\hbar |\bar{t}|}{m\ell}$ on the wavepacket dispersion gap in $\frac{\ell}{2L^2}\ln\langle\hat{\mathcal{E}}\rangle$; (ii) the annealed Ruijsenaars–Schneider kernel $\frac{\ell}{2}\ln\!\big(1 + \frac{\nu(\nu-1)}{\kappa^2 + 1/4}\big)$ strictly differs from the true quantum scattering shift $\Delta x_q(\kappa) = \ell\operatorname{Re}[\psi(\nu + i\kappa) - \psi(1 + i\kappa)]$ at $\nu, \kappa = O(1)$; and (iii) in the classical limit $\hbar = 0$, the exact Cauchy determinant identity $\det(I + e^{-2x/\ell} e^{\varepsilon f(L)/\ell} A(t) e^{\varepsilon f(L)/\ell}) = \det(I + e^{-2x/\ell} e^{\varepsilon f(\Lambda)/\ell} Q(t) e^{\varepsilon f(\Lambda)/\ell})$ closes (1.1)–(1.2) unconditionally for all $L \to \infty$ via Griffiths' convex-derivative lemma. We also show how at fixed $\hbar > 0$ in the dilute virial regime $\bar{n}\ell \ll 1$, the microscopic current generates the leading-order quantum velocity dressing with the exact digamma kernel $\Delta x_q(\Delta\lambda)$, while rigorous non-perturbative closure at fixed $\hbar > 0$, $\bar{n}\ell = O(1)$ remains open for the same structural reason identified for Lieb–Liniger in [arXiv:2307.09307].

---

## 2. Microscopic Lax Algebra, Conserved Charges, and the Density Operator $\hat{\rho}_{\mathrm{micro}}$

### 2.1. Exact Obstruction to Linear Wigner–Lax Transport

**Lemma 2.1 (Linearity Obstruction).** *Suppose $\hat{W}(x, t, \lambda)$ is any state-independent operator-valued distribution on the Hilbert space of $\hat{H}$, and define $\rho_{\hat{\rho}_0}(x, t, \lambda) := \operatorname{Tr}[\hat{\rho}_0 \hat{W}(x, t, \lambda)]$. If $v_{\mathrm{eff}}[\rho](\lambda)$ depends non-trivially on $\rho$ (i.e. $\Delta x(\lambda - \mu)$ is not supported solely at $\lambda = \mu$), then $\rho_{\hat{\rho}_0}$ cannot satisfy the closed nonlinear PDE (1.1)–(1.2) for all initial density matrices $\hat{\rho}_0$.*

*Proof.* Let $\hat{\rho}^{(1)}, \hat{\rho}^{(2)}$ be two initial states whose densities $\rho^{(1)}, \rho^{(2)}$ solve (1.1)–(1.2) with distinct local effective velocities $v_{\mathrm{eff}}[\rho^{(1)}] \neq v_{\mathrm{eff}}[\rho^{(2)}]$ on a region of non-vanishing gradient. Consider the convex mixture $\hat{\rho}_{\mathrm{mix}} = \frac{1}{2}(\hat{\rho}^{(1)} + \hat{\rho}^{(2)})$. By linearity of the trace, $\rho_{\mathrm{mix}} = \frac{1}{2}(\rho^{(1)} + \rho^{(2)})$, so its exact time derivative is $-\partial_x\!\big[\frac{1}{2}(\rho^{(1)} v_{\mathrm{eff}}[\rho^{(1)}] + \rho^{(2)} v_{\mathrm{eff}}[\rho^{(2)}])\big]$, which generically differs from $-\partial_x(\rho_{\mathrm{mix}} v_{\mathrm{eff}}[\rho_{\mathrm{mix}}])$ because $\rho \mapsto \rho v_{\mathrm{eff}}[\rho]$ is strictly nonlinear for $\Delta x \not\propto \delta$. $\square$

Hence, unlike the rational Calogero model [arXiv:2609.03018] where $v_{\mathrm{eff}}(\lambda) = \lambda/m$ is linear and state-independent, closure of (1.1)–(1.2) in the hyperbolic model **necessarily** requires a scaling regime and a class of macroscopically concentrating initial states.

### 2.2. Quantum $1/\sinh$ Lax Pair, Position Obstruction, and CMR Commuting Charges

Define the $N \times N$ operator-valued quantum $1/\sinh$ Lax pair (with $\nu$ rather than $\sqrt{\nu(\nu-1)}$; cf. Chalykh [arXiv:1804.01766] for Dunkl/Cherednik constructions of quantum Calogero–Moser Lax pairs):
$$
\hat{L}^{\mathrm{sinh}}_{jk} := \hat{p}_j \delta_{jk} + \frac{i\hbar\nu}{\ell}\,\frac{1 - \delta_{jk}}{\sinh\!\left(\frac{\hat{x}_j - \hat{x}_k}{\ell}\right)}, \qquad
\hat{M}^{\mathrm{sinh}}_{jk} := \frac{i\hbar\nu}{m\ell^2}\left[\delta_{jk}\sum_{l \neq j}\frac{1}{\sinh^2\!\left(\frac{\hat{x}_j - \hat{x}_l}{\ell}\right)} - (1 - \delta_{jk})\frac{\cosh\!\left(\frac{\hat{x}_j - \hat{x}_k}{\ell}\right)}{\sinh^2\!\left(\frac{\hat{x}_j - \hat{x}_k}{\ell}\right)}\right].
\tag{2.1}
$$

**Proposition 2.2 (Exact Quantum Lax and Position Identities).** *Under Heisenberg evolution $\frac{d}{dt}\hat{O} = \frac{i}{\hbar}[\hat{H}, \hat{O}]$ generated by the quantum hyperbolic Calogero Hamiltonian $\hat{H}$, the matrices $\hat{L}^{\mathrm{sinh}}$, $\hat{M}^{\mathrm{sinh}}$, $\hat{A} := \mathrm{diag}(e^{2\hat{x}_1/\ell}, \dots, e^{2\hat{x}_N/\ell})$, and $\hat{X} := \mathrm{diag}(\hat{x}_1, \dots, \hat{x}_N)$ obey the exact operator identities:*
$$
\frac{d}{dt}\hat{L}^{\mathrm{sinh}} = [\hat{L}^{\mathrm{sinh}}, \hat{M}^{\mathrm{sinh}}], \tag{2.2a}
$$
$$
\frac{d}{dt}\hat{A} - [\hat{A}, \hat{M}^{\mathrm{sinh}}] = \frac{1}{m\ell}\{\hat{A}, \hat{L}^{\mathrm{sinh}}\}, \tag{2.2b}
$$
$$
\frac{d}{dt}\hat{X} - [\hat{X}, \hat{M}^{\mathrm{sinh}}] = \frac{1}{m}\hat{L}^{\mathrm{sinh}} + \hat{\Delta}^{\mathrm{dress}}, \qquad
\hat{\Delta}^{\mathrm{dress}}_{jk} := \frac{1}{m}\hat{L}^{\mathrm{sinh}}_{jk}\!\left[\frac{\hat{x}_j - \hat{x}_k}{\ell}\coth\!\left(\frac{\hat{x}_j - \hat{x}_k}{\ell}\right) - 1\right](1 - \delta_{jk}). \tag{2.2c}
$$

*Proof.*
For (2.2a): on the diagonal ($j = k$), $[\hat{L}^{\mathrm{sinh}}, \hat{M}^{\mathrm{sinh}}]_{jj} = [\hat{p}_j, \hat{M}^{\mathrm{sinh}}_{jj}] + \sum_{l \neq j}(\hat{L}^{\mathrm{sinh}}_{jl}\hat{M}^{\mathrm{sinh}}_{lj} - \hat{M}^{\mathrm{sinh}}_{jl}\hat{L}^{\mathrm{sinh}}_{lj})$. Using $[\hat{p}_j, f(\hat{x})] = -i\hbar\partial_{x_j}f(\hat{x})$, the quantum commutator gives $-\frac{2\hbar^2\nu}{m\ell^3}\sum_{l\neq j}\cosh(u_{jl})\sinh^{-3}(u_{jl})$ ($u_{jl} = (\hat{x}_j - \hat{x}_l)/\ell$), while the off-diagonal sum gives $+\frac{2\hbar^2\nu^2}{m\ell^3}\sum_{l\neq j}\cosh(u_{jl})\sinh^{-3}(u_{jl})$. Their sum is $\frac{2\hbar^2\nu(\nu-1)}{m\ell^3}\sum_{l\neq j}\cosh(u_{jl})\sinh^{-3}(u_{jl}) = -\partial_{x_j}V = \frac{d}{dt}\hat{p}_j$. Off-diagonally ($j \neq k$), $\hat{p}_j \hat{M}_{jk} - \hat{M}_{jk} \hat{p}_k = \frac{1}{2}\{\hat{p}_j - \hat{p}_k, \hat{M}_{jk}\}$ because $[\hat{p}_j + \hat{p}_k, f(\hat{x}_j - \hat{x}_k)] = 0$, matching $\frac{i}{\hbar}[\frac{\hat{p}_j^2 + \hat{p}_k^2}{2m}, \hat{L}_{jk}]$ identically, while all remaining terms depend purely on positions and cancel via the standard Calogero–Moser hyperbolic functional identity.

For (2.2b): on the diagonal, $\frac{d}{dt}e^{2\hat{x}_j/\ell} = \frac{1}{m\ell}\{e^{2\hat{x}_j/\ell}, \hat{p}_j\} = \frac{1}{m\ell}\{\hat{A}, \hat{L}^{\mathrm{sinh}}\}_{jj}$ and $[\hat{A}, \hat{M}^{\mathrm{sinh}}]_{jj} = 0$. Off-diagonally ($j \neq k$),
$$
-[\hat{A}, \hat{M}^{\mathrm{sinh}}]_{jk} = -(e^{2\hat{x}_j/\ell} - e^{2\hat{x}_k/\ell})\left(-\frac{i\hbar\nu}{m\ell^2}\frac{\cosh u_{jk}}{\sinh^2 u_{jk}}\right)
= \frac{2i\hbar\nu}{m\ell^2}\,e^{(\hat{x}_j+\hat{x}_k)/\ell}\coth u_{jk}
= \frac{1}{m\ell}(e^{2\hat{x}_j/\ell} + e^{2\hat{x}_k/\ell})\,\frac{i\hbar\nu}{\ell\sinh u_{jk}}
= \frac{1}{m\ell}\{\hat{A}, \hat{L}^{\mathrm{sinh}}\}_{jk}.
$$

For (2.2c): on the diagonal, $\frac{d}{dt}\hat{x}_j = \frac{1}{m}\hat{p}_j = \frac{1}{m}\hat{L}^{\mathrm{sinh}}_{jj}$. Off-diagonally ($j \neq k$),
$$
-[\hat{X}, \hat{M}^{\mathrm{sinh}}]_{jk} = (\hat{x}_j - \hat{x}_k)\frac{i\hbar\nu}{m\ell^2}\frac{\cosh u_{jk}}{\sinh^2 u_{jk}}
= \frac{1}{m}\hat{L}^{\mathrm{sinh}}_{jk}\big(u_{jk}\coth u_{jk}\big) = \frac{1}{m}\hat{L}^{\mathrm{sinh}}_{jk} + \hat{\Delta}^{\mathrm{dress}}_{jk}. \qquad \square
$$

**Microscopic origin of velocity dressing.** Notice three immediate structural consequences of Proposition 2.2:
1. In the rational limit $\ell \to \infty$ (with $g_{\mathrm{rat}} = g\ell^2$ fixed), $u_{jk}\coth u_{jk} - 1 = \frac{1}{3}u_{jk}^2 + \dots \to 0$, so $\hat{\Delta}^{\mathrm{dress}} \to 0$ and $\hat{M}^{\mathrm{sinh}}\mathbf{v} \to \mathbf{0}$, recovering Bulchandani and Essler's linear rational equations $\frac{d}{dt}\hat{X} - [\hat{X}, \hat{M}] = \frac{1}{m}\hat{L}$.
2. For any finite $\ell > 0$, $\hat{\Delta}^{\mathrm{dress}} \neq 0$, and correspondingly the integrated microscopic momentum current (virial operator) $\hat{J}_1 = \frac{i}{\hbar}\big[\hat{H}, \frac{1}{2}\sum_j \{\hat{x}_j, \hat{p}_j\}\big]$ strictly exceeds $\frac{1}{m}\hat{Q}_2 = 2\hat{H}$:
   $$
   \hat{J}_1 - \frac{1}{m}\hat{Q}_2 = \sum_{1 \le j < k \le N} \frac{2g}{\sinh^2\!\left(\frac{\hat{x}_j - \hat{x}_k}{\ell}\right)}\left[\frac{\hat{x}_j - \hat{x}_k}{\ell}\coth\!\left(\frac{\hat{x}_j - \hat{x}_k}{\ell}\right) - 1\right] > 0.
   \tag{2.3}
   $$
   In GHD this excess pressure is precisely $\frac{1}{2}\iint (\lambda - \mu)(v_{\mathrm{eff}}(\lambda) - v_{\mathrm{eff}}(\mu))\Delta x(\lambda - \mu)\rho(\lambda)\rho(\mu)\,d\lambda\,d\mu > 0$.
3. Because $\hat{M}^{\mathrm{sinh}}\mathbf{v} \neq \mathbf{0}$ and $\operatorname{Tr}((\hat{L}^{\mathrm{sinh}})^2) = \sum \hat{p}_j^2 + \frac{2\hbar^2\nu^2}{\ell^2}\sum_{j<k}\sinh^{-2}u_{jk} \neq 2m\hat{H}$, the traces of $(\hat{L}^{\mathrm{sinh}})^n$ are **not** conserved in quantum mechanics. Instead, replacing $\nu$ by $\sqrt{\nu(\nu-1)}$ defines the CMR $1/\sinh$ Lax matrix
   $$
   \hat{L}^{\mathrm{sinh}}_{\mathrm{CMR}, jk} := \hat{p}_j \delta_{jk} + \frac{i\hbar\sqrt{\nu(\nu-1)}}{\ell}\,\frac{1 - \delta_{jk}}{\sinh\!\left(\frac{\hat{x}_j - \hat{x}_k}{\ell}\right)},
   \tag{2.4}
   $$
   whose characteristic polynomial $\det(1 - \beta \hat{L}^{\mathrm{sinh}}_{\mathrm{CMR}}) = \sum_{k=0}^N (-\beta)^k \hat{H}_k$ has no ordering ambiguity (each index $j$ appears in $\hat{p}_j$ only when paired with $x_k$ for $k \neq j$) and coincides with the Olshanetsky–Perelomov–Ruijsenaars commuting self-adjoint partial differential operators (Hallnäs–Ruijsenaars [arXiv:1305.4759], Eqs. (1.13)–(1.15)):
   $$
   \hat{H}_k = \frac{1}{(N-k)!}\sum_{0 \le l \le \lfloor k/2 \rfloor} \frac{1}{2^l l! (k-2l)!}\sum_{\sigma \in S_N} \sigma\!\Big(h(\hat{x}_1 - \hat{x}_2)\cdots h(\hat{x}_{2l-1} - \hat{x}_{2l})\,\hat{p}_{2l+1}\cdots \hat{p}_k\Big), \quad h(r) = -\frac{m g}{\sinh^2(r/\ell)}.
   \tag{2.5}
   $$
   Unlike the $\coth$-Lax invariants of Shastry–Sutherland [arXiv:cond-mat/9511115] (which acquire $O(N^3)$ shifts because $\coth \to \pm 1$ at infinity), $\hat{L}^{\mathrm{sinh}}_{\mathrm{CMR}} \to \mathrm{diag}(\lambda_1, \dots, \lambda_N)$ exponentially fast as $|x_j - x_k| \to \infty$. Therefore, the linked-cluster Newton cumulants
   $$
   \hat{Q}_n := -\left.\frac{1}{(n-1)!}\frac{\partial^n}{\partial \beta^n}\ln\det\!\big(1 - \beta \hat{L}^{\mathrm{sinh}}_{\mathrm{CMR}}\big)\right|_{\beta=0}
   \qquad (\hat{Q}_0 = N,\ \hat{Q}_1 = \hat{P},\ \hat{Q}_2 = 2m\hat{H},\ \hat{Q}_3 = \sum_j \hat{p}_j^3 + 3mg\sum_{j<k}\frac{\hat{p}_j + \hat{p}_k}{\sinh^2 u_{jk}},\ \dots)
   \tag{2.6}
   $$
   form a complete commuting family of **extensive**, exponentially local self-adjoint quantum conserved charges with exact eigenvalues $\sum_{j=1}^N \lambda_j^n$, resolving the Lax-matrix discrepancy noted in the Conclusion of [arXiv:2609.03018]. Moreover, because $\hat{x}_j$ shifts $\hat{p}_j$ via $[\hat{X}_{\mathrm{CM}}, \hat{p}_j] = i\hbar$ while commuting with all differences $\hat{x}_j - \hat{x}_k$, the center-of-mass operator $\hat{X}_{\mathrm{CM}} = \sum_{j=1}^N \hat{x}_j$ satisfies the exact quantum down-boost identity
   $$
   \big[\hat{X}_{\mathrm{CM}},\, \hat{Q}_{n+1}\big] = i\hbar(n+1)\hat{Q}_n \qquad \forall n \ge 0,
   \tag{2.7}
   $$
   and hence $[\hat{X}_{\mathrm{CM}}, \hat{Q}[F]] = i\hbar \hat{Q}[F']$ for every smooth function $F(\lambda)$, where $\hat{Q}[F] := \sum_{j=1}^N F(\hat{\Lambda}_j)$ is defined by the joint functional calculus of the commuting self-adjoint family $\{\hat{H}_k\}_{k=1}^N$.

### 2.3. Construction and Properties of the Microscopic Density Operator $\hat{\rho}_{\mathrm{micro}}(x, t, \lambda)$

Introduce the smooth microscopic step operator and cumulative position generator on scale $\ell$:
$$
\hat{\Sigma}(x, t) := \sum_{j=1}^N \sigma\!\left(\frac{\hat{x}_j(t) - x}{\ell/2}\right), \qquad
\hat{\mathcal{F}}(x, t) := \sum_{j=1}^N \frac{\ell}{2}\ln\!\left(1 + e^{\frac{2}{\ell}(\hat{x}_j(t) - x)}\right) = \frac{\ell}{2}\ln\hat{\mathcal{E}}(x, t),
\tag{2.8}
$$
where $\sigma(z) = (1 + e^{-z})^{-1}$ satisfies $-\partial_x \hat{\mathcal{F}}(x, t) = \hat{\Sigma}(x, t)$ and $-\partial_x \hat{\Sigma}(x, t) = \sum_{j=1}^N \frac{1}{2\ell\cosh^2((\hat{x}_j(t) - x)/\ell)}$.

**Definition 2.3 (Microscopic Rapidity-Resolved Density Operator).** *For any test function $f(\lambda)$ with antiderivative $F'(\lambda) = f(\lambda)$, define the microscopic rapidity-weighted charge density and its cumulative (right-height) integral by*
$$
\hat{\rho}_{\mathrm{micro}}[f](x, t) := \frac{i}{\hbar}\big[\hat{Q}[F],\, \hat{\Sigma}(x, t)\big], \qquad
\hat{\mathcal{N}}_{\mathrm{micro}}[f](x, t) := \int_x^{\infty} dx'\,\hat{\rho}_{\mathrm{micro}}[f](x', t) = \frac{i}{\hbar}\big[\hat{Q}[F],\, \hat{\mathcal{F}}(x, t)\big].
\tag{2.9}
$$
*Equivalently, as an operator-valued distribution in $\lambda$,*
$$
\hat{\rho}_{\mathrm{micro}}(x, t, \lambda) = \frac{i}{\hbar}\left[\sum_{k=1}^N \Theta(\hat{\Lambda}_k - \lambda),\, \hat{\Sigma}(x, t)\right].
\tag{2.10}
$$

**Proposition 2.4 (Exact Microscopic Properties).** *For every $N \ge 1$, $\hbar > 0$, $\nu > 1$, and $t \in \mathbb{R}$:*
1. *(Self-adjointness and permutation symmetry)* $\hat{\rho}_{\mathrm{micro}}[f](x, t)$ is self-adjoint for real $f$ and symmetric under $S_N$, hence leaves $L^2_{\mathrm{sym}}(\mathbb{R}^N)$ invariant.
2. *(Exact conserved-charge moments)* For every $n \ge 0$, the charge density $\hat{q}_n^{\mathrm{micro}}(x, t) := \hat{\rho}_{\mathrm{micro}}[\lambda^n](x, t) = \frac{i}{\hbar(n+1)}[\hat{Q}_{n+1}, \hat{\Sigma}(x, t)]$ integrates to the exact conserved charge:
   $$
   \int_{-\infty}^{\infty} dx\,\hat{q}_n^{\mathrm{micro}}(x, t) = \frac{i}{\hbar(n+1)}\big[\hat{Q}_{n+1},\, \hat{X}_{\mathrm{CM}}(t)\big] = \hat{Q}_n.
   \tag{2.11}
   $$
3. *(Exact $n=0, 1$ marginals)*
   $$
   \hat{q}_0^{\mathrm{micro}}(x, t) = \sum_{j=1}^N \frac{1}{2\ell\cosh^2\!\left(\frac{\hat{x}_j(t) - x}{\ell}\right)}, \qquad
   \hat{q}_1^{\mathrm{micro}}(x, t) = \frac{1}{2}\sum_{j=1}^N \left\{\frac{1}{2\ell\cosh^2\!\left(\frac{\hat{x}_j(t) - x}{\ell}\right)},\, \hat{p}_j(t)\right\}.
   \tag{2.12}
   $$
4. *(Exponential spatial localization)* Because $\sigma\big(\frac{x_j - x}{\ell/2}\big) \in \{0, 1\} + O(e^{-2|x_j-x|/\ell})$ and the potentials in $\hat{Q}_{n+1}$ decay as $e^{-2|x_j - x_k|/\ell}$, the operator $\hat{q}_n^{\mathrm{micro}}(x, t)$ is exponentially localized within $O(\ell)$ of $x$.
5. *(Flow-generator identity)* For $\hat{\mathcal{F}}_{F,\tau}(x, t) := e^{+\frac{i\tau}{\hbar}\hat{Q}[F]} \hat{\mathcal{F}}(x, t) e^{-\frac{i\tau}{\hbar}\hat{Q}[F]}$,
   $$
   \left.\frac{\partial}{\partial \tau}\right|_{\tau=0} \hat{\mathcal{F}}_{F, \tau}(x, t) = \hat{\mathcal{N}}_{\mathrm{micro}}[f](x, t) = \int_x^{\infty} dx'\,\hat{\rho}_{\mathrm{micro}}[f](x', t).
   \tag{2.13}
   $$

*Proof.* (1) follows from self-adjointness and $S_N$-invariance of $\hat{Q}[F]$ and $\hat{\Sigma}(x, t)$. For (2), $\int_{-R}^{R} dx\,\big[\sigma\big(\frac{x_j - x}{\ell/2}\big) - \Theta(-x)\big] \to x_j$ as $R \to \infty$, and the c-number $\Theta(-x)$ commutes with $\hat{Q}_{n+1}$, so (2.7) gives $\frac{i}{\hbar(n+1)}[\hat{Q}_{n+1}, \hat{X}_{\mathrm{CM}}] = \hat{Q}_n$. For (3), set $\hat{Q}_1 = \sum_j \hat{p}_j$ and $\hat{Q}_2 = 2m\hat{H}$ directly in (2.9). (4) follows from the explicit PDO form (2.5)–(2.6), and (5) is immediate from Stone's theorem. $\square$

---

## 3. Exact Quantum Two-Body Scattering Kernel

For $N = 2$, separating center-of-mass $X = \frac{x_1+x_2}{2}$ and dimensionless relative coordinate $u = (x_2 - x_1)/\ell > 0$ with dimensionless relative momentum $\kappa = \frac{\ell(\lambda_1 - \lambda_2)}{2\hbar}$ yields the relative Schrödinger equation
$$
\left[-\frac{d^2}{du^2} + \frac{\nu(\nu - 1)}{\sinh^2 u}\right]\psi_\kappa(u) = \kappa^2 \psi_\kappa(u), \qquad \psi_\kappa(u) \sim u^\nu \text{ as } u \to 0^+.
\tag{3.1}
$$
Its exact physical solution is the conical (Mehler) associated Legendre function $\varphi_\kappa(u) = \sqrt{\sinh u}\, P^{\frac{1}{2}-\nu}_{i\kappa - \frac{1}{2}}(\cosh u)$ (equivalently the $N=2$ Hallnäs–Ruijsenaars integral [arXiv:1305.4759], Eq. (465)), whose $u \to +\infty$ asymptotics is
$$
\varphi_\kappa(u) \xrightarrow{u\to\infty} \frac{1}{\sqrt{2\pi}}\left[\frac{\Gamma(i\kappa)}{\Gamma(\nu + i\kappa)} e^{i\kappa u} + \frac{\Gamma(-i\kappa)}{\Gamma(\nu - i\kappa)} e^{-i\kappa u}\right].
\tag{3.2}
$$
Thus the exact two-body $S$-matrix for identical bosons is $S(\kappa) = -e^{i\Phi(\kappa)}$ with scattering phase shift
$$
e^{i\Phi(\kappa)} = \frac{\Gamma(\nu - i\kappa)\,\Gamma(1 + i\kappa)}{\Gamma(\nu + i\kappa)\,\Gamma(1 - i\kappa)}
\qquad \left(\text{for integer } \nu \ge 2:\ e^{i\Phi(\kappa)} = \prod_{n=1}^{\nu-1}\frac{n - i\kappa}{n + i\kappa}\right).
\tag{3.3}
$$
Differentiating with respect to the rapidity difference $\Delta\lambda = \lambda_1 - \lambda_2 = \frac{2\hbar}{\ell}\kappa$ gives the **exact quantum two-body spatial scattering shift**:
$$
\Delta x_q(\Delta\lambda) := -\hbar\frac{d\Phi}{d(\Delta\lambda)} = -\frac{\ell}{2}\Phi'(\kappa)
= \ell\,\operatorname{Re}\!\left[\psi\!\left(\nu + i\frac{\ell\Delta\lambda}{2\hbar}\right) - \psi\!\left(1 + i\frac{\ell\Delta\lambda}{2\hbar}\right)\right]
= \ell \sum_{n=0}^{\infty}\left(\frac{n + 1}{(n+1)^2 + \kappa^2} - \frac{n + \nu}{(n+\nu)^2 + \kappa^2}\right) > 0.
\tag{3.4}
$$
Key exact properties of $\Delta x_q$:
1. **Strict positive-definiteness (for all $\nu > 1$)**: Taking the Fourier transform in $\kappa$ term-by-term yields
   $$
   \int_{-\infty}^{\infty} e^{-i s \kappa}\,\frac{\Delta x_q\!\left(\frac{2\hbar}{\ell}\kappa\right)}{\ell}\,d\kappa
   = \pi \sum_{n=0}^{\infty}\left(e^{-(n+1)|s|} - e^{-(n+\nu)|s|}\right)
   = \pi\,\frac{e^{-|s|} - e^{-\nu|s|}}{1 - e^{-|s|}} > 0 \qquad \forall s \in \mathbb{R},\ \forall \nu > 1.
   \tag{3.5}
   $$
2. **Rational Calogero limit ($\ell \to \infty$ at fixed $\nu > 1$)**: Integrating (3.4) over $\Delta\lambda \in \mathbb{R}$ gives the exact sum rule $\int_{-\infty}^\infty \Delta x_q(\Delta\lambda)\,d(\Delta\lambda) = 2\pi\hbar(\nu - 1)$. As $\ell \to \infty$ with $\nu$ fixed, $\Delta x_q(\Delta\lambda) \to 2\pi\hbar(\nu - 1)\delta(\Delta\lambda)$, so the velocity-dressing integrand $\delta(\lambda - \mu)(v_{\mathrm{eff}}(\lambda) - v_{\mathrm{eff}}(\mu))$ vanishes identically, reducing (1.2) to bare transport $v_{\mathrm{eff}}(\lambda) = \lambda/m$.
3. **Semiclassical limit ($\hbar \to 0$ at fixed $m, g, \ell, \Delta\lambda$)**: With $\nu = \frac{\sqrt{mg}\ell}{\hbar} + \frac{1}{2} + O(\hbar)$ and $\kappa = \frac{\ell\Delta\lambda}{2\hbar} \to \infty$, Stirling's expansion $\psi(z) = \ln z - \frac{1}{2z} + O(z^{-2})$ yields
   $$
   \Delta x_q(\Delta\lambda) = \frac{\ell}{2}\ln\!\left(1 + \frac{4 m g}{(\Delta\lambda)^2}\right) + O\!\left(\frac{\hbar^2}{\ell(\Delta\lambda)^2}\right) = \Delta x_{\mathrm{cl}}(\Delta\lambda) + O(\hbar^2),
   \tag{3.6}
   $$
   matching the exact classical hyperbolic Calogero scattering shift of Spohn [arXiv:2301.08504], Eq. (11.61) (where $m=1$, $g=1/4$, $\ell=2$, giving $\Delta x_{\mathrm{cl}}(w) = \ln(1 + w^{-2})$). Its Fourier transform $\int e^{-ikw}\Delta x_{\mathrm{cl}}(w)\,dw = \frac{\pi\ell}{|k|}(1 - e^{-2\sqrt{mg}|k|}) > 0$ is likewise strictly positive definite.

---

## 4. Exact Quantum Bispectral Generating Function & Midline Positivity (Theorem 1)

### 4.1. Unitary Heckman–Opdam / Hallnäs–Ruijsenaars Transform and Rational RS Duality

By the Heckman–Opdam Plancherel theory for root system $A_{N-1}$ (see Hallnäs–Ruijsenaars [arXiv:1305.4759] and references therein), the symmetric joint eigenfunctions $\Psi_{\mathrm{unit}}(\mathbf{x}; \boldsymbol{\lambda})$ of $\hat{H}_1, \dots, \hat{H}_N$ normalized by the Harish-Chandra $c$-function $c(\boldsymbol{\lambda}) = \prod_{1 \le j < k \le N}\frac{\Gamma(i\kappa_{jk})}{\Gamma(\nu + i\kappa_{jk})}$ (with $\kappa_{jk} = \frac{\ell(\lambda_j - \lambda_k)}{2\hbar}$) define a unitary isomorphism
$$
\hat{\Omega}: L^2_{\mathrm{anti}}(\mathbb{R}^N, d^N\lambda) \xrightarrow{\;\sim\;} L^2_{\mathrm{sym}}(\mathbb{R}^N, d^N x), \qquad
(\hat{\Omega}\hat{\psi})(\mathbf{x}) = \frac{1}{\sqrt{N!}}\int_{\mathbb{R}^N} d^N\lambda\, \Psi_{\mathrm{unit}}(\mathbf{x}; \boldsymbol{\lambda})\,\hat{\psi}(\boldsymbol{\lambda}),
\tag{4.1}
$$
satisfying $\hat{\Omega}^\dagger \hat{Q}_n \hat{\Omega} = \sum_{j=1}^N \lambda_j^n$ and $\hat{\Omega}^\dagger e^{-\frac{i t}{\hbar}\hat{H}} \hat{\Omega} = \exp\!\left(-\frac{i t}{2m\hbar}\sum_{j=1}^N \lambda_j^2\right)$.

Under $\hat{\Omega}$, the elementary symmetric multiplication operators $\hat{e}_k(e^{2\hat{\mathbf{x}}/\ell}) = \sum_{|I|=k}\prod_{j\in I} e^{2\hat{x}_j/\ell}$ map **exactly** to the commuting self-adjoint quantum rational Ruijsenaars–Schneider (RS) analytic difference operators $S_k^{\mathrm{RS}}$ acting in rapidity space $\boldsymbol{\lambda}$:
$$
\hat{e}_k\!\left(e^{\frac{2\hat{x}_1}{\ell}}, \dots, e^{\frac{2\hat{x}_N}{\ell}}\right)\Psi_{\mathrm{unit}}(\mathbf{x}; \boldsymbol{\lambda})
= \sum_{\substack{I \subset \{1,\dots,N\} \\ |I| = k}} \left[\prod_{\substack{j \in I \\ m \notin I}} \left(1 + \frac{\nu(\nu - 1)}{\kappa_{jm}(\kappa_{jm} - i)}\right)^{1/2}\right] \Psi_{\mathrm{unit}}\!\left(\mathbf{x};\, \boldsymbol{\lambda} - \frac{2i\hbar}{\ell}\mathbf{e}_I\right),
\tag{4.2}
$$
where $\mathbf{e}_I = \sum_{j \in I}\mathbf{e}_j$. For $N = 2$, (4.2) reduces directly to the three-term associated Legendre recurrence $(2\alpha+1)\cosh(u)P^\mu_\alpha = (\alpha-\mu+1)P^\mu_{\alpha+1} + (\alpha+\mu)P^\mu_{\alpha-1}$ with $\alpha = i\kappa - \frac{1}{2}$, $\mu = \frac{1}{2} - \nu$, conjugated by $|c_2(\kappa)|^{-1} = \left|\frac{\Gamma(\nu+i\kappa)}{\Gamma(i\kappa)}\right|$. For general $N$, (4.2) is the exact bispectral duality of the $A_{N-1}$ hyperbolic Calogero–Moser / rational Ruijsenaars–Schneider pair (verified directly on the Hallnäs–Ruijsenaars $N=2$ and $N=3$ integral eigenfunctions to $10^{-15}$ and $8\times 10^{-12}$ in Section 7).

### 4.2. Theorem 1: Exact Midline Positivity Identity and Two-Sided Quantum Sandwich

Define the $\hat{Q}[F]$-conjugated positive-definite Heisenberg-picture generating operators (with $\hat{x}_j(t) = e^{+\frac{it}{\hbar}\hat{H}}\hat{x}_j e^{-\frac{it}{\hbar}\hat{H}}$, so $\langle \Psi(0) | \hat{\mathcal{E}}_{F, \tau}(x, t) | \Psi(0) \rangle = \langle \Psi(t) | \hat{\mathcal{E}}_{F, \tau}(x, 0) | \Psi(t) \rangle$ since $[\hat{H}, \hat{Q}[F]] = 0$)
$$
\hat{\mathcal{E}}_{F, \tau}(x, t) := e^{+\frac{i\tau}{\hbar}\hat{Q}[F]} \prod_{j=1}^N \left(1 + e^{\frac{2}{\ell}(\hat{x}_j(t) - x)}\right) e^{-\frac{i\tau}{\hbar}\hat{Q}[F]}, \qquad
\hat{\tilde{\mathcal{E}}}_{F, \tau}(x, t) := e^{+\frac{i\tau}{\hbar}\hat{Q}[F]} \prod_{j=1}^N \left(1 + e^{-\frac{2}{\ell}(\hat{x}_j(t) - x)}\right) e^{-\frac{i\tau}{\hbar}\hat{Q}[F]}.
\tag{4.3}
$$

**Theorem 1 (Exact Quantum Midline Positivity & Two-Sided Sandwich).**
*Let $|\Psi(0)\rangle = \hat{\Omega}\hat{\psi}_0 \in L^2_{\mathrm{sym}}(\mathbb{R}^N)$ with $\|\hat{\psi}_0\|_{L^2(\mathbb{R}^N)} = 1$, where $\hat{\psi}_0 \in L^2_{\mathrm{anti}}(\mathbb{R}^N)$ extends holomorphically to the polystrip $\{|\operatorname{Im}\lambda_j| \le \frac{\hbar}{\ell}\}$ with rapid decay at $|\operatorname{Re}\lambda_j| \to \infty$ (e.g., antisymmetrized Gaussian wavepackets). Let $F(\lambda)$ be real-analytic on $\{|\operatorname{Im}\lambda| \le \frac{\hbar}{\ell}\}$ with $F'(\lambda) = f(\lambda)$ and at most quadratic growth at infinity. Then for all $N \ge 1$, $\hbar > 0$, $\nu > 1$, and all $x, t, \tau \in \mathbb{R}$:*

1. *(Exact Midline Positive-Term Representation)*
   $$
   \langle \Psi(0) | \hat{\mathcal{E}}_{F, \tau}(x, t) | \Psi(0) \rangle
   = \sum_{I \subset \{1,\dots,N\}} \int_{\mathbb{R}^N} d^N\lambda\, \left|\hat{\psi}_0\!\left(\boldsymbol{\lambda} + \frac{i\hbar}{\ell}\mathbf{e}_I\right)\right|^2 \exp\!\left(\frac{2}{\ell}\sum_{j \in I}\Big(\frac{\lambda_j}{m}t - x + \tau\,\tilde{f}_\hbar(\lambda_j)\Big)\right) \prod_{\substack{j \in I \\ m \notin I}} K_\hbar(\lambda_j - \lambda_m),
   \tag{4.4}
   $$
   *where*
   $$
   K_\hbar(\Delta\lambda) := \sqrt{1 + \frac{\nu(\nu-1)}{\kappa^2 + \frac{1}{4}}} = \sqrt{1 + \frac{4 m g}{(\Delta\lambda)^2 + \frac{\hbar^2}{\ell^2}}}, \qquad
   \tilde{f}_\hbar(\lambda) := \frac{\ell}{\hbar}\operatorname{Im}F\!\left(\lambda + \frac{i\hbar}{\ell}\right),
   \tag{4.5}
   $$
   *and analogously for $\hat{\tilde{\mathcal{E}}}_{F, \tau}(x, t)$ upon replacing $(\mathbf{e}_I, x, t, \tau) \mapsto (-\mathbf{e}_I, -x, -t, -\tau)$.*

2. *(Exact Two-Sided Operator Jensen Sandwich)* *The quenched cumulative generator $\hat{\mathcal{F}}_{F, \tau}(x, t) := \frac{\ell}{2}\ln\hat{\mathcal{E}}_{F, \tau}(x, t)$ satisfies*
   $$
   \langle \Psi(0) | \hat{X}_{\mathrm{CM}}(0) + \frac{\hat{P}}{m}t - N x + \tau\hat{Q}[f] | \Psi(0) \rangle - \frac{\ell}{2}\ln\langle \Psi(0) | \hat{\tilde{\mathcal{E}}}_{F,\tau}(x,t) | \Psi(0) \rangle
   \;\le\; \langle \Psi(0) | \hat{\mathcal{F}}_{F,\tau}(x,t) | \Psi(0) \rangle
   \;\le\; \frac{\ell}{2}\ln\langle \Psi(0) | \hat{\mathcal{E}}_{F,\tau}(x,t) | \Psi(0) \rangle.
   \tag{4.6}
   $$

*Proof.*
For Part 1, write $|\Psi_\tau(t)\rangle := e^{-\frac{i\tau}{\hbar}\hat{Q}[F]} e^{-\frac{i t}{\hbar}\hat{H}}|\Psi(0)\rangle = \hat{\Omega}\hat{\psi}_{t,\tau}$ where $\hat{\psi}_{t,\tau}(\boldsymbol{\lambda}) = \exp\!\left(-\frac{i}{\hbar}\sum_{j=1}^N \big(\frac{\lambda_j^2}{2m}t + \tau F(\lambda_j)\big)\right)\hat{\psi}_0(\boldsymbol{\lambda})$. Expanding $\prod_{j=1}^N (1 + e^{2(\hat{x}_j - x)/\ell}) = \sum_{k=0}^N e^{-2kx/\ell} \hat{e}_k(e^{2\hat{\mathbf{x}}/\ell})$ and applying the unitary duality (4.2) (taking the adjoint shift $\boldsymbol{\lambda} \mapsto \boldsymbol{\lambda} + \frac{2i\hbar}{\ell}\mathbf{e}_I$ onto $\hat{\psi}_{t,\tau}$) gives
$$
\langle \Psi_\tau(t) | \hat{\mathcal{E}}(x, 0) | \Psi_\tau(t) \rangle
= \sum_{I \subset \{1,\dots,N\}} e^{-\frac{2|I|}{\ell}x} \int_{\mathbb{R}^N} d^N\lambda\, \overline{\hat{\psi}_{t,\tau}(\boldsymbol{\lambda})}\, \left[\prod_{\substack{j \in I \\ m \notin I}}\left(1 + \frac{\nu(\nu-1)}{\kappa_{jm}(\kappa_{jm} + i)}\right)^{1/2}\right] \hat{\psi}_{t,\tau}\!\left(\boldsymbol{\lambda} + \frac{2i\hbar}{\ell}\mathbf{e}_I\right).
$$
Inspect the meromorphic factor $1 + \frac{\nu(\nu-1)}{\kappa(\kappa+i)} = \frac{(\kappa + i\nu)(\kappa - i(\nu-1))}{\kappa(\kappa+i)}$ in the horizontal strip $-1 \le \operatorname{Im}\kappa \le 0$ (or equivalently shifting $\lambda_j \mapsto \lambda_j - \frac{i\hbar}{\ell}$ for $j \in I$, which maps $\kappa_{jm} \mapsto \kappa_{jm} - \frac{i}{2}$):
- Its zeros lie at $\kappa = -i\nu$ and $\kappa = +i(\nu - 1)$, both strictly outside the closed strip $-1 \le \operatorname{Im}\kappa \le 0$ since $\nu > 1$.
- Its poles lie exclusively on the boundaries $\kappa = 0$ and $\kappa = -i$.
- At $\kappa_{jm} = 0$, antisymmetry of $\hat{\psi}_{t,\tau}$ implies $\overline{\hat{\psi}_{t,\tau}(\bar{\boldsymbol{\lambda}})} = O(\kappa_{jm})$, cancelling the boundary $\kappa_{jm}^{-1/2}$ singularity; at $\kappa_{jm} = -i$, $\hat{\psi}_{t,\tau}(\boldsymbol{\lambda} + \frac{2i\hbar}{\ell}\mathbf{e}_I) = O(\kappa_{jm} + i)$, cancelling $(\kappa_{jm} + i)^{-1/2}$.

Thus the integrand is holomorphic on the open polystrip $\{-1 < \operatorname{Im}\kappa_{jm} < 0\}$ and continuous up to its boundary. By Cauchy's integral theorem, shifting $\lambda_j \mapsto \lambda_j - \frac{i\hbar}{\ell}$ for all $j \in I$ moves the integration contour to the midline $\operatorname{Im}\kappa_{jm} = -\frac{1}{2}$, where:
- $\overline{\hat{\psi}_{t,\tau}(\boldsymbol{\lambda} - \frac{i\hbar}{\ell}\mathbf{e}_I)}\,\hat{\psi}_{t,\tau}(\boldsymbol{\lambda} + \frac{i\hbar}{\ell}\mathbf{e}_I) = \big|\hat{\psi}_{t,\tau}(\boldsymbol{\lambda} + \frac{i\hbar}{\ell}\mathbf{e}_I)\big|^2$ (since $\overline{h(\bar{z})}$ evaluated at $z = \lambda - i\alpha$ equals $\overline{h(\lambda + i\alpha)}$);
- $\left|\exp\!\left(-\frac{it}{2m\hbar}(\lambda_j + \frac{i\hbar}{\ell})^2 - \frac{i\tau}{\hbar}F(\lambda_j + \frac{i\hbar}{\ell})\right)\right|^2 = \exp\!\left(\frac{2\lambda_j t}{m\ell} + \frac{2\tau}{\hbar}\operatorname{Im}F(\lambda_j + \frac{i\hbar}{\ell})\right)$;
- $\left(1 + \frac{\nu(\nu-1)}{(\kappa_{jm} - \frac{i}{2})(\kappa_{jm} + \frac{i}{2})}\right)^{1/2} = \sqrt{1 + \frac{\nu(\nu-1)}{\kappa_{jm}^2 + 1/4}} = K_\hbar(\lambda_j - \lambda_m) > 0$.

This proves (4.4)–(4.5).

For Part 2, note the elementary pointwise identity $\frac{\ell}{2}\ln(1 + e^{2(x_j - x)/\ell}) - \frac{\ell}{2}\ln(1 + e^{-2(x_j - x)/\ell}) \equiv x_j - x$. Summing over $j = 1, \dots, N$ and conjugating by the unitary $e^{+\frac{i\tau}{\hbar}\hat{Q}[F]}$ yields the exact operator identity
$$
\hat{\mathcal{F}}_{F,\tau}(x, t) - \hat{\tilde{\mathcal{F}}}_{F,\tau}(x, t)
= e^{+\frac{i\tau}{\hbar}\hat{Q}[F]}\big(\hat{X}_{\mathrm{CM}}(t) - N x\big) e^{-\frac{i\tau}{\hbar}\hat{Q}[F]}
= \hat{X}_{\mathrm{CM}}(t) - N x + \tau\,\hat{Q}[f],
\tag{4.7}
$$
where the final equality is exact because $[\hat{Q}[F], \hat{X}_{\mathrm{CM}}(t)] = -i\hbar\hat{Q}[f]$ commutes with $\hat{Q}[F]$ (so the Baker–Campbell–Hausdorff series terminates at first order!), and $\hat{X}_{\mathrm{CM}}(t) = \hat{X}_{\mathrm{CM}}(0) + \frac{\hat{P}}{m}t$ by translation invariance. Since $\hat{\mathcal{E}}_{F,\tau}$ and $\hat{\tilde{\mathcal{E}}}_{F,\tau}$ are positive self-adjoint operators and $\ln$ is concave on $(0, \infty)$, operator Jensen's inequality gives $\langle\frac{\ell}{2}\ln\hat{\mathcal{E}}_{F,\tau}\rangle \le \frac{\ell}{2}\ln\langle\hat{\mathcal{E}}_{F,\tau}\rangle$ and $\langle\frac{\ell}{2}\ln\hat{\tilde{\mathcal{E}}}_{F,\tau}\rangle \le \frac{\ell}{2}\ln\langle\hat{\tilde{\mathcal{E}}}_{F,\tau}\rangle$. Combining the latter with (4.7) yields (4.6). $\square$

---

## 5. Rigorous Closure of Velocity-Dressed GHD in the Joint Semiclassical–Euler Scaling Regime (Theorem 2)

### 5.1. Admissible Macroscopically Concentrating Quantum Initial States

Fix physical parameters $m, g, \ell > 0$ and a macroscopic particle density $\bar{n} > 0$ (arbitrary packing $\bar{n}\ell = O(1)$). Let $\mu_0(\bar{y}, \lambda) \ge 0$ be a smooth compactly supported macroscopic initial scattering phase-space density on $\mathbb{R}^2$ with $\iint \mu_0(\bar{y}, \lambda)\,d\bar{y}\,d\lambda = \bar{n}$ and compact support in $[-\bar{R}, \bar{R}] \times [-P, P]$.

Consider the **joint semiclassical–Euler scaling regime**:
$$
x = L\bar{x},\quad t = L\bar{t},\quad \tau = L\bar{\tau},\quad N = \lfloor \bar{n} L \rfloor,\quad L \to \infty,\quad \hbar = \hbar(L) \to 0 \quad \text{with} \quad \hbar L \ln(1/\hbar) \to 0
\tag{5.1}
$$
(equivalently, at fixed physical $\hbar, m > 0$, this is the non-degenerate high-energy Euler scaling where the typical rapidity scale $p_0$ and coupling scale satisfy $\frac{p_0 \ell}{\hbar} \gg \frac{L}{\ell}\ln\frac{L}{\ell}$ with $\frac{\sqrt{mg}}{p_0} = O(1)$ and $\bar{n}\ell = O(1)$).

For each $L$, let $\{(Y_a^0, \lambda_a^0)\}_{a=1}^N = \{(L\bar{y}_a, \lambda_a^0)\}_{a=1}^N \subset [-L\bar{R}, L\bar{R}] \times [-P, P]$ be any configuration whose empirical measure $\mu_0^{(L)} := \frac{1}{L}\sum_{a=1}^N \delta(\bar{y} - \bar{y}_a)\delta(\lambda - \lambda_a^0)$ converges weakly to $\mu_0(\bar{y}, \lambda)$ as $L \to \infty$ and satisfies the minimal rapidity spacing bound $|\lambda_a^0 - \lambda_b^0| \ge \frac{c_1}{L}$ for all $a \neq b$ (with $c_1 > 0$ fixed, automatically achievable since $N = \bar{n} L$ distinct points fit in $[-P, P]$ with spacing $2P/N \sim 1/L$). Construct the $N$-particle antisymmetrized coherent scattering state $|\Psi^{(L)}(0)\rangle := \hat{\Omega}\hat{\psi}_0^{(L)} \in L^2_{\mathrm{sym}}(\mathbb{R}^N)$ from the normalized Slater determinant
$$
\hat{\psi}_0^{(L)}(\boldsymbol{\lambda}) := \frac{1}{\sqrt{Z_N N!}}\det_{1 \le a, b \le N}\big[\phi_a(\lambda_b)\big], \qquad
\phi_a(\lambda) := (2\pi\sigma_\lambda^2)^{-1/4}\exp\!\left(-\frac{(\lambda - \lambda_a^0)^2}{4\sigma_\lambda^2} - \frac{i}{\hbar}\lambda Y_a^0\right),
\tag{5.2}
$$
with wavepacket widths
$$
\sigma_Y := (\ell \hbar)^{1/2} L, \qquad \sigma_\lambda := \frac{\hbar}{2\sigma_Y} = \frac{\hbar^{1/2}}{2\ell^{1/2} L}.
\tag{5.3}
$$
(The same result holds for any convex mixture $\hat{\rho}_0^{(L)}$ over such states whose empirical measures $\mu_0^{(L)}$ concentrate in probability around the same deterministic $\mu_0(\bar{y}, \lambda)$.)

### 5.2. Proof of Theorem 2 (Exact Variational Collapse & Closed GHD PDE)

**Theorem 2 (Rigorous Derivation and Closure of Velocity-Dressed GHD).**
*In the scaling regime (5.1) for the states (5.2)–(5.3) and any smooth real-analytic test function $f(\lambda)$ ($F' = f$) whose derivative $f'$ is bounded on a strip $\{|\operatorname{Im}\lambda| \le \delta\}$ ($\delta > 0$, covering polynomials $f(\lambda) = 1, \lambda$ and all bounded analytic observables), define the rescaled quenched cumulative generating functional*
$$
G_L(\bar{x}, \bar{t}; \bar{\tau}) := \frac{1}{L^2}\langle \Psi^{(L)}(0) | \hat{\mathcal{F}}_{F, L\bar{\tau}}(L\bar{x}, L\bar{t}) | \Psi^{(L)}(0) \rangle.
\tag{5.4}
$$
*Then:*
1. *(Variational Collapse)* *Uniformly on compact subsets of $(\bar{x}, \bar{t}, \bar{\tau}) \in \mathbb{R}^3$,*
   $$
   \lim_{L \to \infty} G_L(\bar{x}, \bar{t}; \bar{\tau}) = \Psi_{\bar{\tau}}(\bar{x}, \bar{t}),
   \tag{5.5}
   $$
   *where $\Psi_{\bar{\tau}}(\bar{x}, \bar{t})$ is the unique supremum of the strictly concave variational functional (1.7) with classical two-body scattering kernel $\Delta x_{\mathrm{cl}}(\lambda - \mu) = \frac{\ell}{2}\ln\!\left(1 + \frac{4mg}{(\lambda - \mu)^2}\right)$.*
2. *(Emergence of the Height-Field Fixed-Point Equation & Closed GHD PDE)* *The unique global maximizer $\chi_*(\bar{y}, \lambda; \bar{x}, \bar{t})$ of (1.7) at $\bar{\tau} = 0$ is the sharp indicator*
   $$
   \chi_*(\bar{y}, \lambda; \bar{x}, \bar{t}) = \mathbf{1}\!\left\{\bar{y} + \frac{\lambda}{m}\bar{t} - \bar{x} + \int_{-\infty}^{\infty} d\mu\, N(\bar{x}, \bar{t}, \mu)\,\Delta x_{\mathrm{cl}}(\lambda - \mu) > 0\right\},
   \tag{5.6}
   $$
   *where the macroscopic height field $N(\bar{x}, \bar{t}, \lambda) := \frac{1}{2}\int d\bar{y}\,(1 - 2\chi_*(\bar{y}, \lambda; \bar{x}, \bar{t}))\mu_0(\bar{y}, \lambda)$ satisfies the self-consistent GHD fixed-point equation*
   $$
   N(\bar{x}, \bar{t}, \lambda) = M_0\!\left(\bar{x} - \frac{\lambda}{m}\bar{t} - \int_{-\infty}^{\infty} d\mu\, N(\bar{x}, \bar{t}, \mu)\,\Delta x_{\mathrm{cl}}(\lambda - \mu),\, \lambda\right), \qquad
   M_0(y, \lambda) := \frac{1}{2}\int_{-\infty}^{\infty} d\bar{y}\,\operatorname{sgn}(y - \bar{y})\,\mu_0(\bar{y}, \lambda).
   \tag{5.7}
   $$
   *Consequently, $\rho(\bar{x}, \bar{t}, \lambda) := \partial_{\bar{x}} N(\bar{x}, \bar{t}, \lambda)$ satisfies the closed nonlinear velocity-dressed GHD transport equation (1.1)–(1.2) with $\Delta x = \Delta x_{\mathrm{cl}}$.*
3. *(Microscopic Convergence of $\hat{\rho}_{\mathrm{micro}}$)* *For every smooth $f$, the $\Delta\bar{\tau}$-regularized microscopic cumulative expectation value $\frac{G_L(\bar{x}, \bar{t}; \Delta\bar{\tau}) - G_L(\bar{x}, \bar{t}; -\Delta\bar{\tau})}{2\Delta\bar{\tau}}$ (with $\Delta\bar{\tau} \to 0$ slowly relative to the sandwich rate) converges to $\int_{\bar{x}}^{\infty} d\bar{x}'\int d\lambda\, f(\lambda)\rho(\bar{x}', \bar{t}, \lambda)$, and for $n = 0$ (particle density) and $n = 1$ (momentum density), convexity/semiconvexity of $G_L$ yields direct convergence of the instantaneous microscopic expectation values $\frac{1}{L}\int_{L\bar{x}}^\infty dx'\,\langle \hat{q}_n^{\mathrm{micro}}(x', L\bar{t})\rangle \to \int_{\bar{x}}^\infty d\bar{x}'\int d\lambda\,\lambda^n\rho(\bar{x}', \bar{t}, \lambda)$.*

*Proof.* We verify all five analytic steps with explicit quantitative bounds.

**Step 1 (Normalization and permutation expansion of the midline integral).**
For $a \neq b$, the single-particle overlap is $|\langle \phi_a | \phi_b \rangle| \le \exp\!\left(-\frac{(\lambda_a^0 - \lambda_b^0)^2}{8\sigma_\lambda^2}\right)$. With $|\lambda_a^0 - \lambda_b^0| \ge c_1 / L$ and $\sigma_\lambda = \frac{\hbar^{1/2}}{2\ell^{1/2} L}$:
$$
\frac{(\lambda_a^0 - \lambda_b^0)^2}{8\sigma_\lambda^2} \ge \frac{c_1^2 / L^2}{8 \cdot \frac{\hbar}{4\ell L^2}} = \frac{c_1^2 \ell}{2\hbar}.
\tag{5.8}
$$
Notably, the $L^2$ factors cancel identically. Hence the Gram matrix $G_{ab} = \langle \phi_a | \phi_b \rangle$ satisfies $Z_N = \det(G) = 1 + O(N e^{-c_1^2\ell/(2\hbar)}) \to 1$.

Now insert (5.2) into Theorem 1's exact midline identity (4.4). Expanding $|\det[\phi_a(\lambda_b + \frac{i\hbar}{\ell}\mathbf{1}_{b\in I})]|^2 = \frac{1}{Z_N N!}\sum_{\pi,\sigma \in S_N} (-1)^{\pi\sigma} \prod_b \overline{\phi_{\pi(b)}}\phi_{\sigma(b)}$ and changing integration variables $\boldsymbol{\lambda} \mapsto \pi(\boldsymbol{\lambda})$ (which permutes the subset sum $I \mapsto \pi^{-1}(I)$ bijectively) cancels the $1/N!$ and yields
$$
\langle \Psi^{(L)}(0) | \hat{\mathcal{E}}_{F, L\bar{\tau}}(L\bar{x}, L\bar{t}) | \Psi^{(L)}(0) \rangle
= \frac{1}{Z_N}\sum_{I \subset \{1,\dots,N\}} \sum_{\sigma \in S_N} (-1)^\sigma \mathcal{Z}_{I,\sigma},
\tag{5.9}
$$
where, setting $\beta_a := \frac{\hbar}{\ell}\mathbf{1}_{a\in I}$ and $A_L(\lambda) := \frac{\lambda}{m}L\bar{t} - L\bar{x} + L\bar{\tau}\tilde{f}_\hbar(\lambda)$,
$$
\mathcal{Z}_{I,\sigma} := \int_{\mathbb{R}^N} d^N\lambda \left[\prod_{a=1}^N \overline{\phi_a(\lambda_a + i\beta_a)}\,\phi_{\sigma(a)}(\lambda_a + i\beta_a)\right] e^{\frac{2}{\ell}\sum_{j\in I} A_L(\lambda_j)} \prod_{\substack{j \in I \\ m \notin I}} K_\hbar(\lambda_j - \lambda_m).
\tag{5.10}
$$

**Step 2 (Pointwise Gaussian evaluation & suppression of tails and $\sigma \neq \mathrm{id}$).**
Compute the pointwise modulus of the shifted wavepacket product:
$$
\left|\overline{\phi_a(\lambda_a + i\beta_a)}\,\phi_{\sigma(a)}(\lambda_a + i\beta_a)\right|
= \frac{1}{\sqrt{2\pi\sigma_\lambda^2}} \exp\!\left(-\frac{\big(\lambda_a - \bar{\lambda}_{a,\sigma}\big)^2}{2\sigma_\lambda^2} - \frac{(\lambda_a^0 - \lambda_{\sigma(a)}^0)^2}{8\sigma_\lambda^2} + \frac{\beta_a}{\hbar}(Y_a^0 + Y_{\sigma(a)}^0) + \frac{\beta_a^2}{2\sigma_\lambda^2}\right),
\tag{5.11}
$$
where $\bar{\lambda}_{a,\sigma} = \frac{1}{2}(\lambda_a^0 + \lambda_{\sigma(a)}^0)$. Because $\beta_a = \frac{\hbar}{\ell}\mathbf{1}_{a\in I}$ and $\sigma_\lambda = \frac{\hbar}{2\sigma_Y}$, the shift-induced variance term equals $\frac{\beta_a^2}{2\sigma_\lambda^2} = \frac{2\sigma_Y^2}{\ell^2}\mathbf{1}_{a\in I}$. With $\sigma_Y = (\ell \hbar)^{1/2} L$:
- **Initial spatial variance contribution** (summed over $|I| \le N = \bar{n} L$ and divided by $\frac{2L^2}{\ell}$):
  $$
  \frac{\ell}{2 L^2}\sum_{j \in I}\frac{\beta_j^2}{2\sigma_\lambda^2} = \frac{\ell}{2 L^2}|I|\frac{2\sigma_Y^2}{\ell^2} \le \bar{n}\,\frac{\sigma_Y^2}{\ell L} = \bar{n}\,\hbar L \longrightarrow 0.
  \tag{5.12}
  $$
- **Time-evolved dispersive contribution** from the Gaussian integral over $\exp\!\left(\frac{2}{\ell}A_L(\lambda_j)\right)$ (where $|A'_L(\lambda)| \le C_A L$):
  $$
  \frac{\ell}{2 L^2}\sum_{j \in I}\frac{2 C_A^2 L^2 \sigma_\lambda^2}{\ell^2} \le \bar{n}\,\frac{C_A^2 \hbar}{4\ell^2 L} \longrightarrow 0.
  \tag{5.13}
  $$
- **Control of the diagonal term $\sigma = \mathrm{id}$**: Define the good rapidity domain $\mathcal{G} := \{\boldsymbol{\lambda} \in \mathbb{R}^N : |\lambda_a - \lambda_a^0| \le \frac{c_1}{4L}\ \forall a\}$. On $\mathcal{G}$, for every pair $a \neq m$, $|\lambda_a - \lambda_m| \ge \frac{1}{2}|\lambda_a^0 - \lambda_m^0| \ge \frac{c_1}{2L}$. Because $\left|\frac{d}{dw}\ln K_\hbar(w)\right| \le \frac{1}{|w|}$ and the sorted rapidities satisfy $|\lambda_a^0 - \lambda_m^0| \ge \frac{|a - m| c_1}{L}$,
  $$
  \left|\sum_{j\in I}\sum_{m\notin I} \Big(\ln K_\hbar(\lambda_j - \lambda_m) - \ln K_\hbar(\lambda_j^0 - \lambda_m^0)\Big)\right|
  \le \sum_{a=1}^N |\lambda_a - \lambda_a^0| \cdot \frac{4 L}{c_1}(1 + \ln N).
  $$
  Integrating against the Gaussian of width $\sigma_\lambda = \frac{\hbar^{1/2}}{2\ell^{1/2} L}$ gives an error of at most $O(N \sigma_\lambda L \ln L) = O(L \hbar^{1/2}\ln L)$, which upon dividing by $\frac{2 L^2}{\ell}$ is $O(\frac{\hbar^{1/2}\ln L}{L}) \to 0$.
  For the complement $\mathcal{G}^c$, partition by the nonempty subset $B = \{a : |\lambda_a - \lambda_a^0| > \frac{c_1}{4L}\}$ of size $k = |B| \ge 1$. Each $a \in B$ enters at most $N$ factors of $K_\hbar \le \sqrt{1 + 4mg\ell^2/\hbar^2} \le C_K/\hbar$, contributing at most $(C_K/\hbar)^N = e^{N\ln(C_K/\hbar)}$, while paying a Gaussian tail penalty $\exp\!\left(-\frac{c_1^2}{32 L^2 \sigma_\lambda^2}\right) = \exp\!\left(-\frac{c_1^2 \ell}{8\hbar}\right)$. Since $\hbar L \ln(1/\hbar) \to 0$, $\frac{c_1^2 \ell}{8\hbar} \gg N\ln(C_K/\hbar) + C_0 L$, so the entire integral over $\mathcal{G}^c$ is exponentially suppressed by $O(N e^{-c_1^2\ell/(16\hbar)}) \to 0$ relative to the integral over $\mathcal{G}$.
  Finally, replacing $\ln K_\hbar(\lambda_j^0 - \lambda_m^0)$ by $\frac{1}{\ell}\Delta x_{\mathrm{cl}}(\lambda_j^0 - \lambda_m^0)$ incurs an error bounded (since $|\lambda_j^0 - \lambda_m^0| \ge c_1/L$) by
  $$
  0 \le \frac{1}{\ell}\Delta x_{\mathrm{cl}}(\Delta\lambda) - \ln K_\hbar(\Delta\lambda) \le \frac{\hbar^2/\ell^2}{2(\Delta\lambda)^2} \le \frac{\hbar^2 L^2}{2 c_1^2 \ell^2} \longrightarrow 0
  $$
  uniformly for all pairs $(j, m)$, and $\tilde{f}_\hbar(\lambda) = f(\lambda) + O(\hbar^2/\ell^2)$. Thus for every $I \subset \{1, \dots, N\}$,
  $$
  \frac{\ell}{2 L^2}\ln \mathcal{Z}_{I, \mathrm{id}} = \mathcal{J}_L(I; \bar{x}, \bar{t}, \bar{\tau}) + o_{L,\hbar}(1),
  \tag{5.14}
  $$
  uniformly in $I$, where
  $$
  \mathcal{J}_L(I; \bar{x}, \bar{t}, \bar{\tau}) := \frac{1}{L}\sum_{j \in I}\Big(\bar{y}_j + \frac{\lambda_j^0}{m}\bar{t} - \bar{x} + \bar{\tau} f(\lambda_j^0)\Big) + \frac{1}{2 L^2}\sum_{j \in I}\sum_{m \notin I}\Delta x_{\mathrm{cl}}(\lambda_j^0 - \lambda_m^0).
  \tag{5.15}
  $$

- **Suppression of ALL off-diagonal permutations $\sigma \neq \mathrm{id}$**:
  For any $\sigma \in S_N$ with $k = \#\{a : \sigma(a) \neq a\} \ge 2$ moved particles, each moved index $a$ pays the pointwise Gaussian factor $\exp\!\left(-\frac{(\lambda_a^0 - \lambda_{\sigma(a)}^0)^2}{8\sigma_\lambda^2}\right) \le \exp\!\left(-\frac{c_1^2\ell}{2\hbar}\right)$ from (5.8) and (5.11), while altering at most $N$ factors of $K_\hbar$ (gain $\le e^{N\ln(C_K/\hbar)}$) and shifting $Y_a^0, A_L(\lambda_a)$ by at most $e^{C_0 L}$. The $N - k$ fixed indices stay in their good intervals (with bad-index tails bounded identically). Because $\frac{c_1^2\ell}{2\hbar} \gg N\ln(C_K/\hbar) + C_0 L$ as $\hbar L \ln(1/\hbar) \to 0$, every moved particle incurs a net exponential factor $\le e^{-c_1^2\ell/(4\hbar)}$. Summing over all $k \ge 2$ and at most $N^k$ permutations moving $k$ elements gives
  $$
  \left|\sum_{\sigma \neq \mathrm{id}} (-1)^\sigma \mathcal{Z}_{I,\sigma}\right| \le \mathcal{Z}_{I, \mathrm{id}} \sum_{k=2}^N \left(N e^{-\frac{c_1^2\ell}{4\hbar}}\right)^k = O\!\left(N^2 e^{-\frac{c_1^2\ell}{2\hbar}}\right) \mathcal{Z}_{I, \mathrm{id}} \longrightarrow 0
  \tag{5.16}
  $$
  uniformly in $I \subset \{1, \dots, N\}$!

**Step 3 (Exact sandwich collapse to the strictly concave variational problem).**
Since $\sum_{\sigma \in S_N} (-1)^\sigma \mathcal{Z}_{I, \sigma} = (1 + o(1))\mathcal{Z}_{I, \mathrm{id}} > 0$ for every $I$ and there are $2^N = e^{\bar{n} L \ln 2}$ subsets $I \subset \{1, \dots, N\}$,
$$
\max_I \mathcal{J}_L(I) + o(1) \;\le\; \frac{\ell}{2 L^2}\ln\langle \Psi^{(L)}(0) | \hat{\mathcal{E}}_{F, L\bar{\tau}}(L\bar{x}, L\bar{t}) | \Psi^{(L)}(0) \rangle \;\le\; \max_I \mathcal{J}_L(I) + \frac{\ell\bar{n}\ln 2}{2 L} + o(1).
\tag{5.17}
$$
Since $\mu_0^{(L)} \Rightarrow \mu_0$ weakly and $\Delta x_{\mathrm{cl}}(\Delta\lambda)$ is integrable near $\Delta\lambda = 0$ (with $\int_{-h}^h \Delta x_{\mathrm{cl}}(w)\,dw = O(h\ln(1/h))$), $\max_{I} \mathcal{J}_L(I; \bar{x}, \bar{t}, \bar{\tau}) \to \Psi_{\bar{\tau}}(\bar{x}, \bar{t})$ given by (1.7).

Applying the identical argument to $\hat{\tilde{\mathcal{E}}}_{F, L\bar{\tau}}$ yields
$$
\lim_{L\to\infty} \frac{\ell}{2 L^2}\ln\langle \Psi^{(L)}(0) | \hat{\tilde{\mathcal{E}}}_{F, L\bar{\tau}}(L\bar{x}, L\bar{t}) | \Psi^{(L)}(0) \rangle
= \sup_{0 \le \tilde{\chi} \le 1}\left[\iint \tilde{\chi}\Big(\bar{x} - \bar{y} - \frac{\lambda}{m}\bar{t} - \bar{\tau} f(\lambda)\Big)\mu_0 + \frac{1}{2}\iiiint \tilde{\chi}(1 - \tilde{\chi}')\Delta x_{\mathrm{cl}}\,\mu_0\,\mu_0'\right].
$$
Substituting $\tilde{\chi} = 1 - \chi$ and using symmetry $\Delta x_{\mathrm{cl}}(\lambda - \lambda') = \Delta x_{\mathrm{cl}}(\lambda' - \lambda)$ shows that this limit equals
$$
\iint \Big(\bar{x} - \bar{y} - \frac{\lambda}{m}\bar{t} - \bar{\tau} f(\lambda)\Big)\mu_0(\bar{y}, \lambda)\,d\bar{y}\,d\lambda + \Psi_{\bar{\tau}}(\bar{x}, \bar{t}).
$$
Meanwhile, $\lim_{L\to\infty} \frac{1}{L^2}\langle \hat{X}_{\mathrm{CM}}(0) + \frac{\hat{P}}{m}L\bar{t} - N L\bar{x} + L\bar{\tau}\hat{Q}[f] \rangle = \iint (\bar{y} + \frac{\lambda}{m}\bar{t} - \bar{x} + \bar{\tau} f(\lambda))\mu_0(\bar{y}, \lambda)\,d\bar{y}\,d\lambda$. Therefore, the lower and upper bounds in Theorem 1's exact two-sided quantum sandwich (4.6) converge to the **exact same limit** $\Psi_{\bar{\tau}}(\bar{x}, \bar{t})$, proving (5.5)!

**Step 4 (Strict concavity, unique KKT fixed-point equation, and closed GHD PDE).**
Writing the quadratic interaction term in (1.7) as
$$
\frac{1}{2}\iiiint \chi(1 - \chi')\,\Delta x_{\mathrm{cl}}(\lambda - \lambda')\,\mu_0\,\mu_0'
= \text{linear}(\chi) - \frac{1}{2}\iint d\lambda\,d\lambda'\,\Big(\int d\bar{y}\,\chi\mu_0\Big)\,\Delta x_{\mathrm{cl}}(\lambda - \lambda')\,\Big(\int d\bar{y}'\,\chi'\mu_0'\Big)
$$
and invoking the strict positive-definiteness $\widehat{\Delta x}_{\mathrm{cl}}(k) = \frac{\pi\ell}{|k|}(1 - e^{-2\sqrt{mg}|k|}) > 0$ shows that the functional in (1.7) is **strictly concave** in the marginal $N_{\mathrm{right}}(\lambda) := \int d\bar{y}\,\chi(\bar{y}, \lambda)\mu_0(\bar{y}, \lambda)$ and linear in $\chi$ at fixed $N_{\mathrm{right}}$. Hence it admits a **unique** global maximizer $\chi_*(\bar{y}, \lambda; \bar{x}, \bar{t}, \bar{\tau}) \in \{0, 1\}$ (a.e.), determined uniquely by the first-order KKT condition
$$
\frac{\delta}{\delta \chi(\bar{y}, \lambda)} = \bar{y} + \frac{\lambda}{m}\bar{t} - \bar{x} + \bar{\tau} f(\lambda) + \frac{1}{2}\iint \big(1 - 2\chi_*(\bar{y}', \lambda')\big)\Delta x_{\mathrm{cl}}(\lambda - \lambda')\,\mu_0(\bar{y}', \lambda')\,d\bar{y}'\,d\lambda' \gtrless 0.
$$
Setting $\bar{\tau} = 0$ and $N(\bar{x}, \bar{t}, \lambda) := \frac{1}{2}\int d\bar{y}\,(1 - 2\chi_*(\bar{y}, \lambda; \bar{x}, \bar{t}))\mu_0(\bar{y}, \lambda)$ immediately gives (5.6) and the height-field fixed-point equation (5.7).

Now differentiate (5.7) with respect to $\bar{x}$ and $\bar{t}$. Because $M'_0(\theta_*(\lambda), \lambda) = \mu_0(\theta_*(\lambda), \lambda) \ge 0$ and $\Delta x_{\mathrm{cl}}$ is strictly positive-definite ($\widehat{\Delta x}_{\mathrm{cl}}(k) > 0$), the Fréchet derivative $I + M'_0 \Delta x_{\mathrm{cl}}$ of the fixed-point map is conjugate on $L^2(\mathbb{R})$ to the self-adjoint operator $I + \sqrt{M'_0}\,\Delta x_{\mathrm{cl}}\,\sqrt{M'_0} \succeq I$, hence unconditionally boundedly invertible at every finite density $\bar{n}\ell = O(1)$; thus $N(\bar{x}, \bar{t}, \lambda)$ is smooth in $(\bar{x}, \bar{t})$ by the implicit function theorem. Moreover, $\rho := \partial_{\bar{x}} N \ge 0$ unconditionally because the classical Lax-matrix observable (6.2) (whose Cauchy determinant generating functional (6.1) shares the exact same limit $\Psi_{\bar{\tau}}$) is non-negative for every $f \ge 0$ by Hermiticity of $L(t)$. Putting $J := -\partial_{\bar{t}} N$ (so $\partial_{\bar{t}}\rho + \partial_{\bar{x}} J = 0$ automatically by equality of mixed partials) gives
$$
\rho(\bar{x}, \bar{t}, \lambda) = M'_0(\theta_*(\lambda), \lambda)\left[1 - \int_{-\infty}^{\infty} d\mu\,\Delta x_{\mathrm{cl}}(\lambda - \mu)\,\rho(\bar{x}, \bar{t}, \mu)\right],
$$
$$
-J(\bar{x}, \bar{t}, \lambda) = M'_0(\theta_*(\lambda), \lambda)\left[-\frac{\lambda}{m} + \int_{-\infty}^{\infty} d\mu\,\Delta x_{\mathrm{cl}}(\lambda - \mu)\,J(\bar{x}, \bar{t}, \mu)\right],
$$
where $\theta_*(\lambda) = \bar{x} - \frac{\lambda}{m}\bar{t} - \int N\Delta x_{\mathrm{cl}}$. Dividing the two equations on the support of $\rho$ and setting $v_{\mathrm{eff}}(\lambda) := J(\lambda)/\rho(\lambda)$ yields
$$
v_{\mathrm{eff}}(\lambda)\left[1 - \int d\mu\,\Delta x_{\mathrm{cl}}(\lambda - \mu)\,\rho(\mu)\right] = \frac{\lambda}{m} - \int d\mu\,\Delta x_{\mathrm{cl}}(\lambda - \mu)\,\rho(\mu)\,v_{\mathrm{eff}}(\mu),
$$
which rearranges identically to the nonlinear GHD velocity-dressing equation (1.2), and $\partial_{\bar{t}}\rho + \partial_{\bar{x}}(\rho v_{\mathrm{eff}}[\rho]) = 0$!

**Step 5 (Extraction of $\hat{\rho}_{\mathrm{micro}}$ moments).**
By the envelope theorem on the unique maximizer $\chi_*$, $\Psi_{\bar{\tau}}(\bar{x}, \bar{t})$ is differentiable at $\bar{\tau} = 0$ with
$$
\left.\frac{\partial}{\partial \bar{\tau}}\right|_{\bar{\tau}=0} \Psi_{\bar{\tau}}(\bar{x}, \bar{t})
= \iint \chi_*(\bar{y}, \lambda; \bar{x}, \bar{t})\,f(\lambda)\,\mu_0(\bar{y}, \lambda)\,d\bar{y}\,d\lambda
= \int_{\bar{x}}^{\infty} d\bar{x}'\int_{-\infty}^{\infty} d\lambda\,f(\lambda)\,\rho(\bar{x}', \bar{t}, \lambda).
$$
From (5.5), taking $\Delta\bar{\tau} \to 0$ slower than the convergence rate of $G_L - \Psi$ gives $\frac{G_L(\Delta\bar{\tau}) - G_L(-\Delta\bar{\tau})}{2\Delta\bar{\tau}} \to \int_{\bar{x}}^{\infty} d\bar{x}'\int d\lambda\,f(\lambda)\rho(\bar{x}', \bar{t}, \lambda)$ for every smooth $f$. Moreover:
- For $n = 0$ ($F(\lambda) = \lambda$, $\hat{Q}[F] = \hat{P}$): $\partial_{\bar{\tau}}^2 G_L = \partial_{\bar{x}}^2 G_L = \sum_j \big\langle \frac{1}{2\ell\cosh^2((\hat{x}_j - L(\bar{x} - \bar{\tau}))/\ell)}\big\rangle \ge 0$, so $G_L$ is **convex** in $\bar{\tau}$, and Griffiths' lemma directly gives $\partial_{\bar{\tau}} G_L(0) = \frac{1}{L}\int_{L\bar{x}}^\infty dx'\,\langle \hat{q}_0^{\mathrm{micro}}(x', L\bar{t})\rangle \to \int_{\bar{x}}^\infty d\bar{x}'\int d\lambda\,\rho(\bar{x}', \bar{t}, \lambda)$.
- For $n = 1$ ($F(\lambda) = \lambda^2/2$, $\hat{Q}[F] = m\hat{H}$): writing $\sigma_j := \sigma\big(\frac{\hat{x}_j - L\bar{x}}{\ell/2}\big)$ with spatial derivatives $\sigma'_j := \partial_{x_j}\sigma_j = \frac{1}{2\ell\cosh^2((\hat{x}_j - L\bar{x})/\ell)} > 0$ and $\sigma'''_j := \partial_{x_j}^3\sigma_j$, direct Heisenberg differentiation ($[\hat{p}_j^2, \{\hat{p}_j, \sigma_j\}] = -i\hbar(4\hat{p}_j\sigma'_j\hat{p}_j - \hbar^2\sigma'''_j)$) yields
  $$
  \partial_{\bar{\tau}}^2 G_L = \sum_{j=1}^N \langle \hat{p}_j \sigma'_j \hat{p}_j \rangle + m\sum_{1\le j<k\le N} \langle (\sigma_j - \sigma_k) F_{\mathrm{pair}}(\hat{x}_j - \hat{x}_k)\rangle - \frac{\hbar^2}{4}\sum_{j=1}^N \langle \sigma'''_j \rangle \ge -C\frac{\hbar^2 N}{\ell^3} = O(\hbar^2 L) \to 0,
  $$
  because $\sigma' \ge 0$ and $(\sigma(x_j - x) - \sigma(x_k - x))F_{\mathrm{pair}}(x_j - x_k) \ge 0$ for every repulsive pair! Thus $G_L(\bar{\tau}) + \frac{C\hbar^2 L}{2\ell^3}\bar{\tau}^2$ is convex in $\bar{\tau}$, and Griffiths' lemma again yields direct convergence of the instantaneous microscopic momentum expectation value $\frac{1}{L}\int_{L\bar{x}}^\infty dx'\,\langle \hat{q}_1^{\mathrm{micro}}(x', L\bar{t})\rangle \to \int_{\bar{x}}^\infty d\bar{x}'\int d\lambda\,\lambda\rho(\bar{x}', \bar{t}, \lambda)$. $\square$

---

## 6. Classical Limit, Fixed-$\hbar$ Boundary, and Dilute Quantum Virial Regime (Proposition 3)

### 6.1. Unconditional Classical Closure via the Exact Cauchy Determinant Identity

At $\hbar = 0$, the exact classical Lax–position evolution $Q(t) = e^{\frac{t}{m\ell}\Lambda} Q(0) e^{\frac{t}{m\ell}\Lambda}$ with Cauchy matrix $Q_{jk}(t) = |V_j|^{1/2} e^{Y_j(t)/\ell} \frac{2i\sqrt{mg}}{\lambda_k - \lambda_j + 2i\sqrt{mg}} |V_k|^{1/2} e^{Y_k(t)/\ell}$ (Spohn [arXiv:2301.08504], Section 11.2) satisfies the exact finite-$N$ determinant identity for every bounded $f(\lambda)$ and $\varepsilon \in \mathbb{R}$:
$$
\det\!\left(I + e^{-\frac{2x}{\ell}} e^{\frac{\varepsilon}{\ell} f(L(t))} A(t) e^{\frac{\varepsilon}{\ell} f(L(t))}\right)
= \det\!\left(I + e^{-\frac{2x}{\ell}} e^{\frac{\varepsilon}{\ell} f(\Lambda)} Q(t) e^{\frac{\varepsilon}{\ell} f(\Lambda)}\right)
= \sum_{I \subset \{1,\dots,N\}} \exp\!\left(\frac{2}{\ell}\sum_{j \in I}\Big(Y_j(0) + \frac{\lambda_j}{m}t - x + \varepsilon f(\lambda_j)\Big) + \frac{1}{\ell}\sum_{j \in I}\sum_{m \notin I}\Delta x_{\mathrm{cl}}(\lambda_j - \lambda_m)\right).
\tag{6.1}
$$
Every principal minor $\det Q_{I, I}$ is strictly positive by the Cauchy determinant formula, and $\frac{\ell}{2 L^2}\ln\det$ is convex in $\bar{\varepsilon} = \varepsilon / L$ for every $L$. By Jacobi's determinant derivative formula, its $\bar{\varepsilon}$-derivative at $\bar{\varepsilon} = 0$ is **identically** the microscopic Lax-matrix observable
$$
\frac{1}{L}\sum_{j=1}^N \sigma\!\left(\frac{x_j(L\bar{t}) - L\bar{x}}{\ell/2}\right)\big(f(L(L\bar{t}))\big)_{jj},
\tag{6.2}
$$
so Griffiths' lemma proves **unconditional convergence** of (6.2) to $\int_{\bar{x}}^\infty d\bar{x}'\int d\lambda\, f(\lambda)\rho(\bar{x}', \bar{t}, \lambda)$ solving (1.1)–(1.2) for *every* sequence of initial configurations with $\mu_0^{(L)} \Rightarrow \mu_0$ at *all* finite densities $\bar{n}\ell = O(1)$ (complementing classical equilibrium effective-velocity analyses such as Aggarwal [arXiv:2503.11407] for the Toda lattice)!

### 6.2. Sharp Boundary of the Bispectral Sandwich at Fixed $\hbar > 0$

**Proposition 3 (Exact Fixed-$\hbar$ Obstructions & Dilute Quantum Virial Regime).**
1. *(Irreducible Heisenberg annealed-quenched gap at fixed $\hbar > 0$)* For any $N$-particle state whose free-coordinate width is $\sigma_Y$, the variance contribution of a macroscopic subset $I$ with right-fraction $\alpha = |I|/N \in (0, 1]$ to the annealed upper bound $\frac{\ell}{2 L^2}\ln\langle \Psi(0) | \hat{\mathcal{E}}(L\bar{x}, L\bar{t}) | \Psi(0) \rangle$ satisfies, by the Heisenberg uncertainty principle $\sigma_Y \sigma_\lambda \ge \hbar/2$,
   $$
   \alpha\bar{n}\left(\frac{\sigma_Y^2}{\ell L} + \frac{\sigma_\lambda^2 (L\bar{t})^2}{m^2 \ell L}\right)
   \ge \alpha\bar{n}\left(\frac{\sigma_Y^2}{\ell L} + \frac{\hbar^2 L \bar{t}^2}{4 m^2 \ell \sigma_Y^2}\right)
   \ge \alpha\bar{n}\,\frac{\hbar |\bar{t}|}{m\ell},
   \tag{6.3}
   $$
   which remains strictly $O(1)$ (independent of $L$) whenever $\hbar, m, \ell, \bar{n}$ are held fixed! Thus the annealed-quenched sandwich (4.6) collapses **if and only if** the dimensionless Planck parameter $\hbar_{\mathrm{eff}} := \frac{\hbar}{p_0 \ell} \to 0$.
2. *(Strict annealed vs quenched kernel separation at fixed $\nu = O(1)$)* At fixed $\hbar > 0$ and $\nu = O(1)$, the annealed Ruijsenaars–Schneider kernel in Theorem 1, $\frac{\ell}{2}\ln\!\left(1 + \frac{\nu(\nu-1)}{\kappa^2 + 1/4}\right)$, strictly differs from the exact quenched quantum scattering shift $\Delta x_q(\kappa) = \ell\operatorname{Re}[\psi(\nu + i\kappa) - \psi(1 + i\kappa)]$ (e.g., at $\nu = 2, \kappa = 1$: $\frac{1}{2}\ln(2.6) = 0.47776 \neq 0.50000 = \frac{1}{1+\kappa^2}$), because $e^{2\hat{x}/\ell}$ induces a finite imaginary rapidity step $\Delta\lambda = \frac{2i\hbar}{\ell}$ of order $O(1)$ on the rapidity scale $2\hbar/\ell$ rather than an infinitesimal derivative $\partial_\lambda$.
3. *(Dilute quantum virial regime at fixed $\hbar > 0$)* At fixed $\hbar > 0$ and $\nu > 1$ in the dilute regime $\bar{n}\ell \ll 1$ (with $\ell \ll L$), particle clusters of size $\ge 3$ within distance $\ell$ have probability $O((\bar{n}\ell)^2)$, so the exact Harish-Chandra eigenfunctions reduce to factorized two-body scattering waves with exact digamma phase shift $\Phi(\Delta\lambda)$ (3.3). The exact two-body Wigner time delay / spatial shift $\Delta x_q(\Delta\lambda)$ (3.4) then directly enters the leading-order velocity dressing
   $$
   v_{\mathrm{eff}}(\lambda) = \frac{\lambda}{m} + \int_{-\infty}^{\infty} d\mu\,\Delta x_q(\lambda - \mu)\,\rho(\mu)\,\frac{\lambda - \mu}{m} + O\!\big((\bar{n}\ell)^2\big).
   $$
   By contrast, closing the non-perturbative fixed-$\hbar$, finite-density ($\bar{n}\ell = O(1), \nu = O(1)$) quantum GHD equation with the full digamma kernel $\Delta x_q$ requires controlling the $N!$ exchange-interference sums and operator-ordering commutators of the quenched height field without taking $\hbar_{\mathrm{eff}} \to 0$—precisely the barrier identified even for zero-range Lieb–Liniger bosons in Doyon and Hübner [arXiv:2307.09307].

---

## 7. Independent Numerical Verification Summary

All analytical identities and dynamical predictions were independently verified in `verify_all.py` (exact output recorded in `verification_output.txt`):

1. **Quantum Lax pair, velocity-dressing obstruction & CMR charges (`Test 1`, $N=3, 4$, $\nu = 2.37, \ell = 1.3, m = 1.7, \hbar = 0.8$)**:
   - Quantum Lax equation $\frac{i}{\hbar}[\hat{H}, \hat{L}^{\mathrm{sinh}}] = [\hat{L}^{\mathrm{sinh}}, \hat{M}^{\mathrm{sinh}}]$: max error $1.17 \times 10^{-15}$.
   - Exponential-position identity $\frac{i}{\hbar}[\hat{H}, \hat{A}] - [\hat{A}, \hat{M}^{\mathrm{sinh}}] = \frac{1}{m\ell}\{\hat{A}, \hat{L}^{\mathrm{sinh}}\}$: max error $2.22 \times 10^{-15}$.
   - Linear-position obstruction $\frac{i}{\hbar}[\hat{H}, \hat{X}] - [\hat{X}, \hat{M}^{\mathrm{sinh}}] = \frac{1}{m}\hat{L}^{\mathrm{sinh}} + \hat{\Delta}^{\mathrm{dress}}$: max error $2.83 \times 10^{-16}$, with nonzero $|\hat{\Delta}^{\mathrm{dress}}| = 0.3224$.
   - Exact conservation $[\hat{H}, \hat{Q}_3] = 8.88 \times 10^{-16}$ ($N=3$), $[\hat{H}, \det(\hat{L}^{\mathrm{sinh}}_{\mathrm{CMR}})] = 1.40 \times 10^{-15}$ ($N=4$), exact down-boost $[\hat{X}_{\mathrm{CM}}, \hat{Q}_3] = 3i\hbar\hat{Q}_2$ (error $1.83 \times 10^{-15}$), and exact excess momentum current $\hat{J}_1 - \frac{1}{m}\hat{Q}_2 > 0$ (error $1.03 \times 10^{-15}$, value $0.5119 > 0$).
2. **Exact quantum two-body scattering phase shift & shift kernel (`Test 2`)**:
   - Direct DOP853 numerical integration of the radial Schrödinger ODE (3.1) across $\nu \in \{1.73, 2.0, 2.37, 3.5\}$ and $\kappa \in \{0.4, 1.1, 2.5\}$ matches the exact Gamma $S$-matrix (3.3) to $< 8 \times 10^{-12}$ and the exact digamma shift $\Delta x_q/\ell$ (3.4) to $\le 1.50 \times 10^{-9}$.
   - Semiclassical convergence $|\Delta x_q - \Delta x_{\mathrm{cl}}|$ drops monotonically from $1.66 \times 10^{-2}$ ($\hbar = 0.5$) to $1.49 \times 10^{-6}$ ($\hbar = 0.005$); rational sum rule matches $2\pi\hbar(\nu - 1)$ to $2.89 \times 10^{-5}$; positive-definite Fourier transform (3.5) matches to $5.61 \times 10^{-5}$.
3. **Exact quantum bispectral duality & midline positivity (`Test 3`, $N = 2$ and $N = 3$)**:
   - $N = 2$ non-integer $\nu = 2.3$ bispectrality on the Hallnäs–Ruijsenaars integral eigenfunction: max relative error $1.18 \times 10^{-15}$.
   - $N = 2$ midline positivity identity (4.4) for an antisymmetric wavepacket with strong support across $\kappa = 0$ ($k_0 = 0.25, \sigma = 0.6, t = 0.4$): relative error $3.15 \times 10^{-14}$, strictly obeying the two-sided operator Jensen sandwich (4.6).
   - $N = 3$ ($\nu = 2$) exact quantum bispectrality $e_k(e^{2\mathbf{x}/\ell})\Psi_3 = S_k^{\mathrm{RS}}\Psi_3$ via 2D quadrature of the Hallnäs–Ruijsenaars eigenfunction: relative errors $8.38 \times 10^{-12}$ ($k=1$), $8.02 \times 10^{-12}$ ($k=2$), and $1.86 \times 10^{-17}$ ($k=3$).
4. **Microscopic $N$-body transport with strong velocity dressing vs GHD PDE (`Test 4`)**:
   - Exact finite-$N$ Cauchy determinant identity (6.1)–(6.2) vs direct microscopic Lax observables ($n=0,1,2$): max error $7.41 \times 10^{-11}$.
   - Direct high-order $N=60$ colliding two-cloud Hamiltonian evolution (energy conservation $3.49 \times 10^{-12}$, Lax isospectrality $4.79 \times 10^{-11}$) agrees with the velocity-dressed GHD variational solution (fixed-point residual $9.99 \times 10^{-14}$) $9\text{--}16\times$ more accurately than undressed free streaming across cumulative density ($n=0$: $0.0123$ vs $0.1992$, $16.3\times$), momentum ($n=1$: $0.1546$ vs $1.3850$, $9.0\times$), and energy ($n=2$: $1.2392$ vs $11.5826$, $9.3\times$).
   - Direct check of the continuum GHD PDE $\partial_{\bar{t}} N_{\mathrm{right}} = \rho\,v_{\mathrm{eff}}[\rho]$ at cloud overlap verifies the dressed current to relative error $1.16 \times 10^{-9}$ with strong state-dependent velocity enhancement over bare velocity (mean $|v_{\mathrm{eff}}/v_{\mathrm{bare}}| = 1.135$, $+13.5\%$; peak $1.213$, $+21.3\%$).
   - Direct Euler-limit scaling ($N = 30, 60, 100$ at fixed $\bar{n} = 1.5, \ell = 3.0, g = 0.5$) shows strict monotonic convergence of $\max|N_0^{\mathrm{micro}} - N_0^{\mathrm{GHD}}|$ from $0.06900 \to 0.01226 \to 0.00704$, and explicit Theorem 2 scaling checks confirm simultaneous collapse of the quantum sandwich variance, kernel gap, and permutation cross-terms as $\hbar L \ln(1/\hbar) \to 0$.
