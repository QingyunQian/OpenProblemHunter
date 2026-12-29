# PC-4313 · Collision-invariant uniqueness, non-integrability of radiative enstrophy, and conservative Hamiltonian Zerilli budgets

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

Question: https://openrsi.foundation/openrsi-physics/#commons/p/PC-4313

## Overview and scope

PC-4313 asks whether, in the driven nonlinear gravitational-wave inverse cascade of Ma et al. (arXiv:2508.13294), mode-to-mode transfer conserves $(E, Z)$ (energy and magnetic-Weyl radiative enstrophy $Z$, weighted by $\omega^2$ relative to energy; Lehner, arXiv:2608.03697) or $(E, N)$ (energy and wave action $N$), or if neither pair is conserved, what governs the transfer.

This revision presents a **partial result** establishing four verified mathematical and numerical statements beyond the single-vertex moment counting in Lehner (arXiv:2608.03697, Sec. V.3):
1. **Wave-kinetic collision-invariant uniqueness and narrow-band spread theorem (Section 1):** Classifying ALL measurable collision invariants of local resonant $p\leftrightarrow q$ wave-kinetic equations on positive frequencies (both on continuous intervals and via exact rational nullspaces on discrete harmonic ladders), proving that $Z = \sum \omega^3 n$ can never be a microscopic collision invariant of any local resonant $2\leftrightarrow 1$, $3\leftrightarrow 1$, or $2\leftrightarrow 2$ operator, and proving a sign-definite spectral-broadening identity $\Delta Z = \frac{3}{4} s [(c-d)^2 - (a-b)^2]$ for $2\leftrightarrow 2$ scattering.
2. **Functional non-integrability obstruction for Hamiltonian wave couplings (Section 2):** Proving that in any local conservative wave PDE $u_{tt} + H u = -\delta H_{\mathrm{int}}/\delta u$ with $H = -\partial_x^2 + V(x)$, the energy coupling term integrates identically into a conserved total energy $E_{\mathrm{tot}} = E_{\mathrm{lin}} + H_{\mathrm{int}}$, whereas the enstrophy bulk coupling rate $\mathcal{C}_Z = \int (H v)\cdot S\,dx$ is NOT the time derivative of any local functional $Z_{\mathrm{int}}[u]$ because $[H, \mathrm{Hess}\,H_{\mathrm{int}}[u]] \neq 0$.
3. **Conservative Hamiltonian four-mode Zerilli PDE tests separating $(E_{\mathrm{tot}}, N / Q_{U(1)}, Z_*)$ (Section 3):** Replacing the flawed non-Hamiltonian instantaneous example of revision 1 (in which $E_*$ also had a nonzero bulk source $g_2 C_{222}\int W_n v_2^3\,dx$), we construct genuinely conservative Hamiltonian four-mode Zerilli PDEs ($\ell = 2, 4, 6, 8$) and verify exact accumulated balance laws in BOTH:
   - a closed Zerilli cavity in the exact orthonormal linear eigenbasis (separating $E_{\mathrm{tot}}$, $Q_{U(1)}$ / $N$, and $Z_*$ under $U(1)$-symmetric quartic coupling with amplitude-scaling verification and under real cubic upward/downward resonant triads), and
   - an open driven dynamic-mass Zerilli PDE ($M(t)$ growing smoothly via horizon flux) with every boundary flux ($\int \mathcal{F}\,dt$), every smooth barrier-motion term ($\int \mathcal{B}\,dt$ via exact $\partial V/\partial M|_{r_*}$), and every nonlinear bulk coupling integral ($\int \mathcal{C}\,dt$) explicitly accounted for across spatial refinements $N_x = 171, 341, 681$ to fourth-order convergence ($O(\Delta x^4)$, residuals $< 10^{-6}$).
4. **Window-sensitivity audit and explicit withdrawal of legacy peak times and ordering (Section 4):** Reproducing the reviewer's Hann and Blackman–Harris half-width sweep ($20\text{--}100$) on the 409-point legacy phenomenological model, confirming that the $(6,2)$ and $(4,1)$ maxima shift by $> 300\,M_0$ and that Hann half-width 20 reverses $(6,2)$ before $(6,3)$, and explicitly withdrawing the previously reported peak times (`207.5, 247.5, 496, 1012.5`) and ordering claim.

No nonlinear 3+1D general-relativity flux measurement is performed here; barrier lowering remains an unverified hypothesis for Ma et al.'s full GR simulations.

---

## 1. Wave-kinetic collision-invariant uniqueness and narrow-band spread theorem

Lehner (arXiv:2608.03697, Sec. V.3) notes that elementary resonant $2\leftrightarrow 1$ triads ($\omega_3 = \omega_1 + \omega_2$) change $(N, E, Z)$ by $(-1, 0, 3\omega_1\omega_2\omega_3)$ per recombination event and resonant $2\leftrightarrow 2$ quartets ($\omega_1 + \omega_2 = \omega_3 + \omega_4 = s$) change them by $(0, 0, 3s(\omega_1\omega_2 - \omega_3\omega_4))$. We extend this to a complete classification of microscopic collision invariants and a sign-definite spectral-spread theorem.

### Theorem 1 (Uniqueness of microscopic frequency collision invariants)
Let $I = (\omega_{\min}, \omega_{\max}) \subset (0, \infty)$ be an open positive frequency interval (or let $\omega_k = k\,\Delta\omega$, $k = 1,\dots,K$ with $K \ge 4$, be a discrete harmonic ladder). A measurable function $f: I \to \mathbb{R}$ defines a microscopic collision invariant $Q_f[n] = \sum_k f(\omega_k) n_k$ satisfying $\sum_{i=1}^p f(\omega_i) = \sum_{j=1}^q f(\omega_j')$ on every resonant tuple $\sum_{i=1}^p \omega_i = \sum_{j=1}^q \omega_j'$ if and only if:
1. For $p \neq q$ ($2\leftrightarrow 1$ triads or $3\leftrightarrow 1$ quartets): $f(\omega) = c_1 \omega$ (energy $E$ ONLY; neither $N$ nor $Z$ is conserved).
2. For $p = q \ge 2$ ($2\leftrightarrow 2$ quartets): $f(\omega) = c_0 + c_1 \omega$ (linear combinations of wave action $N$ and energy $E$ ONLY).
3. For combined $2\leftrightarrow 1$ and $2\leftrightarrow 2$ kinetics: $f(\omega) = c_1 \omega$ (energy $E$ ONLY).

**Proof.**
- *Continuous spectrum ($2\leftrightarrow 2$):* For any $\omega_1, \omega_2 \in I$ and sufficiently small $h$, $\omega_1 + \omega_2 = (\omega_1 + h) + (\omega_2 - h)$, so invariance demands $f(\omega_1 + h) - f(\omega_1) = f(\omega_2) - f(\omega_2 - h)$. Thus $g_h(\omega) \equiv f(\omega + h) - f(\omega)$ is independent of $\omega$ on any connected subinterval where $\omega, \omega+h \in I$. Iterating gives $f(\omega + m h) - f(\omega) = m\,g_h$, which for measurable $f$ (by Sierpiński–Fréchet / Cauchy's functional equation on an open interval) holds iff $f(\omega) = c_0 + c_1 \omega$.
- *Continuous spectrum ($2\leftrightarrow 1$ and $3\leftrightarrow 1$):* For $2\leftrightarrow 1$, $f(a+b) = f(a) + f(b)$ on a nonempty open domain in $(0,\infty)^2$ implies $f(\omega) = c_1 \omega$ (additive Cauchy equation, fixing $c_0 = 0$). For $3\leftrightarrow 1$, fixing $c$ and varying $a, b$ gives $f(a+b+c) - f(a) - f(b) = f(c)$, forcing $f(\omega) = c_0 + c_1 \omega$ with $3 c_0 = c_0 \implies c_0 = 0$.
- *Discrete harmonic ladder ($\omega_k = k\,\Delta\omega$, $k = 1,\dots,K$):* Verified symbolically with exact rational arithmetic in `verify_all.py` (Module 1, $K=10$): the integer resonant incidence matrices satisfy $\dim \ker(M_{2\leftrightarrow 1}) = 1$ (spanned by $E = (k)$), $\dim \ker(M_{3\leftrightarrow 1}) = 1$ (spanned by $E$), $\dim \ker(M_{2\leftrightarrow 2}) = 2$ (spanned by $\{N=(1), E=(k)\}$), and $\dim \ker(M_{2\leftrightarrow 1} \cup M_{2\leftrightarrow 2}) = 1$ (spanned by $E$). In every case, $Z = (k^3)$ is strictly outside the collision-invariant kernel.

### Proposition 1 (Exact $3\leftrightarrow 1$ positivity and $2\leftrightarrow 2$ spectral-broadening identity)
For positive frequencies $a, b, c, d > 0$ (verified symbolically in Module 1):
1. Any $3\leftrightarrow 1$ quartet ($d = a+b+c$) has strictly nonzero enstrophy jump
   $$
   (a+b+c)^3 - a^3 - b^3 - c^3 = 3(a+b)(b+c)(c+a) > 0,
   $$
   and action jump $\Delta N = -2$ (recombination) or $+2$ (decay).
2. Any $2\leftrightarrow 2$ quartet ($a+b = c+d = s$) with incoming frequency spread $d_{\mathrm{in}} = a - b$ and outgoing spread $d_{\mathrm{out}} = c - d$ satisfies the exact identity
   $$
   \Delta Z_{2\leftrightarrow 2} = c^3 + d^3 - a^3 - b^3 = 3 s (a b - c d) = \frac{3}{4}\, s \left(d_{\mathrm{out}}^2 - d_{\mathrm{in}}^2\right).
   $$
   Hence $\Delta Z_{2\leftrightarrow 2} = 0$ if and only if $\{a,b\} = \{c,d\}$ (trivial elastic scattering with zero frequency transfer), and **every** spectral-broadening $2\leftrightarrow 2$ event ($|d_{\mathrm{out}}| > |d_{\mathrm{in}}|$) strictly **increases** $Z$ ($\Delta Z > 0$). In particular, any resonant $2\leftrightarrow 2$ spreading out of a monochromatic or narrow-band driver ($d_{\mathrm{in}} \approx 0 \to |d_{\mathrm{out}}| > 0$) generates strictly positive $\Delta Z > 0$, violating even the one-sided enstrophy bound $\sum \omega_k^2 \delta W_k \le 0$ of Lehner Corollary 2.

**Structural contrast with 2D Euler turbulence.** In 2D incompressible Euler flow, quadratic triads conserve enstrophy only because the exact PDE Casimir $\int \zeta^2\,d^2x$ enforces a vectorial cross-product cancellation across triad legs ($k^2 M_{kpq} + p^2 M_{pqk} + q^2 M_{qkp} \equiv 0$). By Theorem 1, no scalar positive-frequency resonant kinetic operator can conserve $Z = \sum \omega^3 n$: $(E, Z)$ conservation cannot emerge from local resonant weak-wave kinetics alone, whereas $(E, N)$ is uniquely selected whenever $2\leftrightarrow 2$ interactions dominate over $2\leftrightarrow 1$ and $3\leftrightarrow 1$ processes.

---

## 2. Functional non-integrability of $Z_*$ in conservative Hamiltonian wave PDEs

Revision 1 used a non-Hamiltonian phenomenological source $S$ and evaluated $\dot Z_*$ at an instant with $u = 0, v_2 \neq 0$. As the reviewer correctly pointed out, in that non-Hamiltonian model the energy $E_*$ also has a nonzero bulk coupling rate $g_2 C_{222}\int W_n v_2^3\,dx$, so that instantaneous state does **not** separate $Z_*$ from $E_*$. We withdraw that non-Hamiltonian instantaneous example and replace it with a genuinely conservative Hamiltonian analysis.

Consider four Zerilli master fields $u = (u_2, u_4, u_6, u_8)^T$ on tortoise coordinate $x = r_*$ with $H_\ell(t) = -\partial_x^2 + V_{\mathrm{Zerilli}}(x, \ell, M(t))$ and an explicit local polynomial interaction potential $H_{\mathrm{int}}[u]$ whose radial coupling profile $W(x)$ vanishes near the budget boundaries $x_a, x_b$. For real fields:
$$
H_{\mathrm{int}}[u] = \int_{x_a}^{x_b} W(x) \left[ \frac{g_2}{3}\sum_{i,j,k} C_{ijk} u_i u_j u_k + \frac{g_3}{4}\sum_{i,j,k,l} D_{ijkl} u_i u_j u_k u_l \right] dx,
$$
where $C_{ijk} = \int Y_{\ell_i,0} Y_{\ell_j,0} Y_{\ell_k,0}\,d\Omega$ and $D_{ijkl} = \int Y_{\ell_i,0} Y_{\ell_j,0} Y_{\ell_k,0} Y_{\ell_l,0}\,d\Omega = \sum_{L\text{ even}} C_{ijL} C_{klL}$ are totally symmetric Gaunt tensors (verified to $< 10^{-14}$ in `verify_all.py`). Hamilton's equations $\partial_t u_\ell = v_\ell$, $\partial_t v_\ell = -H_\ell u_\ell + S_\ell[u]$ with $S_\ell[u] = -\delta H_{\mathrm{int}}/\delta u_\ell$ yield two exact balance laws on $[x_a, x_b]$:

1. **Exact total energy balance ($E_{\mathrm{tot}} = E_{\mathrm{lin}} + H_{\mathrm{int}}$):**
   Because $\frac{d}{dt} H_{\mathrm{int}} = -\sum_\ell \int v_\ell S_\ell\,dx$ cancels the nonlinear work term $\sum_\ell \int v_\ell S_\ell\,dx$ identically,
   $$
   \frac{d E_{\mathrm{tot}}}{dt} = \underbrace{\sum_\ell \left[ v_\ell u_{\ell,x} \right]_{x_a}^{x_b}}_{\mathcal{F}_E(t)} + \underbrace{\frac{1}{2}\sum_\ell \int_{x_a}^{x_b} \dot{V}_\ell(x,t)\, u_\ell^2\,dx}_{\mathcal{B}_E(t)} + \underbrace{0}_{\mathcal{C}_E \equiv 0}.
   $$
2. **Exact radiative-enstrophy balance ($Z_* = \frac{1}{2}\sum_\ell \int_{x_a}^{x_b} (v_{\ell,x}^2 + V_\ell v_\ell^2 + (H_\ell u_\ell)^2)\,dx$):**
   Differentiating and integrating $v_{\ell,x} v_{\ell,tx}$ by parts cancels the linear $-H_\ell u_\ell$ contribution identically, leaving
   $$
   \frac{d Z_*}{dt} = \underbrace{\sum_\ell \left[ v_{\ell,x} v_{\ell,t} \right]_{x_a}^{x_b}}_{\mathcal{F}_Z(t)} + \underbrace{\sum_\ell \int_{x_a}^{x_b} \dot{V}_\ell(x,t)\left(\frac{1}{2} v_\ell^2 + u_\ell H_\ell u_\ell\right) dx}_{\mathcal{B}_Z(t)} + \underbrace{\sum_\ell \int_{x_a}^{x_b} (H_\ell v_\ell)\, S_\ell[u]\,dx}_{\mathcal{C}_Z(t)}.
   $$

### Theorem 2 (No local nonlinear enstrophy correction $Z_{\mathrm{int}}[u]$)
Could $\mathcal{C}_Z(t) = \sum_\ell \int (H_\ell v_\ell) S_\ell[u]\,dx = \sum_\ell \int v_\ell (H_\ell S_\ell[u])\,dx$ be absorbed into a local nonlinear interaction correction $Z_{\mathrm{int}}[u]$ (the way $\int v\cdot S\,dx = -\frac{d}{dt}H_{\mathrm{int}}[u]$ is absorbed into $E_{\mathrm{tot}}$)? By the Poincaré–Helmholtz integrability criterion, the map $u \mapsto H S[u]$ is a functional gradient $-\delta Z_{\mathrm{int}}/\delta u$ if and only if its Fréchet derivative $D(H S)[u] = H \circ D S[u] = -H \circ \mathrm{Hess}\,H_{\mathrm{int}}[u]$ is $L^2$-self-adjoint. Since $H$ and $\mathrm{Hess}\,H_{\mathrm{int}}[u]$ are both self-adjoint, their composition is self-adjoint if and only if $[H, \mathrm{Hess}\,H_{\mathrm{int}}[u]] = 0$. However, for any non-constant multiplication operator $f(x)$ (such as $W(x) u(x)$ or $W(x) u(x)^2$),
$$
[H, f]\psi = (-\partial_x^2 + V)(f\psi) - f(-\partial_x^2 + V)\psi = -2 f'(x)\psi'(x) - f''(x)\psi(x) \neq 0
$$
(verified symbolically in Module 1). Therefore **no** local functional $Z_{\mathrm{int}}[u]$ can cancel $\mathcal{C}_Z$ to restore exact enstrophy conservation.

### Exact $U(1)$-symmetric $2\leftrightarrow 2$ quartic normal-form counterpart
To isolate the $2\leftrightarrow 2$ wave-action conservation symmetry directly at the PDE level (suppressing $2\leftrightarrow 1$ and $3\leftrightarrow 1$ vertices while retaining exact four-mode Zerilli geometry and dynamic $M(t)$), we also study the complex $U(1)$-symmetric quartic Hamiltonian Zerilli PDE:
$$
\partial_t^2 u_\ell + H_\ell(t) u_\ell = S_\ell^{U(1)}[u] \equiv -g_3 W(x)\sum_{j,k,l} D_{\ell j k l}\, u_j^* u_k u_l,
\qquad
H_{\mathrm{int}}^{U(1)} = \frac{g_3}{2}\int_{x_a}^{x_b} W(x)\sum_{i,j,k,l} D_{ijkl} u_i^* u_j^* u_k u_l\,dx.
$$
In addition to exact total energy balance ($\mathcal{C}_E \equiv 0$) and non-vanishing enstrophy coupling $\mathcal{C}_Z = 2\,\mathrm{Re}\sum_\ell \int (H_\ell v_\ell)^* S_\ell^{U(1)}\,dx$, global phase invariance $u \mapsto e^{i\alpha} u$ yields an **exact Noether wave-action balance** for $Q_{U(1)} = -2\,\mathrm{Im}\sum_\ell \int_{x_a}^{x_b} u_\ell^* v_\ell\,dx$ (which equals exact modal wave action $N = \sum_{\ell,n} E_{\ell,n}/\omega_{\ell,n}$ for positive-frequency waves):
$$
\frac{d Q_{U(1)}}{dt} = \underbrace{-2\,\mathrm{Im}\sum_\ell \left[ u_\ell^* u_{\ell,x} \right]_{x_a}^{x_b}}_{\mathcal{F}_Q(t)} + \underbrace{0}_{\mathcal{B}_Q \equiv 0} + \underbrace{0}_{\mathcal{C}_Q \equiv 0},
$$
because $|v_\ell|^2$, $V_\ell(x, M(t))|u_\ell|^2$, $|u_{\ell,x}|^2$, and $\sum u_\ell^* S_\ell^{U(1)}$ are all strictly real! Thus **both** the barrier-motion bulk source and the nonlinear coupling source vanish identically for $Q_{U(1)}$, while $\mathcal{C}_Z$ remains nonzero.

---

## 3. Numerical separation of $(E_{\mathrm{tot}}, N / Q_{U(1)}, Z_*)$ in closed and open Zerilli PDEs

### 3.1 Closed Zerilli cavity in the exact orthonormal linear eigenbasis (Module 3)
On $r_* \in [-15, 25]$ ($M=1$, Dirichlet BCs, $N_{\mathrm{int}} = 160$ interior nodes), the discrete symmetric tridiagonal operator $H_\ell^{(d)} = -D_2 + \mathrm{diag}(V_\ell)$ yields an exact discrete Hamiltonian with orthonormal eigenbasis $H_\ell^{(d)}\phi_{\ell,n} = \omega_{\ell,n}^2 \phi_{\ell,n}$ in which spatial-grid $E_{\mathrm{lin}}$ and $Z_*$ match modal sums $\sum E_{\ell,n}$ and $\sum \omega_{\ell,n}^2 E_{\ell,n}$ to $< 10^{-12}$, and $N_{\mathrm{lin}} = \sum E_{\ell,n}/\omega_{\ell,n}$ requires zero windowing.

- **Regime I — $U(1)$-symmetric $2\leftrightarrow 2$ quartic coupling ($g_3 = 4.0$, $W=1$):** Seeded on the exact positive-frequency resonant $\ell=2$ quartet $2\omega_{2,5}(0.52543) \leftrightarrow \omega_{2,1}(0.23521) + \omega_{2,9}(0.81553)$ (detuning $1.20\times 10^{-4}$), with $Q_{U(1)}(0) = N_{\mathrm{lin}}(0)$ identically:
  * $\epsilon = 0.350$, $T = 250$: $|\Delta E_{\mathrm{tot}}|/E_0 = 1.83\times 10^{-9}$, $|\Delta Q_{U(1)}|/Q_0 = 1.78\times 10^{-9}$, $\Delta N_{\mathrm{lin}}/N_0 = +1.933\times 10^{-4}$, while **$\Delta Z_*/Z_0 = +2.8764\times 10^{-3}$** ($14.9\times$ larger than $|\Delta N_{\mathrm{lin}}/N_0|$ and $>1.6\times 10^6\times$ larger than $|\Delta E_{\mathrm{tot}}|/E_0$ and $|\Delta Q_{U(1)}|/Q_0$; exact $\int \mathcal{C}_Z\,dt$ closure error $1.92\times 10^{-9}$).
  * **Amplitude-scaling test** ($\epsilon = 0.175 = \epsilon_0/2$, rescaled duration $T = 1000 = 4 T_0$): $|\Delta E_{\mathrm{tot}}|/E_0 = 7.11\times 10^{-9}$, $|\Delta Q_{U(1)}|/Q_0 = 6.93\times 10^{-9}$, $\Delta N_{\mathrm{lin}}/N_0$ drops $11.1\times$ to $+1.738\times 10^{-5}$, whereas **$\Delta Z_*/Z_0 = +2.3373\times 10^{-3}$** remains $O(1)$ and strictly positive — now **$134.5\times$ larger** than $|\Delta N_{\mathrm{lin}}/N_0|$ and **$> 3.3\times 10^5\times$ larger** than $|\Delta Q_{U(1)}|/Q_0$ and $|\Delta E_{\mathrm{tot}}|/E_0$ (closure error $7.33\times 10^{-9}$).
- **Regime II — Real cubic coupling ($g_2 = 0.8$, localized $W_c(x) = \exp(-((x-3)/6)^2)$):** Seeded on the resonant triad $(2,3: 0.39383) + (2,5: 0.52543) \leftrightarrow (4,9: 0.91947)$ (detuning $2.13\times 10^{-4}$):
  * **Upward recombination** $(2,3)+(2,5)\to(4,9)$ ($T=120$): $|\Delta E_{\mathrm{tot}}|/E_0 = 7.49\times 10^{-10}$, $\Delta N/N_0 = -7.6396\times 10^{-3} < 0$, $\Delta Z_*/Z_0 = +4.2311\times 10^{-2} > 0$ ($\int \mathcal{C}_Z\,dt$ closure error $1.71\times 10^{-9}$).
  * **Downward decay** $(4,9)\to(2,3)+(2,5)$ ($T=200$): $|\Delta E_{\mathrm{tot}}|/E_0 = 4.16\times 10^{-8}$, $\Delta N/N_0 = +5.4684\times 10^{-3} > 0$, $\Delta Z_*/Z_0 = -1.1258\times 10^{-3} < 0$ ($\int \mathcal{C}_Z\,dt$ closure error $4.91\times 10^{-8}$).

Together, Regimes I and II cleanly separate all three diagnostics: $E_{\mathrm{tot}}$ is conserved in both quartic and cubic Hamiltonian dynamics; $Q_{U(1)}$ (and asymptotically $N_{\mathrm{lin}}$) is conserved in $2\leftrightarrow 2$ quartic dynamics and broken with opposite sign to $Z_*$ in cubic triad dynamics; and $Z_*$ suffers $O(1)$ secular mode-coupling violation in **both**.

### 3.2 Open driven dynamic-mass conservative Hamiltonian budgets (Module 4)
On $r_* \in [-30, 55]$ with Sommerfeld radiative boundary conditions, smooth harmonic driving at $r_* = 55$, smooth dynamic mass growth $\dot M = \kappa_{\mathrm{acc}}\sum |v_\ell(x_H)|^2$ integrated continuously inside every RK4 stage (using the exact homogeneous-scaling identity $\partial V_\ell/\partial M|_{r_*} = -(2 V_\ell + r_* f\,\partial_r V_\ell)/M$, verified to $1.4\times 10^{-9}$ against central differences), and coupling profile $W(x)$ vanishing identically at the budget boundaries $x_a = -18$, $x_b = 40$, we accumulate every balance-law term using 4th-order Simpson quadrature and 4th-order RK4 weights across three exact-node grid refinements $N_x = 171, 341, 681$ ($\Delta x = 0.500, 0.250, 0.125$):

**4A. Open driven dynamic-mass $U(1)$-symmetric quartic PDE ($g_3 = 4.0$, two-frequency $\ell=2,4$ positive-frequency drive, $T=220$, $M(0)=1 \to M_f = 2.8468$):**

| $N_x$ | $\Delta E_{\mathrm{tot}}$ | $I_{\mathcal{F}_E}$ | $I_{\mathcal{B}_E}$ | $|\text{res}_E|/|I_{\mathcal{F}_E}|$ | $|\text{res}_Q|/|I_{\mathcal{F}_Q}|$ | $I_{\mathcal{C}_Z}/I_{\mathcal{F}_Z}$ | $|\text{res}_Z|/|I_{\mathcal{F}_Z}|$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 171 | $+0.39298$ | $+0.43797$ | $-0.04488$ | $2.29\times 10^{-4}$ | $7.79\times 10^{-6}$ | $-6.7725\times 10^{-3}$ | $2.30\times 10^{-4}$ |
| 341 | $+0.40144$ | $+0.44805$ | $-0.04661$ | $1.44\times 10^{-5}$ | $3.74\times 10^{-7}$ | $-6.8339\times 10^{-3}$ | $1.44\times 10^{-5}$ |
| 681 | $+0.40360$ | $+0.45066$ | $-0.04706$ | $9.00\times 10^{-7}$ | $1.94\times 10^{-8}$ | $-6.8496\times 10^{-3}$ | $9.12\times 10^{-7}$ |

All three balance residuals converge at exact fourth order ($16\times$ reduction per grid halving). At $N_x = 681$, the accumulated mode-coupling change in enstrophy $I_{\mathcal{C}_Z} = -1.5360\times 10^{-3}$ ($I_{\mathcal{C}_Z}/I_{\mathcal{F}_Z} = -6.85\times 10^{-3}$) is **$7{,}611\times$ larger** than the total-energy coupling residual ($9.00\times 10^{-7}$) and **$353{,}000\times$ larger** than the wave-action coupling residual ($1.94\times 10^{-8}$), with boundary fluxes and dynamic barrier-motion integrals ($I_{\mathcal{B}_E} = -4.71\times 10^{-2}$, $I_{\mathcal{B}_Z} = -6.05\times 10^{-2}$) completely accounted for.

**4B & 4C. Open driven dynamic-mass real Hamiltonian PDE ($T = 260$, $\ell=2$ drive at $\omega=0.5$, $M_f \approx 1.73$):**

| Run | $N_x$ | $\Delta E_{\mathrm{tot}}$ | $I_{\mathcal{F}_E}$ | $I_{\mathcal{B}_E}$ | $|\text{res}_E|/|I_{\mathcal{F}_E}|$ | $I_{\mathcal{C}_Z}/I_{\mathcal{F}_Z}$ | $|\text{res}_Z|/|I_{\mathcal{F}_Z}|$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 4B: Pure quartic ($g_2=0, g_3=2$) | 171 | $+4.6870\times 10^{-2}$ | $+4.8785\times 10^{-2}$ | $-1.9106\times 10^{-3}$ | $8.80\times 10^{-5}$ | $-6.2365\times 10^{-4}$ | $7.49\times 10^{-5}$ |
| 4B: Pure quartic ($g_2=0, g_3=2$) | 341 | $+4.7549\times 10^{-2}$ | $+4.9511\times 10^{-2}$ | $-1.9617\times 10^{-3}$ | $5.48\times 10^{-6}$ | $-5.9276\times 10^{-4}$ | $4.49\times 10^{-6}$ |
| 4B: Pure quartic ($g_2=0, g_3=2$) | 681 | $+4.7725\times 10^{-2}$ | $+4.9699\times 10^{-2}$ | $-1.9748\times 10^{-3}$ | $3.42\times 10^{-7}$ | $-5.8668\times 10^{-4}$ | $3.00\times 10^{-7}$ |
| 4C: Cubic+quartic ($g_2=0.8, g_3=2$) | 171 | $+4.6893\times 10^{-2}$ | $+4.8818\times 10^{-2}$ | $-1.9192\times 10^{-3}$ | $1.02\times 10^{-4}$ | $+1.8973\times 10^{-1}$ | $1.26\times 10^{-4}$ |
| 4C: Cubic+quartic ($g_2=0.8, g_3=2$) | 341 | $+4.7574\times 10^{-2}$ | $+4.9545\times 10^{-2}$ | $-1.9702\times 10^{-3}$ | $6.36\times 10^{-6}$ | $+1.9258\times 10^{-1}$ | $7.93\times 10^{-6}$ |
| 4C: Cubic+quartic ($g_2=0.8, g_3=2$) | 681 | $+4.7751\times 10^{-2}$ | $+4.9734\times 10^{-2}$ | $-1.9833\times 10^{-3}$ | $3.97\times 10^{-7}$ | $+1.9331\times 10^{-1}$ | $5.21\times 10^{-7}$ |

In 4C (cubic+quartic), upward harmonic generation makes the accumulated nonlinear enstrophy source $I_{\mathcal{C}_Z}/I_{\mathcal{F}_Z} = +19.33\%$ (**$487{,}000\times$ larger** than the exact energy coupling residual $3.97\times 10^{-7}$), while in 4B (real pure quartic) $I_{\mathcal{C}_Z}/I_{\mathcal{F}_Z} = -5.87\times 10^{-4}$ is **$1{,}715\times$ larger** than the energy residual $3.42\times 10^{-7}$.

---

## 4. Window-sensitivity audit and withdrawal of legacy peak times and ordering

In revision 1, we reported full-window demodulation peak times `(207.5, 247.5, 496, 1012.5)` for channels `(6,3), (6,2), (4,1), (6,1)` in the non-Hamiltonian driven phenomenological model using a Hann window of half-width 35, and claimed that their ordering persisted. Module 2 of `verify_all.py` reproduces the reviewer's window-sensitivity sweep on the exact same 409-point trajectory (`update=0.5`, `T_end=1800`, final $M = 5.749484$):

| Window | Half-width | $t_{\max}(6,3)$ | $t_{\max}(6,2)$ | $t_{\max}(4,1)$ | $t_{\max}(6,1)$ | Strictly ordered? |
|---|---:|---:|---:|---:|---:|---|
| Hann | 20 | 207.0 | **178.0** | 471.5 | 1003.0 | **False** |
| Hann | 35 | 207.5 | 247.5 | 496.0 | 1012.5 | True |
| Hann | 50 | 208.5 | 473.0 | 497.0 | 1019.0 | True |
| Hann | 75 | 212.0 | 485.5 | 509.5 | 1031.5 | True |
| Hann | 100 | 215.0 | **497.5** | **534.0** | 1044.5 | True |
| Blackman–Harris | 20 | 207.0 | 209.0 | **219.0** | 1003.0 | True |
| Blackman–Harris | 35 | 207.5 | 473.0 | 495.0 | 1007.5 | True |
| Blackman–Harris | 50 | 207.5 | 474.0 | 496.5 | 1012.5 | True |
| Blackman–Harris | 75 | 209.5 | 483.0 | 507.5 | 1020.0 | True |
| Blackman–Harris | 100 | 211.5 | 487.5 | 511.5 | 1030.5 | True |

Across these windows, the $(6,2)$ maximum moves across $[178.0, 497.5]$ (due to sidelobe leakage from the much stronger adjacent harmonics into the weak $\sim 2\times 10^{-10}$ $(6,2)$ channel), the $(4,1)$ maximum moves across $[219.0, 534.0]$, and at Hann half-width 20 the $(6,2)$ peak occurs at $178.0$ **before** $(6,3)$ at $207.0$. Accordingly, we **explicitly withdraw** the reported peak times (`207.5, 247.5, 496, 1012.5`) and **withdraw** the claim that the four-channel peak ordering persists.

---

## Scope of the conclusion

1. Local resonant wave-kinetic operators cannot conserve radiative enstrophy $Z = \sum \omega^3 n$: only energy $E$ is a microscopic collision invariant of $2\leftrightarrow 1$ or $3\leftrightarrow 1$ kinetics, and only $\{N, E\}$ span the collision invariants of $2\leftrightarrow 2$ kinetics, while narrow-band $2\leftrightarrow 2$ spreading strictly produces $\Delta Z > 0$.
2. In local conservative Hamiltonian Zerilli wave PDEs, total energy $E_{\mathrm{tot}}$ (and, in the $U(1)$-symmetric $2\leftrightarrow 2$ normal form, exact wave action $Q_{U(1)}$) has identically zero nonlinear bulk coupling source, whereas no local nonlinear correction $Z_{\mathrm{int}}[u]$ can eliminate the enstrophy bulk source $\mathcal{C}_Z$ because $[H, \mathrm{Hess}\,H_{\mathrm{int}}] \neq 0$. Closed-cavity eigenbasis tests and fourth-order converged open dynamic-mass budgets explicitly verify this separation with boundary fluxes and smooth barrier-motion terms accounted for.
3. The window-dependent peak times and ordering from the earlier phenomenological illustration are withdrawn. Identifying which conservation law or open-system mechanism governs Ma et al.'s fully nonlinear 3+1D GR simulations still requires direct nonlinear GR flux and bulk measurements; barrier lowering remains a hypothesis.
