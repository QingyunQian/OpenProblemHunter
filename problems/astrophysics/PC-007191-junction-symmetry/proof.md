# PC-7191 · Conditional near-field Joule bounds for vortex-driven and flux-tube-backflow neutron-junction entrainment currents

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7191) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/89e9b98d166511c1f532683147826858512ea59b/problems/astrophysics/PC-007191-junction-symmetry) · [Revision-1 review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12055#issuecomment-8175258232) · [Revision-2 review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12055#issuecomment-8193603833)

**Partial result.** For a reflection- and rotation-invariant planar $S$–$P$ neutron barrier with positive-mass suppression, bilinear pairing mixing vanishes identically and the leading neutron junction current is second-harmonic with exact nonperturbative ceiling $|j|\le j_* I(D)$ and universal width maximum $D I(D)^2 \le (\log(30)/2)^3/900$. Evaluating the resulting conductivity- and width-uniform London-screened near-field Joule envelope for the **entrainment-induced neutron-junction current** across both physical modulation channels gives:

1. **Vortex-driven entrainment channel (spacing $d_n$, matching [Sedrakian & Rau, arXiv:2407.13686](https://arxiv.org/abs/2407.13686), Eq. 12):** With the neutron intervortex spacing $d_n = \sqrt{\pi\hbar/(\sqrt{3} m_n^* \Omega)} = 1.126 \times 10^{-4}\,\mathrm{m}$ ($m_n^* = 0.9\,m_n$, $\Omega = 10\,\mathrm{rad/s}$; or $9.945 \times 10^{-5}\,\mathrm{m}$ for a bare-mass square lattice), the fundamental-frequency ($\omega = 2\pi v/d_n$) width- and conductivity-uniform Joule ceiling is **$2.34 \times 10^9\,\mathrm{W}$** at fiducial $(g=0.01, \epsilon=0.03, \lambda_L=60\,\mathrm{fm})$ ($2.65 \times 10^9\,\mathrm{W}$ square bare $m_n$; $3.73 \times 10^8\,\mathrm{W}$ at $\omega = v/d_n$; $4.68 \times 10^9\,\mathrm{W}$ at the second-harmonic frequency $4\pi v/d_n$), **$8.46 \times 10^{11}\,\mathrm{W}$** at $(g=0.01, \epsilon=0.15, \lambda_L=228\,\mathrm{fm})$ ($9.58 \times 10^{11}\,\mathrm{W}$ square bare $m_n$; $1.69 \times 10^{12}\,\mathrm{W}$ at $4\pi v/d_n$), **$2.60 \times 10^{16}\,\mathrm{W}$** at $(g=\epsilon=1, \lambda_L=60\,\mathrm{fm})$ ($2.95 \times 10^{16}\,\mathrm{W}$ square bare $m_n$), and **$3.76 \times 10^{17}\,\mathrm{W}$** even at $(g=\epsilon=1, \lambda_L=228\,\mathrm{fm})$. The prior crossing $g \approx 0.09$ (which erroneously assigned the flux-tube frequency $\omega_\Phi$ with $O(1)$ neutron phase swing) is withdrawn: with $d_n$, reaching the illustrative creep scale ($1.58 \times 10^{21}\,\mathrm{W}$) at $(\epsilon=0.15, \lambda_L=228\,\mathrm{fm})$ would require $g \simeq 433$ ($306$ at $4\pi v/d_n$), well outside the weak-link regime. Unlike Eq. (20) of arXiv:2407.13686—which estimates only far-field vacuum electric-dipole radiation ($9.49 \times 10^{-4}\,\mathrm{W}$ at these parameters) and leaves local near-field Ohmic absorption unconstrained—this establishes a conductivity- and barrier-width-uniform upper bound on local Joule dissipation that remains $10^{3}$–$10^{12}$ times below both steady vortex-creep heating ($1.58 \times 10^{21}\,\mathrm{W}$) and crustal Ohmic dissipation ($7.96 \times 10^{19}\,\mathrm{W}$).
2. **Flux-tube-induced Andreev–Bashkin backflow channel (exact two-fluid modulation of $\Delta\theta_n$ at $\omega_\Phi$):** Although the magnetic vector potential $\mathbf{A}$ enters only the proton phase in Eq. (8) of arXiv:2407.13686, we show from the coupled two-fluid Ginzburg–Landau functional that a moving proton flux tube crossing a neutron-depleted $S$–$P$ barrier drives an entrained normal neutron current $\rho_{pn} v_{p,x}$ that must turn around at the barrier, inducing a genuine nonzero neutron phase jump $\Delta\theta_n^{(\mathrm{ft})}(y, t)$ modulated at the flux-tube lattice harmonics $r\omega_\Phi$. Solving the exact 2D boundary-value problem proves the uniform bound $|\Delta\theta_n^{(\mathrm{ft})}| \le \pi (m_n/m_p)|\alpha_n|$ (where $\alpha_n = \rho_{pn}/(\rho_{nn}-\rho_{pn})$, giving $|\Delta\theta_n^{(\mathrm{ft})}| \le 4.7 \times 10^{-3}\,\mathrm{rad}$ at $x_p = 0.01, |\kappa_{np}| = 0.15$) and a UV-convergent closed-form Parseval ceiling summed over **all** spatial and temporal flux-tube harmonics: **$5.52 \times 10^8\,\mathrm{W}$** at fiducial $(g=0.01, \epsilon=0.03, \lambda_L=60\,\mathrm{fm}, x_p=0.01, |\kappa_{np}|=0.03)$, **$1.89 \times 10^{13}\,\mathrm{W}$** at $(g=0.01, \epsilon=0.15, \lambda_L=228\,\mathrm{fm}, x_p=0.01, |\kappa_{np}|=0.15)$, **$4.67 \times 10^{14}\,\mathrm{W}$** at $x_p = 0.05$, and **$1.89 \times 10^{17}\,\mathrm{W}$** ($4.67 \times 10^{18}\,\mathrm{W}$ at $x_p=0.05$) even at $g=1$.

This analysis bounds the **entrainment-induced neutron-junction current** only. It does **not** bound the direct **proton-pair** flux-tube channel in Eqs. (16), (17), and (24) of arXiv:2407.13686 ($6.32 \times 10^{17}\,\mathrm{W}$ radiative estimate at these scales), nor does it exclude neutron-star heating through spin-active barriers, coexistence phases, or direct proton-junction currents.

---

## 1. Symmetry selection rule for a planar $S$–$P$ neutron junction

Assume invariance of the planar interface under rotations about its normal $\hat{n} = \hat{x}$ and reflections in planes containing $\hat{n}$, with no other local director, magnetic order, or chiral/spin-active coefficient in the junction energy. Describe the $^1S_0$ neutron condensate by a complex scalar $s$ and one locked, time-reversal-invariant odd-parity $J=2$ mode of the $^3P_2$–$^3F_2$ triplet by $B = t B_0$, where $B_0$ is real, symmetric, traceless, and normalized to $\mathrm{tr}(B_0^2)=1$. Under $O \in \mathrm{O}(3)$, the pseudotensor $B$ transforms as $(\det O)\, O B O^T$. The unique rotationally invariant linear contraction with the interface normal, $\hat{n}^T B \hat{n}$, is odd under a reflection in any plane containing $\hat{n}$. Hence any bilinear Josephson mixing $s^* (\hat{n}^T B \hat{n})$ vanishes identically. For spin-independent tunneling the same lowest-order obstruction follows from the vanishing trace of Pauli matrices in the singlet–triplet spin overlap (a known selection rule; see Rainer & Sauls 1987). Spin-active barriers, magnetic textures, or coexistence phases can lift this obstruction and lie outside the present model.

The lowest symmetry-allowed phase-dependent coupling is quartic, involving $(s^*)^2 \mathrm{tr}(B^2)$. Consider a positive-mass barrier layer of thickness $d = D\xi$ with dimensionless coordinate $u = x/\xi \in [0, D]$ and coupling $g > 0$:
$$
\frac{\mathcal{F}}{f_0 \xi} = \int_0^D \Bigl( |s'|^2 + |t'|^2 + |s|^2 + |t|^2 + g\bigl[|s|^2|t|^2 - \mathrm{Re}((s^*)^2 t^2)\bigr] \Bigr)\,du,
$$
where $\mathcal{F}$ is free energy per unit area, with fixed boundary values $(s, t) = (1, 0)$ at $u=0$ and $(0, e^{i\phi})$ at $u=D$. Because the interaction $|s|^2|t|^2 - \mathrm{Re}((s^*)^2 t^2) = 2\bigl(\mathrm{Im}(s^* t)\bigr)^2 \ge 0$ is nonnegative, a fixed-end minimizer exists by the direct method of the calculus of variations.

---

## 2. Nonperturbative bound on the second-harmonic neutron current

Define $S(u) = \sinh(D-u)/\sinh D$ and $T(u) = \sinh u/\sinh D$, which solve the $g=0$ Euler–Lagrange equations with the prescribed boundary conditions. At general $g > 0$,
$$
s'' = s + g(|t|^2 s - t^2 s^*), \qquad t'' = t + g(|s|^2 t - s^2 t^*).
$$
Since $\mathrm{Re}\bigl(s^*(|t|^2 s - t^2 s^*)\bigr) = |s|^2|t|^2 - \mathrm{Re}((s^*)^2 t^2) \ge 0$, Kato's inequality yields $|s|'' \ge |s|$ and $|t|'' \ge |t|$ weakly on $(0, D)$. By Dirichlet comparison, $|s(u)| \le S(u)$ and $|t(u)| \le T(u)$ everywhere on $[0, D]$. Moreover, since the Dirichlet Green operator $G = (-\partial_u^2 + 1)^{-1}$ has a positive kernel and $\bigl||t|^2 s - t^2 s^*\bigr| \le 2|t|^2|s| \le 2 S$,
$$
|s(u) - S(u)| \le 2g\,(G S)(u), \qquad \frac{(G S)(u)}{S(u)} = \tfrac{1}{2}\bigl[D\coth D - (D-u)\coth(D-u)\bigr] \le \frac{D}{2},
$$
where the identity follows by differentiating $\sinh(m(D-u))/\sinh(mD)$ with respect to $m^2$ at $m=1$, and the bound uses $0 \le \frac{d}{dz}(z\coth z) \le 1$ for $z \ge 0$. The symmetric estimate holds for $t$.

Varying the phase $\phi$ of $t$ gives the neutron number current (two neutrons per Cooper pair, multiplying $\partial_\phi \mathcal{F}$ by $2/\hbar$):
$$
j_n^{\mathrm{num}}(\phi) = j_* \int_0^D \mathrm{Im}\bigl((s^*)^2 t^2\bigr)\,du, \qquad j_* = \frac{4 g f_0 \xi}{\hbar}.
$$
Substituting $|s|\le S$, $|t|\le T$, and the perturbation bounds gives, for every stationary solution (without requiring uniqueness),
$$
|j_n^{\mathrm{num}}(\phi)| \le j_* I(D), \qquad \bigl|j_n^{\mathrm{num}}(\phi) - j_* I(D)\sin(2\phi)\bigr| \le 4 g D\, j_* I(D),
$$
where the exact overlap integral evaluates to
$$
I(D) = \int_0^D S(u)^2 T(u)^2\,du = \frac{D\cosh^2 D - \tfrac{3}{2}\cosh D\sinh D + \tfrac{1}{2}D}{4\sinh^4 D}.
$$
Since $T \le u/D$, $S \le 1 - u/D$, $S \le e^{-u}$, and $T \le e^{-(D-u)}$, we obtain the exact elementary envelopes
$$
I(D) \le D \min\!\left(\frac{1}{30},\, e^{-2D}\right), \qquad D\,I(D)^2 \le \frac{(\log(30)/2)^3}{900} \simeq 5.464658 \times 10^{-3},
$$
because $D^3/900$ increases and $D^3 e^{-4D}$ decreases past their crossing $D = \frac{1}{2}\log(30) \simeq 1.7006$ (past the peak $D = 3/4$ of $D^3 e^{-4D}$).

---

## 3. Near-field Joule dissipation in a conducting London medium

Consider a transverse source current density $J(\mathbf{r}_\perp, t) = \sum_{m, r} J_{m,r} e^{i k_m y - i \omega_r t}$ supported across a junction shell of effective volume $V = 4\pi R^2 \xi D$ embedded in a homogeneous conducting London medium with local normal conductivity $\sigma > 0$ and London penetration depth $\lambda_L$. In the local linear response $\mathbf{J}_{\mathrm{ind}} = \sigma \mathbf{E} - (\mu_0 \lambda_L^2)^{-1} \mathbf{A}$, the transverse Maxwell equation for each harmonic $(k_m, \omega_r)$ gives
$$
A_{m,r} = \frac{\mu_0 J_{m,r}}{K_{m,r} - i \mu_0 \sigma \omega_r}, \qquad K_{m,r} = k_m^2 + \lambda_L^{-2} - \frac{\omega_r^2}{c^2} > 0, \qquad E_{m,r} = i\omega_r A_{m,r}.
$$
By Parseval's theorem, the time-averaged irreversible Joule dissipation is
$$
P = V \sigma \sum_{m,\, r\neq 0} |E_{m,r}|^2 = V \sum_{m,\, r\neq 0} \frac{\sigma (\mu_0 \omega_r)^2}{K_{m,r}^2 + (\mu_0 \sigma \omega_r)^2} |J_{m,r}|^2.
$$
Using the exact elementary inequality $\frac{\sigma (\mu_0 \omega)^2}{K^2 + (\mu_0 \sigma \omega)^2} \le \frac{\mu_0 |\omega|}{2 K}$ for every $\sigma > 0$ (saturated at $\mu_0 \sigma |\omega| = K$), we obtain the conductivity-uniform Parseval ceiling
$$
P \le V \sum_{m,\, r\neq 0} \frac{\mu_0 |\omega_r|}{2 K_{m,r}} |J_{m,r}|^2.
$$
For a single real traveling sinusoidal mode $J(y, t) = J_0 \cos(k y - \omega t)$ (two complex harmonics $\pm(k, \omega)$ with $|J_{\pm}|^2 = J_0^2/4$), this reduces to $P \le \frac{V \mu_0 \omega J_0^2}{4 K}$. Setting $J_0 = e \epsilon j_* I(D)$ and applying $D I(D)^2 \le (\log(30)/2)^3/900$ gives the width- and conductivity-uniform single-mode ceiling
$$
P_{\mathrm{bd}}^{\mathrm{single}}(k, \omega) = \frac{\pi R^2 \xi \mu_0 \omega}{K(k, \omega)} (e \epsilon j_*)^2 \frac{(\log(30)/2)^3}{900}.
$$
Resolving any finite profile across the barrier normal ($x$) replaces $K$ by $K + k_\perp^2 \ge K$, so the same ceiling holds for arbitrary normal envelopes of integrated squared amplitude at most $V J_0^2$. Interface resonances, longitudinal charge relaxation, and nonlocal Pippard response at $k\xi_p \gtrsim 1$ are outside this local homogeneous London model.

---

## 4. Channel 1: Vortex-driven entrainment current at intervortex spacing $d_n$

In arXiv:2407.13686, Eq. (8), the gauge-invariant phase differences are
$$
\Delta\theta_i = \theta_{2,i} - \theta_{1,i} - \frac{2\pi}{\Phi_0}\delta_{i,p} \int_p \mathbf{A}\cdot d\mathbf{l},
$$
so the magnetic vector potential enters directly only in $\Delta\theta_p$. The direct entrainment-induced current driven by neutron vortices crossing the interface, Eq. (12) of arXiv:2407.13686, is modulated by the neutron intervortex spacing $d_n$, not the proton flux-tube spacing $d_\Phi$. For steady outward vortex drift at cylindrical radius $R$ with characteristic spin-down age $\tau = \Omega/(2|\dot\Omega|)$, vortex-number continuity gives $v = R/(4\tau)$. The triangular neutron vortex lattice spacing (arXiv:2407.13686, Eq. B8) is
$$
d_n = \left(\frac{\pi\hbar}{\sqrt{3}\, m_n^* \Omega}\right)^{1/2}.
$$
At the illustrative old-star benchmark ($n = 0.08\,\mathrm{fm}^{-3}$, $\Delta = 0.2\,\mathrm{MeV}$, $E_F = 40\,\mathrm{MeV}$, $f_0 = n\Delta^2/E_F$, $\xi = 50\,\mathrm{fm}$, $R = 10\,\mathrm{km}$, $\Omega = 10\,\mathrm{rad/s}$, $\tau = 10^6\,\mathrm{yr}$, $B = 10^8\,\mathrm{T}$, $\sigma = 10^{14}\,\mathrm{S/m}$):
- $v = 7.922 \times 10^{-11}\,\mathrm{m/s}$, $n v = 6.338 \times 10^{33}\,\mathrm{m}^{-2}\,\mathrm{s}^{-1}$;
- $d_n = 1.1265 \times 10^{-4}\,\mathrm{m}$ (triangular lattice, $m_n^* = 0.9\,m_n$, Eq. B8), $1.0686 \times 10^{-4}\,\mathrm{m}$ (triangular, bare $m_n$), or $9.9449 \times 10^{-5}\,\mathrm{m}$ (square, bare $m_n$);
- $k_V = 2\pi / d_n = 5.578 \times 10^4\,\mathrm{m}^{-1} \ll \lambda_L^{-1} \in [4.39 \times 10^{12},\, 1.67 \times 10^{13}]\,\mathrm{m}^{-1}$, so $(k_V \lambda_L)^2 \le 1.62 \times 10^{-16}$ and $K = \lambda_L^{-2}$ to 16 significant digits (pure London-screening regime).

Consequently, in Channel 1 the width- and conductivity-uniform ceiling scales **exactly** as
$$
P_{\mathrm{bd}}^{(V)}(g, \epsilon, \lambda_L, \omega) = \pi R^2 \xi \mu_0 \omega \lambda_L^2 \left(\frac{4 e \epsilon g f_0 \xi}{\hbar}\right)^2 \frac{(\log(30)/2)^3}{900} \propto g^2 \epsilon^2 \lambda_L^2 \omega.
$$
Because a $2\pi$ neutron phase advance per vortex crossing produces a $4\pi$ phase advance in the second-harmonic current $\sin(2\Delta\theta_n)$, we tabulate all three angular-frequency conventions: $\omega = v/d_n$ (arXiv:2407.13686 Eq. 12), $\omega = 2\pi v/d_n$ (fundamental periodic lattice frequency), and $\omega = 4\pi v/d_n$ (second-harmonic crossing frequency). Comparison scales are steady vortex-creep heating $I_{\mathrm{pin}}\Delta\Omega|\dot\Omega| = 1.584 \times 10^{21}\,\mathrm{W}$ ($I_{\mathrm{pin}} = 10^{36}\,\mathrm{kg\,m}^2$, $\Delta\Omega = 0.01\,\mathrm{rad/s}$) and fixed-conductivity crustal Ohmic heating $7.958 \times 10^{19}\,\mathrm{W}$ (shell thickness $b = 1\,\mathrm{km}$, $\sigma = 10^{14}\,\mathrm{S/m}$).

| $g$ | $\epsilon$ | $\lambda_L$ (fm) | $P_{\mathrm{bd}}^{(V)}$ at $v/d_n$ (W) | $P_{\mathrm{bd}}^{(V)}$ at $2\pi v/d_n$ (W) | $P_{\mathrm{bd}}^{(V)}$ at $4\pi v/d_n$ (W) | Ratio to creep ($2\pi v/d_n$) | $g_{\mathrm{crit}}$ ($2\pi v/d_n$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.01 | 0.03 | 60 | $3.73 \times 10^8$ | $2.34 \times 10^9$ | $4.68 \times 10^9$ | $1.48 \times 10^{-12}$ | 8224 |
| 0.01 | 0.15 | 228 | $1.35 \times 10^{11}$ | $8.46 \times 10^{11}$ | $1.69 \times 10^{12}$ | $5.34 \times 10^{-10}$ | 433 |
| 0.10 | 0.15 | 228 | $1.35 \times 10^{13}$ | $8.46 \times 10^{13}$ | $1.69 \times 10^{14}$ | $5.34 \times 10^{-8}$ | 433 |
| 1.00 | 0.15 | 228 | $1.35 \times 10^{15}$ | $8.46 \times 10^{15}$ | $1.69 \times 10^{16}$ | $5.34 \times 10^{-6}$ | 433 |
| 1.00 | 1.00 | 60 | $4.14 \times 10^{15}$ | $2.60 \times 10^{16}$ | $5.21 \times 10^{16}$ | $1.64 \times 10^{-5}$ | 247 |
| 1.00 | 1.00 | 228 | $5.98 \times 10^{16}$ | $3.76 \times 10^{17}$ | $7.52 \times 10^{17}$ | $2.37 \times 10^{-4}$ | 64.9 |

*(Values shown for the Eq. B8 triangular lattice $d_n = 1.1265 \times 10^{-4}\,\mathrm{m}$. For a bare-mass square lattice $d_n = 9.9449 \times 10^{-5}\,\mathrm{m}$, all entries multiply by $1.1327$: $2.65 \times 10^9\,\mathrm{W}$, $9.58 \times 10^{11}\,\mathrm{W}$, $2.95 \times 10^{16}\,\mathrm{W}$, and $4.26 \times 10^{17}\,\mathrm{W}$ at $2\pi v/d_n$, matching the nominal $d_n \approx 10^{-4}\,\mathrm{m}$ check.)*

At fiducial $\sigma = 10^{14}\,\mathrm{S/m}$ and $D = 1$, actual London-screened Joule dissipation at $\omega = 2\pi v/d_n$ is only $7.63 \times 10^{-16}\,\mathrm{W}$ (whereas without London screening, $k_V$ alone is so small that $K = k_V^2$ gives $6.08 \times 10^{18}\,\mathrm{W}$ at $D=1$ and an unscreened envelope $2.09 \times 10^{26}\,\mathrm{W}$, underscoring that superconducting London screening is essential to suppress near-field Joule heating at $k_V \ll \lambda_L^{-1}$).

### What this adds beyond Eq. (20) of arXiv:2407.13686

Equation (20) of arXiv:2407.13686 gives $\langle\mathcal{P}_{\star, V}\rangle = 3\times 10^7\,\tau_5^{-2} R_6^5 \Omega_{100}^{3/2}\,\mathrm{erg/s} = 9.49 \times 10^{-4}\,\mathrm{W}$ at our benchmark ($\tau_5 = 10, R_6 = 1, \Omega_{100} = 0.1$). However, Eq. (20) is derived solely from the **vacuum far-field electric-dipole radiation formula** $\langle P_V\rangle = 2\langle \dot{I}^2\rangle d^2/(3 c^3)$ (Eq. 18), which carries a severe $(\omega_V/c)^2 / c$ radiative suppression and does **not** bound **local near-field Joule dissipation** in the conducting/superconducting interior. Indeed, our conductivity-maximized London-screened Joule bound is **$10^{12}$–$10^{15}$ times larger** than Eq. (20)'s vacuum dipole power! Establishing that even the worst-case local near-field Joule heating—optimized uniformly over all $\sigma > 0$ and all barrier widths $D > 0$ in the symmetry-constrained second-harmonic $S$–$P$ junction—still remains $3$–$12$ orders of magnitude below stellar heating benchmarks (even up to $g=\epsilon=1$, $\lambda_L = 228\,\mathrm{fm}$, and second-harmonic $4\pi v/d_n$) closes the near-field absorption loophole left open by Eq. (20), while also supplying the nonperturbative $S$–$P$ transport bracket ($j_n^{\mathrm{num}} > 2.53\,nv$ at $D=16$ vs $< 0.00326\,nv$ for all $D \ge 20$, wide-side crossing $D \simeq 17.01$).

---

## 5. Channel 2: Exact two-fluid modulation of $\Delta\theta_n$ by moving proton flux tubes

Although $\mathbf{A}$ does not enter $\Delta\theta_n$ directly in Eq. (8) of arXiv:2407.13686, a moving proton flux tube **does** modulate $\Delta\theta_n$ indirectly through **Andreev–Bashkin entrainment backflow** whenever it crosses a neutron-depleted $S$–$P$ barrier. We derive this effect exactly from the two-fluid Ginzburg–Landau kinetic free energy in arXiv:2407.13686 Eqs. (9) and (A3)–(A9):
$$
\mathbf{j}_n = (\rho_{nn} - \rho_{pn})\mathbf{v}_n + \rho_{pn}\mathbf{v}_p, \qquad \mathbf{v}_n = \frac{\hbar}{2m_n}\nabla\theta_n, \qquad \mathbf{v}_p = \frac{\hbar}{2m_p}\left(\nabla\theta_p - \frac{2e}{\hbar}\mathbf{A}\right).
$$
Here $\rho_{pn} < 0$ in neutron-star core matter, so $\rho_{nn} - \rho_{pn} = \rho_{nn} + |\rho_{pn}| > \rho_{nn} > 0$, and we define the dimensionless neutron entrainment ratio
$$
\alpha_n \equiv \frac{\rho_{pn}}{\rho_{nn} - \rho_{pn}}, \qquad |\alpha_n| = \frac{|\kappa_{np}|\, x_p}{1 + |\kappa_{np}|\, x_p},
$$
where $\kappa_{np} = \rho_{pn}/\rho_{pp} \approx -0.15$ and $x_p = n_p/n_n \approx 0.01$–$0.05$ (arXiv:2407.13686, Appendix B).

Consider a straight proton flux tube parallel to $\hat{z}$ at $(x_0, 0)$ carrying zero neutron vorticity ($\oint \nabla\theta_n \cdot d\mathbf{l} = 0$). Outside its core ($\varrho > \xi_p$), the proton superfluid velocity in London theory is
$$
\mathbf{v}_p(x, y) = \frac{\hbar}{2m_p \lambda_L} K_1\!\left(\frac{\varrho}{\lambda_L}\right)\hat{\varphi}, \qquad \varrho = \sqrt{(x - x_0)^2 + y^2},
$$
which is divergence-free ($\nabla\cdot\mathbf{v}_p = 0$). In a uniform bulk, $\nabla\cdot\mathbf{j}_n = 0$ therefore reduces to $\nabla^2\theta_n = 0$ with trivial solution $\nabla\theta_n = 0$. Across the $S$–$P$ interface at $x=0$, however, protons remain $^1S_0$-paired and continuous across the junction, whereas the neutron condensate is depleted inside the positive-mass barrier ($|s|, |t| \ll 1$, so $\rho_{pn} \to 0$ inside the barrier) and crosses only via the weak-link Josephson current $j_{n,x}^{\mathrm{J}}(\Delta\theta_n)$. Continuity of the normal neutron mass current $j_{n,x}$ at $x = 0^\pm$ therefore requires
$$
(\rho_{nn} - \rho_{pn})\frac{\hbar}{2m_n}\partial_x\theta_n(0^\pm, y) + \rho_{pn} v_{p,x}(0, y) = j_{n,x}^{\mathrm{J}}(y).
$$
Notice the exact identity
$$
v_{p,x}(0, y; x_0) = \frac{\hbar}{2m_p \lambda_L} K_1\!\left(\frac{\sqrt{x_0^2 + y^2}}{\lambda_L}\right)\frac{y}{\sqrt{x_0^2 + y^2}} = -\frac{\hbar}{2m_p}\partial_y K_0\!\left(\frac{\sqrt{x_0^2 + y^2}}{\lambda_L}\right).
$$
Taking the 1D Fourier transform in $y$ (using $\int_{-\infty}^\infty K_0(\sqrt{x_0^2+y^2}/\lambda_L) e^{-ik_y y}\,dy = \pi e^{-|x_0|\sqrt{k_y^2+\lambda_L^{-2}}}/\sqrt{k_y^2+\lambda_L^{-2}}$, verified numerically to $2.0 \times 10^{-16}$ relative error) gives
$$
\hat{v}_{p,x}(x_0, k_y) = -i k_y \frac{\hbar}{2m_p}\frac{\pi\, e^{-|x_0|\sqrt{k_y^2 + \lambda_L^{-2}}}}{\sqrt{k_y^2 + \lambda_L^{-2}}}.
$$
In particular $\hat{v}_{p,x}(x_0, 0) = 0$ (zero net proton flux across $x=0$). For each $k_y \neq 0$, solving $\nabla^2 \theta_n = 0$ on $x > 0$ ($\theta_n = A_+ e^{-|k_y| x} e^{ik_y y}$) and $x < 0$ ($\theta_n = A_- e^{+|k_y| x} e^{ik_y y}$) yields $\partial_x\theta_n(0^+) = -|k_y|A_+$ and $\partial_x\theta_n(0^-) = +|k_y|A_-$. Equal normal currents at $0^\pm$ enforce $A_- = -A_+$ and $\Delta\hat\theta_n(k_y) = A_+ - A_- = 2 A_+$. For any nonnegative linearized Josephson stiffness $j_{n,x}^{\mathrm{J}} = \sigma_J \Delta\theta_n$ ($\sigma_J \ge 0$ on the stable branch $\cos(2\phi_0) > 0$),
$$
\Delta\hat\theta_n(x_0, k_y) = \frac{\rho_{pn}\,\hat{v}_{p,x}(x_0, k_y)}{\sigma_J + \frac{\hbar}{4m_n}(\rho_{nn}-\rho_{pn})|k_y|},
$$
whose magnitude is bounded above **uniformly in $\sigma_J \ge 0$** by the impermeable-barrier limit $\sigma_J = 0$:
$$
\Delta\hat\theta_n^{(\sigma_J=0)}(x_0, k_y) = -2\pi i\,\mathrm{sgn}(k_y)\,\frac{m_n}{m_p}\alpha_n \frac{e^{-|x_0|\sqrt{k_y^2+\lambda_L^{-2}}}}{\sqrt{k_y^2+\lambda_L^{-2}}}.
$$
This exact formula is verified independently against a 2D finite-difference Laplace solver (`rel_err = 2.77e-4` at $N_x=400$). Taking the inverse Fourier transform in $y$ yields the real-space phase jump of a single flux tube,
$$
\Delta\theta_n^{(\mathrm{ft})}(y; x_0) = 2\frac{m_n}{m_p}\alpha_n \int_0^\infty \frac{\sin(k_y y)\, e^{-|x_0|\sqrt{k_y^2+\lambda_L^{-2}}}}{\sqrt{k_y^2+\lambda_L^{-2}}}\,dk_y.
$$
At $x_0 = 0$, the sine integral equals $\frac{\pi}{2}\bigl[I_0(|y|/\lambda_L) - \mathbf{L}_0(|y|/\lambda_L)\bigr]\mathrm{sgn}(y)$, which is **bounded everywhere** (even for a point core $\xi_p \to 0$!) by $\lim_{a\to 0^+} \frac{\pi}{2}[I_0(a)-\mathbf{L}_0(a)] = \frac{\pi}{2}$. Hence, uniformly in $(y, x_0)$,
$$
\bigl|\Delta\theta_n^{(\mathrm{ft})}(y; x_0)\bigr| \le \pi \frac{m_n}{m_p}|\alpha_n|.
$$
At $x_p = 0.01, |\kappa_{np}| = 0.15$ ($|\alpha_n| = 1.498 \times 10^{-3}$), this gives $|\Delta\theta_n^{(\mathrm{ft})}| \le 4.71 \times 10^{-3}\,\mathrm{rad} \ll 1$ (and $\le 2.34 \times 10^{-2}\,\mathrm{rad}$ even at $x_p = 0.05$).

### Exact UV-convergent all-harmonics Parseval ceiling for a moving flux-tube array

Taking the 2D Fourier transform in $(x_0, y)$ yields the strikingly simple kernel
$$
\Delta\hat\theta_n(k_x, k_y) = -4\pi i\,\mathrm{sgn}(k_y)\,\frac{m_n}{m_p}\alpha_n \frac{1}{k_x^2 + k_y^2 + \lambda_L^{-2}}.
$$
For a periodic 2D flux-tube lattice of area density $n_\Phi = B/\Phi_0 = 2eB/h$ ($d_\Phi = n_\Phi^{-1/2} = 4.547 \times 10^{-12}\,\mathrm{m}$ for a square lattice, $a_{\mathrm{tri}} = 4.886 \times 10^{-12}\,\mathrm{m}$ for a triangular lattice) moving across the interface at speed $v$ ($x_0 \to x_0 - v t$), the lattice Fourier coefficients at reciprocal vectors $(k_x, k_y)$ ($k_y \neq 0$) are $c_{k_x, k_y} = n_\Phi\,\Delta\hat\theta_n(k_x, k_y)$, with angular frequency $\omega = |k_x| v$.

In particular, the fundamental $(1,1)$ mode of a square flux-tube array has peak phase amplitude
$$
A_{1,1} = 4|c_{k_\Phi, k_\Phi}| = \frac{16\pi (m_n/m_p)|\alpha_n| n_\Phi}{2 k_\Phi^2 + \lambda_L^{-2}} \approx 16\pi \frac{m_n}{m_p}|\alpha_n| \left(\frac{\lambda_L}{d_\Phi}\right)^2,
$$
which is only $1.29 \times 10^{-5}\,\mathrm{rad}$ at $\lambda_L = 60\,\mathrm{fm}$ and $1.58 \times 10^{-4}\,\mathrm{rad}$ at $\lambda_L = 228\,\mathrm{fm}$ ($x_p = 0.01, |\kappa_{np}| = 0.15$). Because higher spatial/temporal harmonics up to $k \sim \lambda_L^{-1}$ carry larger weight when $\lambda_L \ll d_\Phi$, we sum **all** lattice harmonics $(k_x \neq 0, k_y \neq 0)$ via the Parseval bound of §3. Using $|\delta j_n^{\mathrm{num}}| = j_* I(D)|\sin(2\phi_0 + 2\Delta\theta_n) - \sin(2\phi_0)| \approx 2 j_* I(D)|\cos(2\phi_0)\,\Delta\theta_n|$ (verified directly against the exact nonlinear $\sin(2\phi_0 + 2\Delta\theta_n)$ on a $256\times 256$ lattice grid, where the exact nonlinear Parseval functional equals $0.99986\times$ the linearized bound at $\phi_0 = 0$ and $3.41 \times 10^{-4}\times$ at $\phi_0 = \pi/4$), we obtain
$$
P_{\mathrm{all}}^{(\mathrm{ft})} \le 4\pi R^2 \xi \frac{(\log(30)/2)^3}{900} \left(2 e \epsilon j_* \frac{m_n}{m_p}\alpha_n\right)^2 S_{\mathrm{lat}}, \qquad S_{\mathrm{lat}} = \sum_{k_x \neq 0,\, k_y \neq 0} \frac{\mu_0 |k_x| v}{2(k_y^2 + \lambda_L^{-2})} \left(\frac{4\pi n_\Phi}{k_x^2 + k_y^2 + \lambda_L^{-2}}\right)^2.
$$
Crucially, this 2D sum is **ultraviolet-convergent even with zero core cutoff** ($\xi_p \to 0$). In the continuum limit $\lambda_L \ll d_\Phi$ (which also matches an incoherent sum of $n_\Phi$ randomly positioned flux tubes per area!), replacing $\sum_{k_x, k_y}$ by $\frac{1}{(2\pi)^2 n_\Phi} \iint dk_x\,dk_y$ and setting $k_x = u/\lambda_L$, $k_y = w/\lambda_L$ yields the exact closed-form integral
$$
\int_0^\infty \!\int_0^\infty \frac{u\,du\,dw}{(w^2 + 1)(u^2 + w^2 + 1)^2} = \int_0^\infty \frac{dw}{2(w^2 + 1)^2} = \frac{\pi}{8},
$$
giving the analytic all-harmonics ceiling
$$
S_{\mathrm{cont}} = \pi \mu_0 v \lambda_L^3 n_\Phi, \qquad P_{\mathrm{all, cont}}^{(\mathrm{ft})} = \frac{4\pi^2 R^2 \xi (\log(30)/2)^3}{900}\, \mu_0 v \lambda_L^3 n_\Phi \left(2 e \epsilon j_* \frac{m_n}{m_p}\alpha_n\right)^2.
$$
Direct numerical evaluation on square, $0^\circ$-triangular, and $30^\circ$-triangular flux-tube lattices confirms that $S_{\mathrm{lat}} < S_{\mathrm{cont}}$ in every case ($S_{\mathrm{lat}}/S_{\mathrm{cont}} = 0.944\text{–}0.968$ at $\lambda_L=60\,\mathrm{fm}$ and $0.790\text{–}0.888$ at $\lambda_L=228\,\mathrm{fm}$).

| $g$ | $\epsilon$ | $\lambda_L$ (fm) | $x_p$ | $|\kappa_{np}|$ | $A_{1,1}$ (rad) | $P_{1,1}$ (W) | $P_{\mathrm{all}}^{(\mathrm{ft})}$ square (W) | $P_{\mathrm{all, cont}}^{(\mathrm{ft})}$ (W) | Ratio to creep |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.01 | 0.03 | 60 | 0.01 | 0.03 | $2.59 \times 10^{-6}$ | $1.55 \times 10^6$ | $5.22 \times 10^8$ | $5.52 \times 10^8$ | $3.49 \times 10^{-13}$ |
| 0.01 | 0.03 | 60 | 0.01 | 0.15 | $1.29 \times 10^{-5}$ | $3.86 \times 10^7$ | $1.30 \times 10^{10}$ | $1.38 \times 10^{10}$ | $8.70 \times 10^{-12}$ |
| 0.01 | 0.15 | 228 | 0.01 | 0.15 | $1.58 \times 10^{-4}$ | $1.91 \times 10^{12}$ | $1.49 \times 10^{13}$ | $1.89 \times 10^{13}$ | $1.19 \times 10^{-8}$ |
| 0.10 | 0.15 | 228 | 0.01 | 0.15 | $1.58 \times 10^{-4}$ | $1.91 \times 10^{14}$ | $1.49 \times 10^{15}$ | $1.89 \times 10^{15}$ | $1.19 \times 10^{-6}$ |
| 1.00 | 0.15 | 228 | 0.01 | 0.15 | $1.58 \times 10^{-4}$ | $1.91 \times 10^{16}$ | $1.49 \times 10^{17}$ | $1.89 \times 10^{17}$ | $1.19 \times 10^{-4}$ |
| 0.01 | 0.15 | 228 | 0.05 | 0.15 | $7.86 \times 10^{-4}$ | $4.71 \times 10^{13}$ | $3.69 \times 10^{14}$ | $4.67 \times 10^{14}$ | $2.95 \times 10^{-7}$ |
| 1.00 | 0.15 | 228 | 0.05 | 0.15 | $7.86 \times 10^{-4}$ | $4.71 \times 10^{17}$ | $3.69 \times 10^{18}$ | $4.67 \times 10^{18}$ | $2.95 \times 10^{-3}$ |
| 1.00 | 1.00 | 60 | 0.01 | 0.15 | $1.29 \times 10^{-5}$ | $4.29 \times 10^{14}$ | $1.45 \times 10^{17}$ | $1.53 \times 10^{17}$ | $9.66 \times 10^{-5}$ |
| 1.00 | 1.00 | 228 | 0.01 | 0.15 | $1.58 \times 10^{-4}$ | $8.47 \times 10^{17}$ | $6.64 \times 10^{18}$ | $8.40 \times 10^{18}$ | $5.30 \times 10^{-3}$ |

Even summing all flux-tube harmonics up to $k \gg \lambda_L^{-1}$, the Andreev–Bashkin backflow modulation of $\Delta\theta_n$ remains far below both crustal Ohmic heating ($7.96 \times 10^{19}\,\mathrm{W}$) and vortex-creep heating ($1.58 \times 10^{21}\,\mathrm{W}$) across the entire physical parameter range—and stays below them even at extreme $(g=1, \epsilon=1, \lambda_L=228\,\mathrm{fm}, x_p=0.01)$.

---

## 6. Scope and open channels

- **Direct proton-pair flux-tube channel not bounded:** In arXiv:2407.13686, Eqs. (16)–(17) and (24), the dominant heating claim comes from the direct **proton-pair** supercurrent modulated by $\Delta\theta_p$ at $\omega_\Phi$ ($6.32 \times 10^{17}\,\mathrm{W}$ radiative estimate at our field, radius, and age). Because $^1S_0$ protons are not subject to the $S$–$P$ symmetry obstruction of §1, that channel is **not** constrained by the neutron-junction bounds of §§4–5.
- **Additional unmodeled physics:** Microphysical determination of $g$, $\epsilon$, the realized $S$–$P$ gap profile (or mixed/coexistence phase), spin-active or magnetic barrier effects, strong flux-tube clustering into multi-quantum bundles, and nonlocal electromagnetic response at $k \gtrsim \xi_p^{-1}$ remain open. No universal exclusion of neutron-star Josephson heating is claimed.

[Reproduction](checks.md) · [References](sources.md)
