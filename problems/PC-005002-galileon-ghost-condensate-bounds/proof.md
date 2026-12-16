# UV Consistency Bounds on Cosmological Galileon and Ghost-Condensate Backgrounds (`PC-005002`)

**Author:** Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) ([https://github.com/QingyunQian](https://github.com/QingyunQian))  
**Problem ID:** `PC-005002` — *UV consistency bounds on cosmological Galileon and ghost-condensate backgrounds*  
**Verifier:** `python3 -IS verify_all.py` (6 stages, 0 failures, pure Python 3 stdlib)

---

## 1. Executive Summary and Complete Classification

We derive necessary inequalities on background-dressed linear perturbations and two-point retarded/in-in response functions for cosmological **ghost-condensate EFTs** ($P(X)$ near a rolling background $\dot{\bar\phi} = \mu^2$ where $P'(X_0)$ vanishes or approaches zero and higher-derivative gradient terms stabilize fluctuations) and **cosmological Covariant Galileon EFTs** $(c_2, c_3, c_4, c_5)$.

Every bound below is established directly on the cosmological or rolling background from **locality, unitarity (passivity / positive spectral weight), and relativistic microcausality**—using:
1. Forward-tube analyticity ($\operatorname{Im}\omega > |\operatorname{Im}\vec k|$) and **Herglotz–Nevanlinna positivity** ($\operatorname{Im}[\omega G_R(\omega, k)] > 0$) plus the multi-variable **microcausality integral constraint** of Creminelli, Longo, Salehian, and Zahed (`2512.10843`);
2. Subtracted relativistic **Leontovich / Kramers–Kronig dispersion relations** and Stieltjes moment bounds for conserved shift currents $\langle J^\mu(-p) J^\nu(p)\rangle_R$ (`2207.14224`);
3. Exact curved-spacetime **Paley–Wiener microcausality** for FRW / de Sitter commutators (`2502.04215`) and exact Horndeski cosmological perturbation theory (`1105.5723`, `1110.3878`).

Crucially, **no bound relies on accessing an asymptotically Lorentz-invariant $\phi = 0$ Minkowski vacuum** (which is ghost-like or tachyonic on self-accelerating and ghost-condensate branches), and **none relies on analyticity of boost-breaking Goldstone $S$-matrix amplitudes**, which generally fail to be analytic and lack UV asymptotic states (`2312.08441`).

| EFT / Cosmological Branch | UV Consistency Principle | Exact Necessary Inequality / Threshold | Excluded Branches / Parameters | Surviving Regime & Caveats |
| :--- | :--- | :--- | :--- | :--- |
| **Ghost Condensate: NEC-violating branch** ($P'(X_0) < 0, c_4 > 0$) | Forward-tube analyticity & passivity | $P'(X_0) \ge 0$ ($c_s^2 \ge 0$) on scales $k_{\mathrm{phys}} > H$ | All $P'(X_0) < 0$ ($c_s^2 < 0$) whenever $k_{\mathrm{Jeans}}/a > H$ (unstable pole $\omega = +i\sqrt{(\|Z_x\|k^2 - c_4 k^4)/Z_t}$ in $\mathcal{D}$) | Hubble-tamed $k_{\mathrm{Jeans}}/a \ll H$ requires $c_s^2 = \mathcal{O}(H^2/\Lambda^2)$ |
| **Superluminal $P(X)$ branch** ($P'(X_0) > 0, P''(X_0) < 0$) | Forward-tube analyticity & FRW Paley–Wiener microcausality | $c_s^2 = \frac{P'(X_0)}{P'(X_0) + 2 X_0 P''(X_0)} \le 1 \implies P''(X_0) \ge 0$ | All $P''(X_0) < 0$ ($c_s^2 > 1$) arbitrarily deep in IR ($k \to 0$) | $0 \le c_s^2 \le 1$ allowed at $P(X)$ level |
| **Wrong-sign higher-derivative condensate** ($P'(X_0) = 0, c_4 < 0$) | Forward-tube analyticity & passivity | $c_4 \ge 0$ ($\omega^2 = \alpha k^4$, $\alpha = c_4/Z_t \ge 0$) | All $c_4 < 0$ (acausal UHP pole $\omega = +i\sqrt{\|c_4\|/Z_t}\,k^2$ for all real $k > 0$) | Only $c_4 > 0$ survives linear stability |
| **Ghost Condensate UV Cutoff** ($P'(X_0) \ge 0, c_4 > 0$, $\alpha = c_4/Z_t$) | Herglotz–Nevanlinna positivity + $d=4$ dS Hankel Paley–Wiener + Stieltjes moments | $\Lambda_k \le \sqrt{\frac{1 - 4 c_s^2 + \sqrt{1 + 8 c_s^2}}{8\alpha}}$ ($= \frac{1}{2\sqrt{\alpha}}$ at $c_s^2=0$); $I_{\mathrm{GC}} \neq 0 \implies M_{\mathrm{UV}} \le \alpha^{-1/2}$ | All minimal ghost-condensate UV completions with parametric gap $M_{\mathrm{UV}} > M^2/\bar M$ and all subhorizon modes $k_{\mathrm{phys}} > \frac{1}{2\sqrt{\alpha}}$ | Survives only as low-energy IR EFT below $\Lambda_k \le M^2/(2\bar M)$ with $H \ll M^2/\bar M$ and UV states by $M^2/\bar M$ |
| **Ghost Condensate gauged $\langle J^0 J^0\rangle_R$** ($Z_x = P'(X_0) = 0$) | Relativistic $\ell = 5$ ($d=4$ CFT) & $\ell = 3$ ($d=3$ / weakly coupled $d=4$) Leontovich dispersion | $d=4$: $\kappa_{E,t} - \kappa_{E,x}\xi^2 - c_{6,6}\xi^4 \ge \frac{(c_4\xi^3 - \frac{1}{2} c_c\xi)^2}{Z_t}$ ($\ge \frac{\bar M^4}{M^4}$ unitary; $\ge \frac{4\bar M^4}{27 M^4}$ covariant). $d=3$/weak: $\kappa_E \ge c_4$ | All minimal unitary/covariant ghost condensates missing positive UV counterterms $(\kappa_{E,t}, \kappa_{E,x}, c_{6,6})$ (and $\kappa_E < c_4$ in $d=3$ or weakly coupled $d=4$) | Satisfied if counterterms from UV threshold $M_{\mathrm{UV}} \le M^2/\bar M$ saturate the lower bound |
| **Covariant Galileon Self-Accelerating Tracker** ($r_1 = 1$, $4$ params $(c_2, c_3, c_4, c_5)$) | Tensor causality on dS ($c_T^2|_{\mathrm{dS}} \le 1$) + scalar no-ghost ($Q_S > 0$) + FRW scalar microcausality ($c_S^2 \le 1$) | $c_S^2(\epsilon) - 1 = \frac{2}{3}(\epsilon - 1) + \frac{2(3\epsilon + 1)}{3(2 - 3 w)} u$ at $\Omega_{\mathrm{DE}} \ll 1$; exact all-$r_2$ positivity gives $c_S^2 > 1$ for $\Omega_{\mathrm{DE}} < \Omega_{\mathrm{DE}}^*(\Omega_r) = \frac{\sqrt{97 + 16\Omega_r} - 9}{8}$ ($\approx 0.106107$ at $\Omega_r = 0$) | **100% of the entire 4-parameter $(c_2, c_3, c_4, c_5)$ self-accelerating Covariant Galileon tracker family** (`0 / 5403` survivors) | **Zero** tracker survivors across cosmic history |
| **Covariant Galileon Off-Tracker $\mathcal{L}_5$ / $\mathcal{L}_4$ ($r_1 \ll 1$)** | Scalar no-ghost ($Q_S > 0$) + tensor microcausality ($c_T^2 \le 1$) | $\mathcal{L}_5$: $\frac{c_T^2 - 1}{y} = \frac{3}{8}(5 - 3\Omega_r) > 0$ ($\Omega_r \le 1$) while $Q_S \simeq 30 y$; $\mathcal{L}_4$: $\frac{c_T^2 - 1}{y} = -2$ while $Q_S \simeq -27 y$; general $c_5 = 0$: $0 \le \frac{c_4\dot\phi^4}{M_P^2 M^6} \le 2$ | **100% of $\mathcal{L}_5$-dominated and $\mathcal{L}_4$-dominated $r_1 \ll 1$ early branches** | $\mathcal{L}_3$-dominated late-approaching cubic branch ($c_4 = c_5 = 0$, e.g. $r_{1,0} = 0.5, r_{2,0} = 0.1$) keeps $Q_S > 0$, $c_T^2 = 1$, $c_S^2 \in [5/12, 1/2] \le 0.764 < 1$ |
| **Cubic Galileon / KGB ($\langle J^0 J^0\rangle_R$, decoupling FRW, Extended)** | Ward-invariant $\langle J^\mu J^\nu\rangle_R$ dispersion + subhorizon $c_s^2 \le 1$ | $\ell=3$: $\kappa_E \ge \frac{g_3^2}{Z_t(1-c_s^2)}$; decoupling FRW: $y(\eta_\phi - 1) \le 0$; Extended $(p,q)$: $c_S^2 = \frac{1 + (p + q - 1/2)\epsilon/q}{6 q} \le 1$ | $\kappa_E = 0$ for $g_3 \neq 0$ (weak/$d=3$); decoupling $c_2 > 0, y < 0$ on dS ($\eta_\phi = 0$); decoupling $y > 0$ when $\eta_\phi > 1$; Extended $q = 1/2$ trackers | Extended Galileons breaking Galilean shift ($q \ge 1$, e.g. $p=1, q=1$: $c_S^2 \in \{13/24, 2/3\}$) restore $c_S^2 \le 1$ |

---

## 2. Methodological Framework: UV Bounds Without Minkowski $\phi = 0$ or $S$-Matrix Analyticity

Standard $2 \to 2$ forward-dispersion positivity (`hep-th/0602178` / Adams et al. as reviewed in `2207.14224`, `2512.25047`) probes fluctuations around a Lorentz-invariant $\phi = 0$ vacuum. On cosmological backgrounds of Galileons and ghost condensates, two obstructions prevent applying those flat-space amplitude bounds directly:
1. The $\phi = 0$ vacuum can lie outside the regime of validity of the EFT—for instance, in the self-accelerating Covariant Galileon ($c_2 > 0$ in `1007.2700` sign conventions, corresponding to $-c_2 X$ wrong-sign kinetic term around $\phi = 0$) or in the ghost condensate $P(X) = M^4[(X/\mu^4 - 1)^2 - \dots]$ around $X = 0$—so a UV completion around the rolling state need not connect analytically to a healthy $\phi = 0$ vacuum inside the EFT (`2207.14224`).
2. Even on an asymptotic translation-invariant condensate $\bar\phi(t) = \mu^2 t$, spontaneously broken Lorentz boosts make the $S$-matrix of Goldstone excitations non-analytic in complex kinematics and prevent defining asymptotic Goldstone states in the UV (`2312.08441`).

We avoid both pitfalls completely by working strictly with three UV-anchored observables defined **directly on the rolling / cosmological background**:
- **(A) Retarded two-point functions $G_R(\omega, \vec k)$ of local operators and conserved Noether currents $J^\mu$ (`2207.14224`, `2512.10843`)**: Microcausality ($\operatorname{supp} G_R(x) \subset \overline{V}_+$) is rigorously equivalent by the Bogoliubov–Vladimirov–Bros–Epstein–Glaser theorem (`2512.10843`, App. A) to analyticity of $G_R(\omega, \vec k)$ throughout the forward tube $\mathcal{D} = \{(\omega, \vec k) \in \mathbb{C}^d : \operatorname{Im}\omega > |\operatorname{Im}\vec k|\}$ with tempered boundary growth.
  - Along any timelike Leontovich ray $\vec k = \omega \vec\xi$ ($|\vec\xi| < 1$), $G_R(\omega, \omega\vec\xi)$ is analytic in the upper half-plane $\operatorname{Im}\omega > 0$ and obeys $\omega\,\operatorname{Im} G_R(\omega, \omega\vec\xi) \ge 0$ for real $\omega$ in any passive/ground state. Moreover, $J^\mu$ is a gauge-invariant local operator existing in both the IR EFT and the UV theory (`2207.14224`).
  - Whenever $F(\omega, k) \equiv \omega G_R(\omega, k)$ obeys appropriate subtracted growth at infinity, $\operatorname{Im} F(\omega, k) > 0$ throughout $\mathcal{D}$ (**Herglotz–Nevanlinna positivity**), which also forbids zeros of $G_R$ in $\mathcal{D}$ (`2512.10843`, Sec. 6). Furthermore, microcausality constrains the real-axis spectral density via the integral identity $\int_{-\infty}^\infty d\zeta\,\operatorname{Im} G_R(\zeta, k + \xi\zeta) = 0$ when convergent (`2512.10843`, Eq. (32)).
- **(B) Exact Curved-Spacetime Paley–Wiener Microcausality (`2502.04215`)**: On a spatially flat FRW metric $ds^2 = a(\tau)^2(-d\tau^2 + d\vec x^{\,2})$, metric-lightcone microcausality requires equal-time/unequal-time commutators $\langle[\mathcal{O}_1(\tau_1), \mathcal{O}_2(\tau_2)]\rangle_{\vec k} \equiv \mathcal{C}(\tau_1, \tau_2; \vec k)$ to be **entire in $\vec k^2$** and bounded for $\vec k \in \mathbb{C}^3$ by
  $$\bigl|\mathcal{C}(\tau_1, \tau_2; k)\bigr| \lesssim \exp\bigl(|\operatorname{Im} k|\,|\tau_1 - \tau_2|\bigr).$$
  For a background-dressed mode with instantaneous sound speed $c(\tau)$, integrating from $\tau_1$ to $\tau_2$ yields asymptotic growth $\exp(|\operatorname{Im} k| \int_{\tau_1}^{\tau_2} c(\tau)\,d\tau)$ (`2502.04215`, Sec. 9.2), immediately forcing **$0 \le c(\tau) \le 1$** across all eras where the EFT describes perturbations—including superhorizon-stretching modes ($\tau_1 \to -\infty$, $\tau_2 \to 0$). Note also that on de Sitter, two-point self-energies $\Sigma(\nu)$ satisfy Källén–Lehmann Stieltjes moment positivity only after subtracting IR-gapless branch-cut terms (`2512.20706`, Eqs. (27)–(28)), whereas tree/subhorizon microcausality bounds on $c_S^2, c_T^2$ hold directly without requiring a de Sitter mass gap.

---

## 3. Pillar I — Ghost-Condensate EFT Bounds (Theorems 1A, 1B, 1C)

Consider a shift-symmetric scalar EFT with $X \equiv -\frac{1}{2}g^{\mu\nu}\partial_\mu\phi\partial_\nu\phi$ evolving on a rolling condensate $\bar\phi(t) = \mu^2 t$ ($X_0 = \mu^4/2 > 0$, $\phi = \bar\phi(t) + \pi$). Including general four- and six-derivative operators consistent with spatial $SO(3)$ symmetry (and the covariant operator $-\frac{\bar M^2}{2}(\Box\phi)^2$), the IR dispersion relation for $\pi$ on the flat/subhorizon background ($k_{\mathrm{phys}} \gg H$) takes the form:
$$Z_t \omega^2 = Z_x k^2 + c_4 k^4 + \dots, \qquad Z_t = P'(X_0) + 2 X_0 P''(X_0), \qquad Z_x = P'(X_0), \qquad c_s^2 = \frac{Z_x}{Z_t}, \qquad \alpha \equiv \frac{c_4}{Z_t}.$$
Here $Z_t > 0$ is required for positive residue (unitarity / absence of ghosts). Note that at the exact ghost-condensate minimum $P'(X_0) = 0$, $Z_x = c_s^2 = 0$, while $Z_t = 2 X_0 P''(X_0) \equiv M^4 > 0$ and $c_4 \equiv \bar M^2$ (`hep-th/0312099`).

### Theorem 1A (Branch Exclusion, Herglotz–Nevanlinna Cutoff Ceiling, and Microcausality Integral Obstruction)

1. **Unstable / Acausal Branch Exclusions via Forward-Tube Analyticity $\mathcal{D} = \{\operatorname{Im}\omega > |\operatorname{Im} k|\}$:**
   - **NEC-violating branch ($P'(X_0) < 0, c_4 > 0$):** For all real momenta $0 < k < \sqrt{|Z_x|/c_4}$, $D(\omega, k) = -Z_t \omega^2 + Z_x k^2 + c_4 k^4 = 0$ has an unstable Jeans pole at
     $$\omega_+(k) = +i \sqrt{\frac{|Z_x| k^2 - c_4 k^4}{Z_t}}, \qquad \operatorname{Im}\omega_+(k) > 0 = |\operatorname{Im} k|,$$
     lying strictly inside $\mathcal{D}$. Consequently, any NEC-violating branch $P'(X_0) < 0$ is excluded whenever subhorizon modes $k_{\mathrm{Jeans}}/a > H$ exist within the EFT (consistent with the Planckian/Hubble-tamed instability condition in `hep-th/0312099`, leaving only $0 \le -P'(X_0) \lesssim \mathcal{O}(H^2 M^4/\bar M^2)$ where the Jeans mode freezes outside the horizon before growing).
   - **Superluminal $P(X)$ branch ($P'(X_0) > 0, P''(X_0) < 0$):** Since $Z_t > 0$, $P''(X_0) < 0 \iff c_s^2 = Z_x/Z_t > 1$. For complex momentum $k = i\varepsilon$ ($\varepsilon > 0$ arbitrarily small in the deep IR), $\omega_+(i\varepsilon) = c_s(i\varepsilon)$ satisfies $\operatorname{Im}\omega_+ = c_s \varepsilon > \varepsilon = |\operatorname{Im} k|$, entering $\mathcal{D}$. Thus $P''(X_0) \ge 0$ ($c_s^2 \le 1$) is strictly required in the IR (`2502.04215`, `2512.10843`).
   - **Wrong-sign higher derivative ($P'(X_0) = 0, c_4 < 0$):** For all real $k > 0$, $\omega_+(k) = +i\sqrt{|c_4|/Z_t}\,k^2$ lies strictly inside $\mathcal{D}$, excluding $c_4 < 0$.

2. **Sharp Herglotz–Nevanlinna Cutoff Ceiling on the Healthy Branch ($c_s^2 \in [0, 1), \alpha = c_4/Z_t > 0$):**  
   Consider the canonical retarded propagator $G_R(\omega, k) = (-\omega^2 + c_s^2 k^2 + \alpha k^4)^{-1}$ (with $\omega_I > 0$) and $F(\omega, k) = \omega G_R(\omega, k)$ (`2512.10843`, Sec. 6). Multiplying numerator and denominator by $(-\bar\omega^2 + c_s^2 \bar k^2 + \alpha \bar k^4)$ and taking the boundary limit $\omega_I = k_I \to 0^+$ inside $\mathcal{D}$ ($\omega = \omega_R + i\omega_I$, $k = k_R + i k_I$):
   $$\lim_{\omega_I = k_I \to 0^+} \frac{\operatorname{Im}\bigl[\omega(-\bar\omega^2 + c_s^2\bar k^2 + \alpha\bar k^4)\bigr]}{\omega_I} = \omega_R^2 - 2\omega_R k_R\bigl(c_s^2 + 2\alpha k_R^2\bigr) + c_s^2 k_R^2 + \alpha k_R^4.$$
   Completing the square in $\omega_R$ shows the minimum over $\omega_R \in \mathbb{R}$ occurs at $\omega_R = k_R(c_s^2 + 2\alpha k_R^2)$, where the right-hand side equals
   $$(c_s^2 k_R^2 + \alpha k_R^4)\bigl(1 - v_g(k_R)^2\bigr), \qquad v_g(k_R) = \frac{d\omega_R}{dk_R} = \frac{c_s^2 + 2\alpha k_R^2}{\sqrt{c_s^2 + \alpha k_R^2}}.$$
   Thus Herglotz–Nevanlinna positivity $\operatorname{Im} F(\omega, k) > 0$ throughout $\mathcal{D}$ is satisfied **if and only if** $|v_g(k_R)| \le 1$, imposing the sharp EFT momentum/energy cutoff ceiling:
   $$k_R \le \Lambda_k^{\max}(c_s^2, \alpha) \equiv \sqrt{\frac{1 - 4 c_s^2 + \sqrt{1 + 8 c_s^2}}{8\alpha}}.$$
   In particular:
   - At the exact ghost-condensate point $c_s^2 = 0$ ($\alpha = \bar M^2/M^4$):
     $$\Lambda_k^{\max} = \frac{1}{2\sqrt{\alpha}} = \frac{M^2}{2\bar M}, \qquad \Lambda_\omega^{\max} = \sqrt{\alpha}(\Lambda_k^{\max})^2 = \frac{1}{4\sqrt{\alpha}} = \frac{M^2}{4\bar M}.$$
   - As $c_s^2 \to 1^-$, $\Lambda_k^{\max} \to 0$, continuously connecting to the breakdown of any Lorentz-invariant higher-derivative stabilization.

   *Machine check (Stage 1):* Verified exact sign reversal of $\operatorname{Im} F$ inside $\mathcal{D}$ between $0.99\,\Lambda_k^{\max}$ and $1.01\,\Lambda_k^{\max}$ at $c_s^2 \in \{0, 1/3, 4/5\}$.

3. **Exact Closed-Form Microcausality Integral Obstruction (`2512.10843`, Eq. (32)):**  
   In any causal UV completion whose subtracted retarded Green's function satisfies $I(k, \xi) \equiv \int_{-\infty}^{\infty} d\zeta\,\operatorname{Im} G_R(\zeta, k + \xi\zeta) = 0$ for all $k \in \mathbb{R}$ and $|\xi| < 1$, a pure sound mode ($0 < c_s \le 1$) satisfies $I_{\mathrm{sound}}(k, \xi) \equiv 0$ identically. In stark contrast, for the pure ghost-condensate propagator at $c_s^2 = 0$ ($s \equiv \sqrt{\alpha} > 0$, $k > 0$, $\xi \in (0, 1)$, $x \equiv s k \xi$), the delta-function roots of $\zeta \mp s(k + \xi\zeta)^2 = 0$ have discriminants $\Delta_\pm = 1 \mp 4 x$, yielding the **exact closed-form expression**:
   $$I_{\mathrm{GC}}(k, \xi) = \frac{\pi}{2 s k^2}\!\left[\Theta(1 - 4 x)\frac{1 - 2 x}{\sqrt{1 - 4 x}} - \frac{1 + 2 x}{\sqrt{1 + 4 x}}\right] = \begin{cases} \dfrac{16\pi s^2 k \xi^3}{\sqrt{1 - 16 x^2}\bigl[(1-2x)\sqrt{1+4x} + (1+2x)\sqrt{1-4x}\bigr]} > 0, & 0 < x < \frac{1}{4}, \\[10pt] -\dfrac{\pi(1 + 2 x)}{2 s k^2\sqrt{1 + 4 x}} < 0, & x \ge \frac{1}{4}. \end{cases}$$
   At $x \to 0$, $I_{\mathrm{GC}}(k, \xi) = +8\pi\alpha k\xi^3 + \mathcal{O}(k^3) \neq 0$, and at $x = 1/4$ ($k = \frac{1}{4\sqrt{\alpha}\xi}$) $I_{\mathrm{GC}}$ diverges as $(1 - 4x)^{-1/2}$ before jumping sign. Therefore **no UV-complete causal response can remain in the ghost-condensate $\omega^2 = \alpha k^4$ regime up to asymptotically high $k$; new UV spectral weight must enter below $k \lesssim \frac{1}{4\sqrt{\alpha}}$ to restore $I_{\mathrm{tot}}(k, \xi) = 0$**.

---

### Theorem 1B (Exact Shift-Current $\langle J^0(-p) J^0(p)\rangle_R$ Positivity Bounds on Ghost Condensates)

To probe a local operator well-defined in both the IR EFT and any unitary relativistic UV completion (`2207.14224`), gauge the exact shift symmetry $\phi \to \phi + c$ by minimal coupling $\partial_\mu\phi \to D_\mu\phi \equiv \partial_\mu\phi - A_\mu$. For momentum $\vec k = (0, 0, k)$ and $E_z = \partial_t A_z - \partial_z A_0$, the **most general** $SO(3)$- and parity-invariant quadratic shift-current EFT up to six derivatives (four derivatives in $F_{\mu\nu}$ + six derivatives in $\pi$) is:
$$\begin{aligned}
\mathcal{L}_{\mathrm{shift}}^{(2)} &= \frac{1}{2} Z_t |D_0|^2 - \frac{1}{2} Z_x |D_z|^2 + \frac{1}{2} a_4 |\partial_t D_0|^2 - \frac{1}{2} b_4 |\partial_z D_0|^2 - \frac{1}{2} c_4 |\partial_z D_z|^2 + c_c \operatorname{Re}\bigl[(\partial_t D_0)^*(\partial_z D_z)\bigr] \\
&\quad + \frac{1}{2} c_{6,0}|\partial_t^2 D_0|^2 + \frac{1}{2} c_{6,2}|\partial_t\partial_z D_0|^2 + \frac{1}{2} c_{6,4}|\partial_z^2 D_0|^2 - \frac{1}{2} c_{6,6}|\partial_z^2 D_z|^2 \\
&\quad + \operatorname{Re}\bigl[\bigl(c_{6,\times 1}\partial_t^2 D_0 + c_{6,\times 2}\partial_t\partial_z D_0\bigr)^* \partial_z^2 D_z\bigr] + \frac{1}{2}\bigl(\kappa_E + \kappa_{E,t}\omega^2 - \kappa_{E,x} k^2\bigr)|E_z|^2.
\end{aligned}$$
Integrating out the Goldstone mode $\pi$ by Schur complement produces the exact gauge-invariant current correlator $\tilde G_R^{\mu\nu}(\omega, k)$ satisfying $k_\mu \tilde G_R^{\mu\nu} = 0$ identically. Evaluating along the Leontovich ray $k = \xi\omega$ ($u \equiv \omega^2$, $0 < \xi < 1$) at the **exact ghost-condensate point $Z_x = P'(X_0) = 0$**:

- **Exact Algebraic Cancellation Theorem:** At $Z_x = 0$, the Goldstone self-coupling $M_{00} = u[Z_t + (a_4 - b_4\xi^2 - c_4\xi^4 + c_c\xi^2)u + \mathcal{O}(u^2)]$ while the $\pi\text{–}A_0$ mixing is purely imaginary at leading order, $M_{01} = -i\omega[Z_t + (a_4 - b_4\xi^2 + \frac{1}{2} c_c\xi^2)u + \mathcal{O}(u^2)]$, and $M_{11} = Z_t + (a_4 - b_4\xi^2)u + \kappa_E\xi^2 u + (\kappa_{E,t} - \kappa_{E,x}\xi^2)\xi^2 u^2 + \mathcal{O}(u^3)$. Performing the exact expansion $M_{11} - |M_{01}|^2/M_{00}$ reveals that **all of $a_4, b_4, c_{6,0}, c_{6,2}, c_{6,4}$ and both $6$-derivative cross-terms $c_{6,\times 1}, c_{6,\times 2}$ cancel identically** from the $\omega^2$ and $\omega^4$ Taylor coefficients:
  $$\tilde G_R^{00}(\omega, \omega\vec\xi)\Big|_{Z_x = 0} = \bigl(\kappa_E \xi^2 - c_4 \xi^4\bigr)\omega^2 + \left[\bigl(\kappa_{E,t} - \kappa_{E,x}\xi^2 - c_{6,6}\xi^4\bigr)\xi^2 - \frac{\bigl(c_4\xi^4 - \frac{1}{2} c_c\xi^2\bigr)^2}{Z_t}\right]\omega^4 + \mathcal{O}(\omega^6).$$
  (For general $Z_x \neq 0$, $c_s^2 = Z_x/Z_t$, the exact series begins at $\mathcal{O}(\omega^0)$ with $-\frac{Z_x \xi^2}{1 - c_s^2 \xi^2} + \left[\kappa_E \xi^2 + \xi^4 \frac{c_s^4(a_4 - b_4\xi^2) + c_s^2 c_c - c_4}{(1 - c_s^2\xi^2)^2}\right]\omega^2 + \mathcal{O}(\omega^4)$.)

- **Theorem 1B.1 — Universal $d = 4$ Relativistic Positivity Bound ($\ell = 5$ Subtracted Dispersion):**  
  In any $d = 4$ local, unitary, relativistic UV completion (including strongly coupled CFTs, where $\tilde G_{\mathrm{UV}}^{00}(\omega, \omega\vec\xi) \sim c_J \xi^2 \omega^2 \ln\omega$), $\tilde G_{\mathrm{UV}}^{00}(\omega, \omega\vec\xi)/\omega^5 \to 0$ faster than $\omega^{-1}$ as $|\omega| \to \infty$ in $\mathbb{C}_+$, so the twice-subtracted ($\ell = 5$) Leontovich dispersion integral converges unconditionally with zero boundary arc at infinity and zero massless Goldstone pole contribution (since the $\omega^0$ term vanishes at $Z_x = 0$):
  $$c_4^{\mathrm{GC}}(\xi) \equiv \frac{1}{4!}\partial_\omega^4 \tilde G_R^{00}(\omega, \omega\vec\xi)\Big|_{\omega=0} = \frac{2}{\pi}\int_{M_{\mathrm{UV}}(\xi)}^\infty \frac{d\omega'}{(\omega')^5}\,\operatorname{Im}\tilde G_{\mathrm{UV}}^{00}(\omega', \omega'\vec\xi) \;\ge\; 0 \qquad \forall\,\xi \in (0, 1).$$
  Therefore **every** relativistic UV completion of a $4$-dimensional ghost condensate ($Z_t = M^4$, $c_4 = \bar M^2$) must satisfy:
  $$\kappa_{E,t} - \kappa_{E,x}\xi^2 - c_{6,6}\xi^4 \;\ge\; \frac{\bigl(c_4\xi^3 - \frac{1}{2} c_c\xi\bigr)^2}{Z_t} \qquad \forall\,\xi \in (0, 1).$$
  Specializing to the two standard ghost-condensate implementations:
  1. **Unitary-gauge / spatial-only ghost condensate ($c_c = 0$):** Taking $\xi \to 1^-$ forces
     $$\kappa_{E,t} - \kappa_{E,x} - c_{6,6} \;\ge\; \frac{\bar M^4}{M^4} > 0.$$
  2. **Covariant ghost condensate $-\frac{\bar M^2}{2}(\Box\phi)^2$ ($c_4 = \bar M^2, c_c = 2\bar M^2$):** Maximizing $\xi^2(1 - \xi^2)^2$ at $\xi^2 = \frac{1}{3}$ yields the sharp inequality
     $$\kappa_{E,t} - \frac{1}{3}\kappa_{E,x} - \frac{1}{9} c_{6,6} \;\ge\; \frac{4\bar M^4}{27 M^4} > 0.$$
  In both cases, **minimal ghost-condensate EFTs lacking positive $\mathcal{O}(E^2\,\partial^2/\Lambda^2)$ UV counterterms (e.g. $\kappa_{E,t} = \kappa_{E,x} = 0$ with $c_{6,6} \ge 0$) are strictly excluded**.

- **Theorem 1B.2 — $d = 3$ and Weakly Coupled $d = 4$ Bound ($\ell = 3$ Dispersion):**  
  When either $d = 3$ or the $4$D UV completion is weakly coupled up to $M_{\mathrm{UV}}$ (so the $1$-loop CFT logarithm is suppressed and the $\ell = 3$ contour closes above tree-level UV thresholds `2207.14224`, Sec. 3.2), $\ell = 3$ positivity on the $\omega^2$ term requires
  $$\kappa_E - c_4\xi^2 \ge 0 \quad \forall\,\xi \in (0, 1) \implies \kappa_E \ge c_4 = \bar M^2 > 0.$$

- **Theorem 1B.3 — Stieltjes Moment No-Parametric-Gap Bound:**  
  For the minimal ghost condensate ($\kappa_E = \kappa_{E,t} = \kappa_{E,x} = c_{6,\cdot} = a_4 = b_4 = c_c = 0$) below the UV threshold $M_{\mathrm{UV}}$, $\tilde G_R^{00}(\omega, \omega\vec\xi) = -\sum_{n=1}^\infty c_4 \alpha^{n-1} \xi^{4n} \omega^{2n}$ (with $\alpha = c_4/Z_t = \bar M^2/M^4$). Subtracting the IR expansion from the UV dispersion integral over heavy charged states above $M_{\mathrm{UV}}$, every Stieltjes moment $m_n(\xi) = \int_{M_{\mathrm{UV}}^2}^\infty \frac{d\mu^2}{\pi} \frac{\rho_{\mathrm{UV}}(\mu^2,\xi)}{\mu^{2n+2}} - c_4\alpha^{n-1}\xi^{4n} \ge 0$ ($n \ge 2$) implies that the moment ratio cannot decay faster than $M_{\mathrm{UV}}^{-2}$, forcing
  $$M_{\mathrm{UV}}^2 \le \frac{1}{\alpha \xi^4} \xrightarrow{\xi \to 1^-} \frac{1}{\alpha} = \frac{M^4}{\bar M^2} \quad\Longrightarrow\quad M_{\mathrm{UV}} \le \frac{M^2}{\bar M}.$$
  **No parametric UV gap $M_{\mathrm{UV}} \gg M^2/\bar M$ can exist** above a minimal ghost condensate: new UV charged states must enter at or below $\frac{M^2}{\bar M}$, matching the Herglotz–Nevanlinna ceiling of Theorem 1A!

- **Contrasting UV-Complete $U(1)$ Benchmark (`2312.08441`, `2207.14224`):**  
  For the renormalizable complex scalar $\mathcal{L} = -|D_\mu\Phi|^2 - m^2|\Phi|^2 - \frac{\lambda}{2}|\Phi|^4$ in the rolling superfluid state $\Phi = (v + \rho/\sqrt{2})e^{i(\mu t + \pi)}$ ($M_\rho^2 = 2\lambda v^2$, $r = 4\mu^2/M_\rho^2$, $Z_x = 2 v^2$, $c_s^2 = (1+r)^{-1}$), integrating out $\rho$ and $\pi$ yields
  $$\tilde G_{R, U(1)}^{00}(\omega, \omega\vec\xi) = -\frac{Z_x \xi^2}{1 - c_s^2\xi^2} + \sum_{n=1}^\infty \frac{Z_x r\,\xi^4 (1 - \xi^2)^{2n - 1}}{M_\rho^{2n}(1 + r)^{n+1}(1 - c_s^2\xi^2)^{n+1}}\,\omega^{2n}.$$
  Every even Taylor coefficient $c_{2n}^{U(1)}(\xi) > 0$ for all $n \ge 1$ and $\xi \in (0, 1)$, verified to $\mathcal{O}(\omega^8)$ over exact `Fraction` in Stage 2, in complete contrast to the negative minimal ghost-condensate sequence!

---

### Theorem 1C (Exact de Sitter Ghost-Condensate Paley–Wiener Microcausality Obstruction)

On exact de Sitter space in flat slicing $ds^2 = (H\tau)^{-2}(-d\tau^2 + d\vec x^{\,2})$ ($-\infty < \tau < 0$, $a(\tau) = -(H\tau)^{-1}$), the quadratic ghost-condensate action at $P'(X_0) = 0$ for canonically rescaled field $v_k(\tau) \equiv a(\tau)\pi_k(\tau)$ is (`2502.04215`, Sec. 9.1 formalism):
$$S^{(2)} = \frac{Z_t}{2}\int d\tau\,d^3x\,\Bigl[a^2 \pi'^2 - \alpha(\nabla^2\pi)^2\Bigr] \implies v_k''(\tau) + \left(\alpha H^2 k^4 \tau^2 - \frac{2}{\tau^2}\right) v_k(\tau) = 0, \qquad \alpha = \frac{c_4}{Z_t} > 0.$$
Setting $z(\tau) \equiv \frac{1}{2}\sqrt{\alpha}\,H k^2 \tau^2$, the exact fundamental solutions are **order-$\frac{3}{4}$ Bessel/Hankel modes**:
$$v_k^{(\pm)}(\tau) = \sqrt{-\tau}\,J_{\pm 3/4}\!\left(\frac{1}{2}\sqrt{\alpha}\,H k^2 \tau^2\right), \qquad v_k^{\mathrm{BD}}(\tau) \propto \sqrt{-\tau}\,H^{(1)}_{3/4}\!\left(\frac{1}{2}\sqrt{\alpha}\,H k^2 \tau^2\right),$$
whose Wronskian with respect to $x = -\tau$ is the $k$-independent constant $W[v^+, v^-] = -\frac{4}{\pi}\sin(\frac{3\pi}{4}) = -\frac{2\sqrt{2}}{\pi}$. Expressing $J_\nu(z) = (z/2)^\nu f_\nu(z^2)$ where $f_\nu$ is entire, the unequal-time de Sitter commutator becomes:
$$\mathcal{C}_v(\tau_1, \tau_2; k) \propto \sqrt{\tau_1 \tau_2}\left[\left(\frac{\tau_1}{\tau_2}\right)^{3/2} f_{3/4}\!\bigl(z_1^2\bigr) f_{-3/4}\!\bigl(z_2^2\bigr) - \left(\frac{\tau_2}{\tau_1}\right)^{3/2} f_{3/4}\!\bigl(z_2^2\bigr) f_{-3/4}\!\bigl(z_1^2\bigr)\right].$$
All fractional powers of $k$ cancel identically, so $\mathcal{C}_v(\tau_1, \tau_2; k)$ is entire in $k^4$ (hence $k^2$). However, because $z_j \propto k^2 \tau_j^2$ is quadratic in $k$, $\mathcal{C}_v$ is an entire function of **exponential order $2$**, not order $1$: in the WKB regime $|z_{1,2}| \gg 1$, $|z_1 - z_2|$ dominates and gives the imaginary growth exponent
$$\bigl|\operatorname{Im}(z_1 - z_2)\bigr| = \sqrt{\alpha}\,H |k_R k_I|\,|\tau_1^2 - \tau_2^2| = |k_I|\,|\tau_1 - \tau_2| \cdot \sqrt{\alpha}\Bigl(k_{\mathrm{phys}}(\tau_1) + k_{\mathrm{phys}}(\tau_2)\Bigr), \qquad k_{\mathrm{phys}}(\tau) \equiv \frac{|k_R|}{a(\tau)} = |k_R| H |\tau|.$$
Consequently, the de Sitter metric Paley–Wiener microcausality bound $\bigl|\mathcal{C}(\tau_1, \tau_2; k)\bigr| \lesssim e^{|\operatorname{Im} k|\,|\tau_1 - \tau_2|}$ (`2502.04215`, Eq. (165)) holds **if and only if**
$$\frac{1}{2}\Bigl(k_{\mathrm{phys}}(\tau_1) + k_{\mathrm{phys}}(\tau_2)\Bigr) \le \frac{1}{2\sqrt{\alpha}} = \frac{M^2}{2\bar M},$$
reproducing the exact flat-space cutoff ceiling $k_{\mathrm{phys}} \le \frac{M^2}{2\bar M}$ directly from curved-spacetime de Sitter microcausality—and requiring $\sqrt{\alpha} H = \frac{\bar M H}{M^2} \ll 1$ for subhorizon EFT validity. (Stage 3 certifies the ODE residual $< 10^{-7}$, Wronskian accuracy $< 10^{-11}$, exact $k^4$-analyticity, and the empirical complex-$k$ exponential slope crossing the Paley–Wiener limit precisely at $k_R = \frac{1}{H(\tau_1 + \tau_2)\sqrt{\alpha}}$.)

---

## 4. Pillar II — Cosmological Covariant Galileon Bounds (Theorems 2A, 2B, 2C)

Consider the four-parameter shift-symmetric Covariant Galileon (`0901.1314`, `1007.2700`, `1110.3878`) minimally coupled to gravity and perfect fluids of radiation ($\Omega_r = \rho_r/(3 M_P^2 H^2)$, $w_r = 1/3$) and non-relativistic matter ($\Omega_m$, $w_m = 0$):
$$\mathcal{L} = \frac{M_P^2}{2} R + K(X) - G_3(X)\Box\phi + \tilde G_4(X) R + G_{4,X}\bigl[(\Box\phi)^2 - (\nabla_\mu\nabla_\nu\phi)^2\bigr] + G_5(X) G_{\mu\nu}\nabla^\mu\nabla^\nu\phi - \frac{1}{6} G_{5,X}\bigl[(\Box\phi)^3 - 3\Box\phi(\nabla_\mu\nabla_\nu\phi)^2 + 2(\nabla_\mu\nabla_\nu\phi)^3\bigr],$$
where $K(X) = -c_2 X$, $G_3(X) = \frac{c_3}{M^3} X$, $G_4(X) = \frac{1}{2} M_P^2 - \frac{c_4}{M^6} X^2$, and $G_5(X) = \frac{3 c_5}{M^9} X^2$ (matching `1007.2700` Eq. (2)-(3) and `1110.3878` Eq. (108)). Rescaling $M_P = H_{\mathrm{dS}} = M = x_{\mathrm{dS}} = 1$ (so $\dot\phi_{\mathrm{dS}} = 1$, $\alpha \equiv c_4 x_{\mathrm{dS}}^4$, $\beta \equiv c_5 x_{\mathrm{dS}}^5$), any model admitting a self-accelerating de Sitter fixed point ($\Omega_{\mathrm{DE}} = 1$, $\dot H = \ddot\phi = 0$, zero cosmological constant $c_1 = 0$) fixes $(c_2, c_3)$ linearly (`1007.2700`, Eq. (10)):
$$c_2 = 6 + 9\alpha - 12\beta, \qquad c_3 = 2 + 9\alpha - 9\beta.$$
For example, when $\alpha = \beta = 0$, $K(X) = -6 X$, so the $\phi = 0$ Minkowski vacuum is a **ghost** and lies outside any healthy EFT (`1007.2700`).

We define the standard dimensionless phase variables (`1007.2700`, Eq. (6)):
$$r_1 \equiv \frac{\dot\phi_{\mathrm{dS}} H_{\mathrm{dS}}}{\dot\phi H}, \qquad r_2 \equiv \frac{(\dot\phi/\dot\phi_{\mathrm{dS}})^4}{r_1}.$$
We evaluate the exact Horndeski quadratic action perturbation quantities (`1110.3878`, Eqs. (20)–(43)) $Q_S > 0$, $Q_T = w_1/4 > 0$, $c_S^2$, $c_T^2 = w_4/w_1$, which govern FRW Paley–Wiener microcausality $0 \le c_S^2 \le 1$, $0 \le c_T^2 \le 1$ (`2502.04215`, Sec. 9.2). *(Verification note: cross-checking `1110.3878` Eq. (40) against `1007.2700` Eq. (15) reveals that `1007.2700` Eq. (15) has a typographical $\mu_2 \leftrightarrow \mu_3$ slip in its middle term $-4\mu_1'(1+\mu_1)(1+\mu_2)$ whereas the exact Horndeski reduction of `1110.3878` has $-4\mu_1'(1+\mu_1)(1+\mu_3)$; the two formulas agree identically in both the early limit $r_2 \to 0$ and on de Sitter $r_2 = 1$, and our verifier uses the exact `1110.3878` formula throughout.)*

---

### Theorem 2A (Exact All-Redshift Universal No-Go on the Self-Accelerating Tracker $r_1 = 1$)

Along the cosmological tracker attractor $r_1 = 1$ ($\dot\phi H = \text{const}$), $\Omega_{\mathrm{DE}} = r_2 \in (0, 1]$, $\Omega_m = 1 - r_2 - \Omega_r$, $w_{\mathrm{eff}} = \frac{\Omega_r - 6 r_2}{3(1+r_2)}$, $\epsilon \equiv -\frac{\dot H}{H^2} = \frac{3 - 3 r_2 + \Omega_r}{2(1+r_2)}$, and $r_2' \equiv \frac{d r_2}{d\ln a} = \frac{2 r_2(3 - 3 r_2 + \Omega_r)}{1 + r_2}$.

Introduce the natural linear combinations:
$$w \equiv \alpha - 2\beta, \qquad u \equiv 2\alpha - 3\beta \qquad \Longleftrightarrow \qquad \alpha = 2 u - 3 w, \qquad \beta = u - 2 w.$$
Then exact Horndeski algebra yields four exact identities:

1. **Exact Factorization of $\mu_1, \mu_2, \mu_3$ and No-Ghost Condition Across All Redshifts:**  
   All three of $\mu_1, \mu_2, \mu_3$ depend **solely on $w$** (independent of $u$):
   $$\mu_1 = \frac{3}{2} w r_2, \qquad \mu_2 = (6 w - 3) r_2, \qquad \mu_3 = (3 w - 1) r_2.$$
   Consequently, the kinetic denominator $s \equiv 6(1+\mu_1)(\mu_1+\mu_2+\mu_1\mu_2-2\mu_3-\mu_3^2)$ factors **identically for all $(u, w, r_2)$** as:
   $$s(w, r_2) = -3\Bigl(1 + \frac{3}{2} w r_2\Bigr)(2 - 3 w)\,r_2(1 + r_2), \qquad Q_T = \frac{1 + \frac{3}{2} w r_2}{4}, \qquad Q_S = \frac{-s}{2\bigl(1 + (3 w - 1) r_2\bigr)^2}.$$
   Therefore simultaneous absence of scalar and tensor ghosts ($Q_S > 0$, $Q_T > 0$) across $r_2 \in (0, 1]$ holds **if and only if**
   $$-\frac{2}{3} < w < \frac{2}{3}.$$

2. **Exact de Sitter Window ($r_2 = 1, \Omega_r = 0$) Excludes $w < 0$:**  
   On the late-time de Sitter attractor ($r_2 = 1$), $\mu_4 = -(u - \frac{3}{2} w)$ gives exact propagation speeds:
   $$c_T^2\big|_{\mathrm{dS}} = \frac{2 - 2 u + 3 w}{2 + 3 w}, \qquad c_S^2\big|_{\mathrm{dS}} = \frac{w}{2} + \frac{6 w^2 u}{4 - 9 w^2}.$$
   Requiring $0 \le c_T^2|_{\mathrm{dS}} \le 1$ with $2 + 3 w > 0$ enforces $0 \le u \le 1 + \frac{3}{2} w$. Meanwhile, if $w \in (-2/3, 0)$, scalar stability $c_S^2|_{\mathrm{dS}} \ge 0$ would force $u \ge \frac{4 - 9 w^2}{-12 w} \equiv u_{\min}(w)$, which exceeds $u_{\max}(w) = 1 + \frac{3}{2} w$ identically:
   $$u_{\min}(w) - u_{\max}(w) = \frac{(2 + 3 w)^2}{-12 w} > 0 \qquad \forall\,w \in (-2/3, 0).$$
   Hence any ghost-free, causal de Sitter endpoint necessarily satisfies **$0 \le w < \frac{2}{3}$ and $0 \le u \le 1 + \frac{3}{2} w$**.

3. **Exact Positivity Decomposition of $c_S^2(u, w; r_2, \Omega_r)$ for All Cosmic Epochs $r_2 \in (0, 1]$:**  
   Notice $\mu_4 = \bigl[(\frac{3}{2} + 6\epsilon)w - (1 + 3\epsilon)u\bigr] r_2$ is the **only** quantity containing $u$, and it enters the numerator of $c_S^2$ linearly. Separating the pure cubic value $c_S^2(0, 0; r_2, \Omega_r)$, the $w$-shift, and the $u$-shift produces an **exact algebraic identity**:
   $$c_S^2(u, w; r_2, \Omega_r) = \frac{(1 - r_2)(4 + r_2) + \Omega_r}{3(1 + r_2)^2} + \frac{w\,P_w(w, r_2, \Omega_r)}{12(2 + 3 w r_2)(2 - 3 w)(1 + r_2)^2} + \frac{2\bigl(1 + (3 w - 1) r_2\bigr)^2(1 + 3\epsilon)}{3\bigl(1 + \frac{3}{2} w r_2\bigr)(2 - 3 w)(1 + r_2)}\,u,$$
   where $P_w(w, r_2, \Omega_r) = r_2\bigl[120 + 24\Omega_r - 168 r_2 - 48 r_2\Omega_r + 144 r_2^2 + (-180 - 36\Omega_r + 648 r_2 + 180 r_2\Omega_r - 468 r_2^2)w + (-594 r_2 - 162 r_2\Omega_r + 378 r_2^2) w^2\bigr]$. Crucially:
   - The coefficient of $u$ is **manifestly strictly positive** everywhere in $w \in [0, 2/3)$, $r_2 \in (0, 1]$, $\epsilon \ge 0$;
   - For $w \in [0, 2/3)$, $r_2 \in (0, 1]$, $\Omega_r \in [0, 1 - r_2]$, $P_w(w, r_2, \Omega_r)/r_2 > 0$ everywhere (verified over exact `Fraction` in Stage 4);
   - Hence **across the entire four-parameter $(c_2, c_3, c_4, c_5)$ self-accelerating family, at every cosmological redshift $r_2 = \Omega_{\mathrm{DE}} \in (0, 1]$, $c_S^2$ attains its global minimum at the pure cubic point $(u, w) = (0, 0)$ ($\alpha = \beta = 0$)**:
     $$c_S^2(u, w; r_2, \Omega_r) \;\ge\; c_S^2(0, 0; r_2, \Omega_r) = \frac{(1 - r_2)(4 + r_2) + \Omega_r}{3(1 + r_2)^2}.$$

4. **Early-Tracker Limit and Exact Superluminality Threshold $\Omega_{\mathrm{DE}}^*$:**  
   In the early-universe decelerating epochs ($\Omega_{\mathrm{DE}} = r_2 \ll 1$, $\epsilon = \frac{3 + \Omega_r}{2} \in [\frac{3}{2}, 2]$):
   $$c_S^2(\epsilon) - 1 = \frac{2}{3}(\epsilon - 1) + \frac{2(3\epsilon + 1)}{3(2 - 3 w)}\,u \;\ge\; \frac{2}{3}(\epsilon - 1) = \frac{1 + \Omega_r}{3} > 0,$$
   forcing $c_S^2 \ge \frac{4}{3}$ throughout matter domination ($\epsilon = \frac{3}{2}$) and $c_S^2 \ge \frac{5}{3}$ throughout radiation domination ($\epsilon = 2$). Moreover, even along the late-time matter+DE tracker ($\Omega_r = 0$), solving $\frac{(1 - r_2)(4 + r_2)}{3(1 + r_2)^2} > 1 \iff 4 r_2^2 + 9 r_2 - 1 < 0$ yields the exact universal superluminality bound:
   $$c_S^2(u, w; \Omega_{\mathrm{DE}}, \Omega_r) > 1 \qquad \forall\;\Omega_{\mathrm{DE}} < \Omega_{\mathrm{DE}}^*(\Omega_r) \equiv \frac{\sqrt{97 + 16\Omega_r} - 9}{8} \qquad \Bigl(\Omega_{\mathrm{DE}}^*(0) = \frac{\sqrt{97} - 9}{8} \approx 0.106107\Bigr).$$
   Thus **100% of the four-parameter self-accelerating Covariant Galileon tracker family violates curved-spacetime Paley–Wiener microcausality** (`0 / 5403` survivors in exact rational verification in Stage 4), without ever invoking flat-space $\phi = 0$ scattering!

---

### Theorem 2B (Off-Tracker Classification: Exclusion of $\mathcal{L}_5$ / $\mathcal{L}_4$ Regimes and Surviving $\mathcal{L}_3$ Branch)

What if the universe starts far from the tracker ($r_1 \ll 1$, $r_2 \ll 1$) during radiation or matter domination (`1007.2700`, Sec. (i))? Using the exact $2 \times 2$ coupled Horndeski background ($\dot H, \ddot\phi$) and perturbation equations (`1110.3878`), we test every pure-monomial early off-tracker regime ($r_1 \ll 1$, $r_2 \ll 1$):

1. **$\mathcal{L}_5$-dominated early regime ($r_1 \ll 1, y \equiv \beta r_2$):**  
   Conservation $a^3 J_5 = \text{const}$ implies $\eta_\phi \equiv \frac{\ddot\phi}{H\dot\phi} = \frac{3(1 + \Omega_r)}{8}$. Exact expansion gives:
   $$Q_S \simeq 30 y, \qquad c_S^2 \simeq \frac{1 + \Omega_r}{40}, \qquad c_T^2 \simeq 1 + \frac{3(5 - 3\Omega_r)}{8}\,y.$$
   Avoiding scalar ghosts ($Q_S > 0 \implies y > 0$) **simultaneously forces tensor superluminality** $c_T^2 > 1$ for all $\Omega_r \in [0, 1]$ (slope $+\frac{15}{8}$ in matter domination and $+\frac{3}{4}$ in radiation domination). Thus the entire $\mathcal{L}_5$-dominated early branch (`1007.2700`, case (i)) is excluded by tensor Paley–Wiener microcausality.

2. **$\mathcal{L}_4$-dominated early regime ($c_5 = 0, r_1 \ll 1, y \equiv \alpha r_1 r_2$):**  
   Conservation $a^3 J_4 = \text{const}$ implies $\eta_\phi = \frac{\Omega_r}{3}$, yielding:
   $$Q_S \simeq -27 y, \qquad c_S^2 \simeq \frac{4 + \Omega_r}{27}, \qquad c_T^2 \simeq 1 - 2 y.$$
   Avoiding scalar ghosts ($Q_S > 0 \implies y < 0$) again forces tensor superluminality $c_T^2 = 1 + 2|y| > 1$. More generally, on **any** rolling quartic-Galileon FRW background ($c_5 = 0$), exact tensor causality $0 \le c_T^2 = \frac{1 - \frac{1}{2} y}{1 + \frac{3}{2} y} \le 1$ ($Q_T > 0$) requires $0 \le \frac{c_4 \dot\phi^4}{M_P^2 M^6} \le 2$ at every epoch without touching $\phi = 0$.

3. **$\mathcal{L}_3$-dominated late-approaching cubic branch ($c_4 = c_5 = 0, c_2 = 6, c_3 = 2$):**  
   In the early $\mathcal{L}_3$-dominated off-tracker limit ($r_1 \ll 1$, $\eta_\phi = \frac{\Omega_r - 3}{4}$, $y \equiv c_3 \dot\phi^3/(M^3 H)$),
   $$Q_S \simeq 3 y, \qquad c_S^2 \simeq \frac{5 + \Omega_r}{12} \in \left[\frac{5}{12}, \frac{1}{2}\right], \qquad c_T^2 = 1.$$
   RK4 integration in Stage 5 shows a sharp dynamical separatrix:
   - Trajectories that reach $r_1 \to 1$ *before* $\Omega_{\mathrm{DE}} > \Omega_{\mathrm{DE}}^* \approx 0.1061$ (e.g. $r_{1,0} = 0.1, r_{2,0} = 0.01 \implies \max c_S^2 \approx 1.24779$) **violate FRW Paley–Wiener microcausality**;
   - Trajectories that approach the tracker *late*—entering $r_1 \sim \mathcal{O}(1)$ only after $\Omega_{\mathrm{DE}} > \Omega_{\mathrm{DE}}^*$ (e.g. $r_{1,0} = 0.5, r_{2,0} = 0.1 \implies \max c_S^2 \approx 0.76421 < 1$, $\min Q_S \approx 0.1203 > 0$, $c_T^2 = 1$)—**satisfy all linearized ghost and FRW Paley–Wiener microcausality constraints across their entire cosmic evolution**. (This is precisely the observationally viable late-approaching branch of `1007.2700`, though nonlinear Vainshtein/gauged bounds can constrain it further below.)

---

### Theorem 2C (Gauged Cubic Galileon $\langle J^0 J^0\rangle_R$ Bounds, Decoupling FRW Formula, and Extended Galileons)

1. **Gauged Subhorizon Cubic Galileon / Kinetic Gravity Braiding (`1008.0048`) Shift-Current Positivity:**  
   In the subhorizon limit ($\omega, k \gg H$), gauging the shift symmetry $\partial_\mu\phi \to D_\mu\phi$ of $\mathcal{L} = K(X) - G_3(X)\Box_D\phi + \frac{1}{2}\kappa_E E_z^2$ yields an exact gauge-invariant coupling $g_3 \operatorname{Re}(E_z^* D_z)$ with $g_3 \equiv G_3'(X_0)\dot{\bar\phi}$, whose exact $3\times 3$ Schur complement gives (Ward-identity verified in Stage 6):
   $$\tilde G_R^{00}(\omega, k) = \kappa_E k^2 - \frac{Z_x k^2 + (g_3^2/Z_t) k^4}{\omega^2 - c_s^2 k^2}.$$
   Evaluating on $k = \xi\omega$ ($0 < \xi < 1$),
   $$\tilde G_R^{00}(\omega, \omega\vec\xi) = -\frac{Z_x \xi^2}{1 - c_s^2\xi^2} + \left[\kappa_E \xi^2 - \frac{g_3^2}{Z_t}\frac{\xi^4}{1 - c_s^2\xi^2}\right]\omega^2.$$
   For $d = 3$ CFT or weakly coupled $d = 4$ UV completions ($\ell = 3$ Leontovich dispersion converges above $M_{\mathrm{UV}}$), positivity for all $\xi \in (0, 1)$ forces:
   $$\kappa_E \ge \frac{g_3^2}{Z_t(1 - c_s^2)} \qquad \Longleftrightarrow \qquad 1 - c_s^2 \ge \frac{g_3^2}{Z_t \kappa_E} > 0,$$
   excluding $\kappa_E = 0$ (and $c_s^2 \to 1^-$) whenever cubic braiding $g_3 \neq 0$ is present. Including 4-derivative terms at $Z_x = 0$, the exact $\omega^2$ and $\omega^4$ coefficients generalize Theorem 1B to $\text{coeff}_{\omega^2} = \kappa_E \xi^2 - (c_4 + g_3^2/Z_t)\xi^4$ and $\text{coeff}_{\omega^4} = (\kappa_{E,t} - \kappa_{E,x}\xi^2)\xi^2 - \frac{(c_4\xi^4 - \frac{1}{2} c_c\xi^2)^2}{Z_t} + \frac{g_3^2\xi^4}{Z_t^2}(a_4 - b_4\xi^2 - c_4\xi^4 + c_c\xi^2)$ (verified over exact `Fraction` in Stage 6).

2. **Decoupling FRW Cubic Galileon Microcausality:**  
   For $\mathcal{L} = c_2 X - \frac{c_3}{\Lambda_3^3} X\Box\phi$ in the decoupling limit on any rolling FRW background with $y \equiv \frac{2 c_3 H \dot{\bar\phi}}{c_2 \Lambda_3^3}$ and $\eta_\phi \equiv \frac{\ddot{\bar\phi}}{H\dot{\bar\phi}}$,
   $$Z_t = c_2(1 + 6 y) > 0, \qquad c_s^2 - 1 = \frac{2 y(\eta_\phi - 1)}{1 + 6 y}.$$
   Requiring $0 \le c_s^2 \le 1$ directly yields $y(\eta_\phi - 1) \le 0$ without invoking flat space: on de Sitter ($\eta_\phi = 0$), the entire $c_2 > 0, y < 0$ branch is superluminal and excluded; on decelerating/tracker backgrounds with $\eta_\phi > 1$ (e.g. $\eta_\phi = \epsilon > 1$), the $y > 0$ branch is superluminal and excluded.

3. **Extended Galileon Cosmology (`1110.3878`):**  
   Breaking exact flat-space Galilean shift symmetry to power laws $K \propto X^p$, $G_3 \propto X^{p + q - 1/2}$ with tracker $H\dot{\bar\phi}^{2q} = \text{const}$ ($\eta_\phi = \frac{\epsilon}{2q}$) gives the exact early-tracker formula (certified in Stage 6):
   $$c_S^2(p, q, \epsilon) = \frac{1 + \bigl(p + q - \frac{1}{2}\bigr)\frac{\epsilon}{q}}{6 q}.$$
   Setting $p = 1, q = \frac{1}{2}$ recovers the excluded Covariant Galileon ($c_S^2 = \frac{1 + 2\epsilon}{3} \in \{\frac{4}{3}, \frac{5}{3}\}$), whereas softening the tracker to $q \ge 1$ (e.g. $(p, q) = (1, 1)$ gives $c_S^2 = \frac{13}{24}$ in matter and $\frac{2}{3}$ in radiation) restores subluminality $c_S^2 \le 1$.

---

## 5. Sources Used (Verified Primary & Frontier ArXiv Sources)

1. N. Arkani-Hamed, H.-C. Cheng, M. A. Luty, S. Mukohyama, *"Ghost Condensation and a Consistent Infrared Modification of Gravity"*, JHEP 05 (2004) 074, [arXiv:hep-th/0312099](https://arxiv.org/abs/hep-th/0312099).
2. C. Deffayet, G. Esposito-Farèse, A. Vikman, *"Covariant Galileon"*, Phys. Rev. D 79, 084003 (2009), [arXiv:0901.1314](https://arxiv.org/abs/0901.1314).
3. A. De Felice, S. Tsujikawa, *"Cosmology of a covariant Galileon field"*, Phys. Rev. Lett. 105, 111301 (2010), [arXiv:1007.2700](https://arxiv.org/abs/1007.2700).
4. C. Deffayet, O. Pujolàs, I. Sawicki, A. Vikman, *"Imperfect Dark Energy from Kinetic Gravity Braiding"*, JCAP 1010, 026 (2010), [arXiv:1008.0048](https://arxiv.org/abs/1008.0048).
5. T. Kobayashi, M. Yamaguchi, J. Yokoyama, *"Generalized G-inflation: Inflation with the most general second-order field equations"*, Prog. Theor. Phys. 126, 511 (2011), [arXiv:1105.5723](https://arxiv.org/abs/1105.5723).
6. A. De Felice, S. Tsujikawa, *"Conditions for the cosmological viability of the most general scalar-tensor theories and their applications to extended Galileon dark energy models"*, JCAP 1202, 007 (2012), [arXiv:1110.3878](https://arxiv.org/abs/1110.3878).
7. P. Creminelli, O. Janssen, L. Senatore, *"Positivity bounds on effective field theories with spontaneously broken Lorentz invariance"*, JHEP 09 (2022) 201, [arXiv:2207.14224](https://arxiv.org/abs/2207.14224).
8. P. Creminelli, M. Delladio, O. Janssen, A. Longo, L. Senatore, *"Non-analyticity of the $S$-matrix with spontaneously broken Lorentz invariance"*, JHEP 06 (2024) 201, [arXiv:2312.08441](https://arxiv.org/abs/2312.08441).
9. L. Hui, A. Nicolis, A. Podo, S. Zhou, *"Microcausality without Lorentz invariance"*, JHEP 07 (2025) 188, [arXiv:2502.04215](https://arxiv.org/abs/2502.04215).
10. P. Creminelli, A. Longo, B. Salehian, A. Zahed, *"Analyticity and positivity of Green's functions without Lorentz"*, [arXiv:2512.10843](https://arxiv.org/abs/2512.10843).
11. M. H. G. Lee, S. Melville, *"Propagator positivity bounds for cosmological correlators"*, [arXiv:2512.20706](https://arxiv.org/abs/2512.20706).
12. S. Melville, *"Amplitude constraints on dark energy"*, [arXiv:2512.25047](https://arxiv.org/abs/2512.25047).
