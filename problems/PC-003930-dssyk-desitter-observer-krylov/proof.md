# Observer-Time Krylov Complexity in the de Sitter Limit of Double-Scaled SYK (PC-003930)

## 1. Problem Statement, Conventions, and Main Results

### 1.1 Exact Problem Setup

Consider the two-dimensional de Sitter Jackiw–Teitelboim ($\mathrm{dS}_2$ JT) limit of sine-dilaton gravity and its microscopic dual, the double-scaled Sachdev–Ye–Kitaev (DSSYK) model, near the upper edge $\theta_{\mathrm{sine}} = \pi - \theta_{\mathrm{dS}}$ ($\theta_{\mathrm{dS}} \ll 1$) of the bounded chord spectrum [Blommaert–Mertens–Papalini 2024; Blommaert et al. 2024; Heller–Papalini–Schuhmann 2025; Heller–Ori–Papalini–Schuhmann–Wang 2025]. In the classical limit $q \to 1^-$, Heller–Ori–Papalini–Schuhmann–Wang (`arXiv:2510.13986`) established that twice $|\log q|$ times the change in DSSYK Krylov spread complexity from $\chi = 0$ equals the change in $-i$ times the holographically renormalized timelike extremal length $L_{\mathrm{dS}}(\chi)$ for a slice anchored at past and future infinity $\mathcal{I}^\pm$ at Milne spatial coordinate $\chi/2$:
$$\Delta \mathcal{C}_{\mathrm{DSSYK}}(\chi) \equiv \lim_{q \to 1^-} 2|\log q|\Bigl[C_K(\chi)_{\pi - \theta_{\mathrm{dS}}} - C_K(0)_{\pi - \theta_{\mathrm{dS}}}\Bigr] = -i\Bigl[L_{\mathrm{dS}}(\chi) - L_{\mathrm{dS}}(0)\Bigr] = 2\log\cosh\!\left(\frac{\theta_{\mathrm{dS}}\,\chi}{2}\right). \tag{1.1}$$

**Questions addressed (PC-003930):**
1. Can this same DSSYK chord/Krylov spread complexity be interpreted as an observer-time observable on one static patch?
2. Identify the microscopic state and Hamiltonian for the observer at the static pole and derive, from the symmetry and the anchoring, the map from Milne translations to that observer's proper-time evolution.
3. Determine which normalized timelike extremal-volume observable within one static patch the microscopic curve measures, if the dictionary exists.
4. Compare the change from its reference value at finite time as well as the asymptotic slope.

### 1.2 Convention Reconciliation Across the Primary Sources

To avoid any factor-of-$\theta_{\mathrm{dS}}$, factor-of-$2$, or radius-$l_{\mathrm{dS}}$ ambiguity between `arXiv:2510.13986` and `arXiv:2508.10093` (Mohan–Sybesma, *Phys. Rev. D* 113, L121902 (2026)), we fix all coordinates explicitly:

- **Sine-dilaton dS JT limit (`arXiv:2510.13986`, Eq. (11), radius $l_{\mathrm{dS}} = 1$):** Expanding the Lorentzian sine-dilaton solution $ds^2 = -(2\cos\theta_{\mathrm{sine}} - 2\cos\Phi_{\mathrm{sine}})\,dt^2 + (2\cos\theta_{\mathrm{sine}} - 2\cos\Phi_{\mathrm{sine}})^{-1} d\Phi_{\mathrm{sine}}^2$ around $\Phi_{\mathrm{sine}} = \pi - \Phi_{\mathrm{dS}}$ and $\theta_{\mathrm{sine}} = \pi - \theta_{\mathrm{dS}}$ with $\Phi_{\mathrm{dS}}, \theta_{\mathrm{dS}} \ll 1$ gives
  $$ds^2 = -(\theta_{\mathrm{dS}}^2 - \Phi_{\mathrm{dS}}^2)\,dt^2 + \frac{d\Phi_{\mathrm{dS}}^2}{\theta_{\mathrm{dS}}^2 - \Phi_{\mathrm{dS}}^2}. \tag{1.2}$$
  We drop the $\mathrm{dS}$ subscript on $\theta \equiv \theta_{\mathrm{dS}}$ and $\Phi \equiv \Phi_{\mathrm{dS}}$ whenever no confusion with $\theta_{\mathrm{sine}} = \pi - \theta$ can arise.
- **Dimensionless static and Milne coordinates:** Define $r = \Phi/\theta$ (or $\tau = \theta/\Phi = 1/r$) and $w = \theta t$:
  - **Static patch** ($|r| < 1$, i.e. $|\Phi| < \theta$; setting $r = \cos\phi$ with $\phi \in (0, \pi)$ and $t_s = w = \theta t$):
    $$ds_{\mathrm{static}}^2 = -(1 - r^2)\,dt_s^2 + \frac{dr^2}{1 - r^2} = -\sin^2\phi\,dt_s^2 + d\phi^2. \tag{1.3}$$
    The **static pole** (inertial observer worldline, pode) sits at $r = 0$ ($\phi = \pi/2$, $\Phi = 0$, $\Phi_{\mathrm{sine}} = \pi$), where $ds^2|_{r=0} = -dt_s^2$; hence $t_s$ is the observer's **proper time** (restoring general de Sitter radius $l_{\mathrm{dS}}$, $ds^2 = -(1 - r^2/l_{\mathrm{dS}}^2)\,dt_s^2 + (1 - r^2/l_{\mathrm{dS}}^2)^{-1} dr^2$ with proper time $t_s = l_{\mathrm{dS}} w$). The **cosmological horizons** sit at $r = \pm 1$ ($\phi = 0, \pi$, $\Phi = \pm\theta$).
  - **Future and past Milne patches** ($r = \cosh\tau_M > 1$, i.e. $\Phi > \theta$, $\tau_M \in (0, \infty)$):
    $$ds_{\mathrm{Milne}}^2 = -d\tau_M^2 + \sinh^2(\tau_M)\,dw^2 = -d\tau_M^2 + \theta^2\sinh^2(\tau_M)\,dt^2. \tag{1.4}$$
- **Clarifying the two notations for $\chi$ in `arXiv:2510.13986`:** In Eq. (15), Eq. (19), Eq. (20), and Appendix B of `arXiv:2510.13986`, $\chi$ denotes the unrescaled DSSYK/Schwarzschild boundary coordinate (so $w_0 = \theta\chi$, anchoring is at $t_F = t_P = \chi/2 \iff w_F = w_P = \theta\chi/2$, and $-i\Delta L_{\mathrm{dS}}(\chi) = 2\log\cosh(\theta\chi/2)$). In Eq. (12) and Footnote 47 of `arXiv:2510.13986`, the symbol $\chi$ instead denotes the dimensionless Milne coordinate $\tilde{\chi} \equiv w = \theta t$ (so anchoring is at $\tilde{\chi}_F = \tilde{\chi}_P = \tilde{\chi}/2$ and $-i\Delta L_{\mathrm{dS}}(\tilde{\chi}) = 2\log\cosh(\tilde{\chi}/2)$). We state all results explicitly in **both** conventions.

### 1.3 Summary of the Complete Resolution (Sharp Dichotomy)

The problem admits a sharp, unconditional two-part resolution:

1. **Microscopic observer-time interpretation (YES — exact at all $q \in (0,1)$, and canonically realized on phase space as $q \to 1^-$):**
   - **Theorem 1 (Microscopic Static-Pole State and Hamiltonian):** In the DSSYK chord Hilbert space $\mathcal{H}_{\mathrm{chord}} = \operatorname{span}\{\ket{n}\}_{n=0}^\infty$, the unitary chord-parity involution $\hat{\Pi} = (-1)^{\hat{n}}$ satisfies $\hat{\Pi}\hat{T}_{\mathrm{DSSYK}}\hat{\Pi} = -\hat{T}_{\mathrm{DSSYK}}$, $\hat{\Pi}\ket{0} = \ket{0}$, and $\hat{\Pi}\hat{n}\hat{\Pi} = \hat{n}$. Defining the proper-time observer Hamiltonian and state at fixed saddle $\theta_{\mathrm{dS}}$ by
     $$\hat{H}_{\mathrm{obs}} = -\frac{1}{\sin\theta_{\mathrm{dS}}}\,\hat{T}_{\mathrm{DSSYK}} \;\xrightarrow{\theta_{\mathrm{dS}}\ll 1}\; -\frac{1}{\theta_{\mathrm{dS}}}\,\hat{T}_{\mathrm{DSSYK}}, \qquad \ket{\Psi_{\mathrm{obs}}(t_s)} = Z_{\beta_{\mathrm{obs}}}^{-1/2}\,e^{-i\hat{H}_{\mathrm{obs}}(t_s - i\beta_{\mathrm{obs}}/2)}\ket{0}, \tag{1.5}$$
     with **positive** inverse temperature $\beta_{\mathrm{obs}} = -\sin(\theta_{\mathrm{dS}})\,\beta(\pi - \theta_{\mathrm{dS}}) = 2\pi - 4\theta_{\mathrm{dS}} \to 2\pi = \beta_{\mathrm{GH}}$ (the static-pole Gibbons–Hawking inverse temperature for $l_{\mathrm{dS}} = 1$), maps the upper spectral edge $\theta_{\mathrm{sine}} \approx \pi$ to a stable, positive-temperature lower-edge ensemble, preserves the chord/Krylov basis $\{\ket{n}\}$ and Krylov operator $\hat{K} = \hat{n} = \hat{L}_{\mathrm{eff}}/(2|\log q|)$ **exactly**, and satisfies
     $$C_K^{\mathrm{obs}}(t_s) = \bra{\Psi_{\mathrm{obs}}(t_s)}\hat{n}\ket{\Psi_{\mathrm{obs}}(t_s)} = C_K(\chi)_{\beta(\pi - \theta_{\mathrm{dS}})} \qquad \forall\, q \in (0,1),\; \forall\, t_s \in \mathbb{R}. \tag{1.6}$$
     Furthermore, on the full sine-dilaton phase space (for arbitrary $\theta_{\mathrm{dS}} \in (0,\pi)$, without fixing a saddle), the exact state-independent canonical conjugate to the static-pole proper time $t_{\mathrm{pode}} = 2\sin(\theta_{\mathrm{dS}}/2)\,t$ is
     $$H_{\mathrm{pode}} = -\frac{\sin(\theta_{\mathrm{dS}}/2)}{|\log q|} = -\sqrt{\frac{E_{\max} - H_{\mathrm{grav}}}{|\log q|}}, \qquad \omega = dt \wedge dH_{\mathrm{grav}} = dt_{\mathrm{pode}} \wedge dH_{\mathrm{pode}}, \tag{1.7}$$
     whose positive-sign quantum operator $\hat{H}_{\mathrm{obs}}^{\mathrm{can}} = +\sqrt{(E_{\max} - \hat{T}_{\mathrm{DSSYK}})/|\log q|}$ (at $\beta_{\mathrm{pode}} = (2\pi - 4\theta_{\mathrm{dS}})/\cos(\theta_{\mathrm{dS}}/2) \to 2\pi$) generates the **same** classical curve $2\log\cosh(t_s/2) - 2\log\sin\theta_{\mathrm{dS}}$ as $q \to 1^-$, while breaking chord tridiagonality at $O(|\log q|)$ (unlike $\hat{H}_{\mathrm{obs}}$).

2. **Symmetry and anchoring derivation of the clock map:**
   - **Theorem 2 ($\mathrm{SO}(1,2)$ Identity and Anchoring Map):** In $\mathbb{R}^{1,2}$ embedding space ($-X_0^2 + X_1^2 + X_2^2 = 1$), the Milne spatial translation generator and the static-patch proper-time generator are the **strictly identical** Killing vector $K = X_1\partial_{X_0} + X_0\partial_{X_1} \in \mathfrak{so}(1,2)$ (not merely conjugate): $K = +\partial_{w_F}$ on the future Milne patch, $K = -\partial_{w_P}$ on the past Milne patch, $K = +\partial_{t_s}$ on the right static patch with $g(K,K)|_{r=0} = -1$, and $K = +\partial_{u_F}$ (resp. $+\partial_{v_P}$) on $\mathcal{H}^+$ (resp. $\mathcal{H}^-$). Global $e^{sK}$-invariance identifies symmetric $\mathcal{I}^\pm$ anchoring $(w_P, w_F) = (w_0/2, w_0/2)$ with a single-sided boost $e^{w_0 K}$ on the future endpoint, and symmetric static-patch anchoring $(t_P, t_F) = (-\tau/2, +\tau/2)$ (or $(0, \tau)$) with $e^{\tau K}$. Combined with the exact analytic continuation $\tau_M = i\phi$, $w_F = t_F - i\pi/2$, $w_P = -t_P - i\pi/2$ (which gives $w_F + w_P = (t_F - t_P) - i\pi$), this uniquely fixes the clock map:
     $$\tau \equiv \Delta t_s = w_0 = \theta_{\mathrm{dS}}\,\chi = \frac{2\pi}{|\beta_{\mathrm{dS}}|}\,\chi \qquad (\text{dimensionless Milne }\tilde{\chi}:\;\tau = \tilde{\chi};\;\text{general }l_{\mathrm{dS}}:\;\tau = l_{\mathrm{dS}}\theta_{\mathrm{dS}}\chi), \tag{1.8}$$
     yielding the microscopic observer-time curve $\Delta\mathcal{C}_{\mathrm{DSSYK}}(\tau) = 2\log\cosh(\tau/2)$.

3. **In-patch timelike extremal-volume dictionary (NO at finite time; EXACT match of asymptotic slope):**
   - **Theorem 3 (Unconditional Finite-Time No-Go for Bare Geodesics in One Static Patch):** In $\mathrm{dS}_2$ ($d = 1$), **no** normalized bare (undressed) timelike extremal length anchored at any pair of points $(P_0, F_0)$ in the closed right static patch $\overline{\mathcal{P}}_R = \{X \in \mathrm{dS}_2 : |X_2| \le 1,\, X_1 \ge |X_0|\}$ and evolved by $e^{\tau K}$ can match $\Delta\mathcal{C}_{\mathrm{DSSYK}}(\tau) = 2\log\cosh(\tau/2)$ at finite $\tau$—not even on any open interval, for any positive normalization constant $c > 0$, nor in any cutoff limit inside $\overline{\mathcal{P}}_R$. Moreover, splitting the $\mathcal{I}^\pm$-anchored extremal slice at the cosmological horizons $r = 1$ yields the **exact decomposition**
     $$-i\,L_{\mathrm{static\text{-}seg}}(\tau) = |\tau|, \qquad \Delta(-i\,L_{\mathrm{Milne,ren}})(\tau) = 2\log\cosh\!\left(\frac{\tau}{2}\right) - |\tau| = -2\log 2 + 2\log(1 + e^{-|\tau|}), \tag{1.9}$$
     proving that the entire nonlinear finite-time profile (both the quadratic onset $\frac{1}{4}\tau^2$ and the permanent asymptotic offset $-2\log 2$) resides in the **Milne patches outside the cosmological horizon**, whereas the segment inside the static patch is strictly linear $|\tau|$.
   - **Theorem 4 (Complete Classification of In-Patch Candidates, $d \to 1^+$ Collapse, Dilaton Dressing, and Abel-Inversion Uniqueness):**
     Every natural in-patch timelike extremal-volume observable, once normalized to its asymptotic growth rate, matches the **exact asymptotic slope** $\lim_{\tau \to \infty} \frac{d}{d\tau}\Delta\mathcal{C}_{\mathrm{DSSYK}}(\tau) = 1$ (equivalently $2\pi T_{\mathrm{GH}} = 1/l_{\mathrm{dS}}$ in observer proper time, or $\theta_{\mathrm{dS}}$ in $\chi$), **but every single one differs strictly from $2\log\cosh(\tau/2)$ at finite $\tau$:**
     - **Static-pole observer anchoring ($d = 1$ and $d \to 1^+$ limit of Mohan–Sybesma `arXiv:2508.10093` Sec. II):** $\Delta\mathcal{V}_{\mathrm{pole,norm}}(\tau) = |\tau|$ (the unique geodesic is the pole $r \equiv 0$, and the $d \to 1^+$ continuation collapses pointwise to $|\tau|$ for all $\tau \ge 0$); linear rather than quadratic at small $\tau$, with permanent excess $+2\log 2$ at large $\tau$.
     - **Cosmological-horizon anchoring ($d = 1$ Mohan–Sybesma Sec. III):** Under the null-ray horizon map $u_F = -v_P = \tau/2$, $-i L_{\mathcal{H}}(\tau) = 2\operatorname{arsinh}(e^{\tau/2})$, so $\Delta\mathcal{V}_{\mathcal{H}}(\tau) = 2\operatorname{arsinh}(e^{\tau/2}) - 2\operatorname{arsinh}(1)$ (not even in $\tau$, nonzero slope $1/\sqrt{2}$ at $\tau = 0$, permanent excess $2\log\frac{4}{1+\sqrt{2}} \approx +1.009842$; referenced to the bifurcation point $\tau \to -\infty$, excess $+4\log 2$). Under the geodesic-intersection map $u_F^{\mathrm{geo}} = -v_P^{\mathrm{geo}} = \log\sinh(|\tau|/2)$, it reduces identically to $|\tau|$.
     - **Stretched-horizon / constant-$r_0$ anchoring ($0 < r_0 < 1$):** $\Delta\mathcal{V}_{r_0}(\tau) = 2\operatorname{arsinh}(\sqrt{1 - r_0^2}\sinh(|\tau|/2))$; linear $\sqrt{1 - r_0^2}|\tau|$ at small $\tau$; asymptotic constant $\log(1 - r_0^2)$ matches $-2\log 2$ uniquely at $r_0 = \sqrt{3}/2$, yet still disagrees strictly at every finite $\tau \neq 0$.
     - **JT-dilaton-dressed observer anchoring ($W(r) = \Phi_{\mathrm{dS}}/\theta_{\mathrm{dS}} = r$, identical to $d = 2$ Mohan–Sybesma Sec. II):** Smooth, even, and quadratic at small $\tau$, yet strictly steeper: $\Delta\mathcal{V}_{\Phi,\mathrm{obs}}^{\mathrm{norm}}(\tau) = \frac{1}{\pi}\tau^2 + O(\tau^4) \neq \frac{1}{4}\tau^2 + O(\tau^4)$, with exact closed-form asymptotic offset $\lim_{\tau\to\infty}[\Delta\mathcal{V}_{\Phi,\mathrm{obs}}^{\mathrm{norm}}(\tau) - \tau] = 2\log(1 + \sqrt{2}) - 2\sqrt{2}$ and permanent positive excess $2\log(2 + 2\sqrt{2}) - 2\sqrt{2} \approx +0.320614$ over $2\log\cosh(\tau/2)$. Higher reductions $W(r) = r^{d-1}$ scale as $\tau^d$ at small $\tau$.
     - **Abel-inversion uniqueness theorem:** An observer-anchored weighted functional $i\int W(r)\sqrt{f\dot{t}_s^2 - \dot{r}^2/f}\,d\lambda$ reproduces $2\log\cosh(\tau/2)$ if and only if $r^*(u) = \frac{2}{\pi}\int_0^u \frac{\arcsin s}{s\sqrt{1 - s^2}}\,ds$ for $u = W(r)\sqrt{1 - r^2}$, a non-elementary transcendental weight with accumulation surface at $r_a^{\mathrm{Abel}} = \tanh(4G/\pi) \approx 0.823064$ ($G$ = Catalan's constant), proving that no geometric or dilaton-dressed volume of dS JT gravity matches $\Delta\mathcal{C}_{\mathrm{DSSYK}}(\tau)$ at finite time.

---

## 2. Proof of Theorem 1: Microscopic State and Hamiltonian for the Static-Pole Observer

### 2.1 DSSYK Chord Space and Upper-Edge Spectral Reflection

In the chord Hilbert space $\mathcal{H}_{\mathrm{chord}} = \operatorname{span}\{\ket{n} : n \in \mathbb{N}_0\}$ with $\langle m | n \rangle = \delta_{mn}$, the sine-dilaton gravitational Hamiltonian equals the symmetric tridiagonal DSSYK transfer matrix (`arXiv:2412.17785`, Eq. (5) & SM1; `arXiv:2510.13986`, Eq. (4)):
$$\hat{T}_{\mathrm{DSSYK}}\ket{n} = b_{n+1}\ket{n+1} + b_n\ket{n-1}, \qquad b_n = -\frac{1}{2}\sqrt{\frac{1 - q^{2n}}{2|\log q|(1 - q^2)}} \quad (n \ge 1,\; b_0 = 0). \tag{2.1}$$
Its continuous spectrum is parametrized by $\theta_{\mathrm{sine}} \in (0, \pi)$ with exact eigenvalues and orthonormalized continuous $q$-Hermite eigenfunctions
$$E(\theta_{\mathrm{sine}}) = -E_{\max}\cos\theta_{\mathrm{sine}}, \qquad E_{\max} = \frac{1}{\sqrt{2|\log q|(1 - q^2)}} \xrightarrow{q\to 1^-} \frac{1}{2|\log q|}, \tag{2.2}$$
$$\langle n | \theta_{\mathrm{sine}} \rangle = \frac{H_n(\cos\theta_{\mathrm{sine}} \mid q^2)}{\sqrt{(q^2; q^2)_n}}, \qquad \int_0^\pi \frac{d\theta_{\mathrm{sine}}}{2\pi}\,\rho(\theta_{\mathrm{sine}})\,\langle m|\theta_{\mathrm{sine}}\rangle\langle\theta_{\mathrm{sine}}|n\rangle = \delta_{mn}, \tag{2.3}$$
where $\rho(\theta_{\mathrm{sine}}) = (q^2, e^{\pm 2i\theta_{\mathrm{sine}}}; q^2)_\infty$ is the DSSYK spectral density, satisfying exact reflection symmetry $\rho(\pi - \theta_{\mathrm{dS}}) = \rho(\theta_{\mathrm{dS}})$ and classical entropy
$$S(\theta_{\mathrm{sine}}) = S_0 + \frac{\theta_{\mathrm{sine}}(\pi - \theta_{\mathrm{sine}})}{|\log q|} = S_0 + \frac{\pi\theta_{\mathrm{dS}} - \theta_{\mathrm{dS}}^2}{|\log q|}. \tag{2.4}$$
At inverse temperature $\beta$, the Hartle–Hawking / Krylov state evolved from the zero-chord reference state $\ket{0}$ is (`arXiv:2510.13986`, Eq. (A1)–(A3))
$$\ket{\psi(\chi)}_\beta = Z_\beta^{-1/2}\,e^{-i\hat{T}_{\mathrm{DSSYK}}(\chi - i\beta/2)}\ket{0}, \qquad C_K(\chi)_\beta = \bra{\psi(\chi)_\beta}\hat{n}\ket{\psi(\chi)_\beta}, \tag{2.5}$$
where the Krylov basis generated by repeated action of $\hat{T}_{\mathrm{DSSYK}}$ on $\ket{0}$ coincides identically with the chord basis $\{\ket{n}\}$ and $\hat{L}_{\mathrm{eff}} = 2|\log q|\,\hat{n}$.

Near the upper spectral edge $\theta_{\mathrm{sine}} = \pi - \theta_{\mathrm{dS}}$ ($\theta_{\mathrm{dS}} \in (0, \pi/2)$), the saddle-point relation $\beta(\theta_{\mathrm{sine}}) = \frac{dS}{dE} = \frac{2\pi - 4\theta_{\mathrm{sine}}}{\sin\theta_{\mathrm{sine}}}$ yields the **negative** DSSYK inverse temperature
$$\beta_{\mathrm{dS}} \equiv \beta(\pi - \theta_{\mathrm{dS}}) = -\frac{2\pi - 4\theta_{\mathrm{dS}}}{\sin\theta_{\mathrm{dS}}} = -\frac{2\pi}{\theta_{\mathrm{dS}}} + 4 + O(\theta_{\mathrm{dS}}) < 0. \tag{2.6}$$
Because the DSSYK spectrum $[-E_{\max}, +E_{\max}]$ is bounded, $e^{-\beta_{\mathrm{dS}}\hat{T}_{\mathrm{DSSYK}}}$ is strictly convergent at every $q \in (0, 1)$, and its saddle-point free-energy exponent $F(\theta') = S(\pi - \theta') - \beta_{\mathrm{dS}} E(\pi - \theta')$ has a **strict local maximum** at $\theta' = \theta_{\mathrm{dS}}$:
$$F'(\theta_{\mathrm{dS}}) = 0, \qquad F''(\theta_{\mathrm{dS}}) = -\frac{(\pi - 2\theta_{\mathrm{dS}})\cot\theta_{\mathrm{dS}} + 2}{|\log q|} \xrightarrow{\theta_{\mathrm{dS}}\ll 1} -\frac{\pi}{|\log q|\,\theta_{\mathrm{dS}}} < 0. \tag{2.7}$$
In the classical limit $q \to 1^-$, the saddle point evaluates `arXiv:2412.17785` Eq. (4) and `arXiv:2510.13986` Eq. (16) to
$$\lim_{q\to 1^-} 2|\log q|\,C_K(\chi)_{\beta_{\mathrm{dS}}} = 2\log\cosh\!\left(\frac{\chi\sin\theta_{\mathrm{dS}}}{2}\right) - 2\log(\sin\theta_{\mathrm{dS}}) \;\xrightarrow{\theta_{\mathrm{dS}}\ll 1}\; 2\log\cosh\!\left(\frac{\theta_{\mathrm{dS}}\chi}{2}\right) - 2\log\theta_{\mathrm{dS}}. \tag{2.8}$$

### 2.2 Exact Fixed-Saddle Observer Hamiltonian and State (All $q \in (0,1)$)

Introduce the unitary **chord-parity involution** on $\mathcal{H}_{\mathrm{chord}}$:
$$\hat{\Pi} \equiv (-1)^{\hat{n}} = \sum_{n=0}^\infty (-1)^n \ket{n}\bra{n}, \qquad \hat{\Pi}^\dagger = \hat{\Pi}, \qquad \hat{\Pi}^2 = \mathbf{1}. \tag{2.9}$$
Because $\hat{T}_{\mathrm{DSSYK}}$ strictly changes chord number by $\Delta n = \pm 1$ (zero diagonal entries), it anticommutes with $\hat{\Pi}$:
$$\hat{\Pi}\,\hat{T}_{\mathrm{DSSYK}}\,\hat{\Pi} = -\hat{T}_{\mathrm{DSSYK}}, \qquad \hat{\Pi}\ket{0} = \ket{0}, \qquad \hat{\Pi}\,\hat{n}\,\hat{\Pi} = \hat{n}. \tag{2.10}$$
Moreover, in the orthonormal chord basis $\hat{T}_{\mathrm{DSSYK}}$ is real symmetric, so complex conjugation $\mathcal{K}$ in the $\{\ket{n}\}$ basis satisfies $\mathcal{K}\hat{T}_{\mathrm{DSSYK}}\mathcal{K} = \hat{T}_{\mathrm{DSSYK}}$ and $\mathcal{K}\ket{0} = \ket{0}$, giving $C_K(-\chi)_\beta = C_K(\chi)_\beta$.

Now define the **static-pole observer Hamiltonian** (at fixed horizon parameter $\theta_{\mathrm{dS}}$, where the static-pole proper time vs. DSSYK coordinate is $t_s = \sin(\theta_{\mathrm{dS}})\,\chi$ in the effective/fake-temperature frame, reducing to $t_s = \theta_{\mathrm{dS}}\,\chi$ in the dS JT limit $\theta_{\mathrm{dS}} \ll 1$; see Section 3):
$$\hat{H}_{\mathrm{obs}} \equiv -\frac{1}{\sin\theta_{\mathrm{dS}}}\,\hat{T}_{\mathrm{DSSYK}} = \frac{1}{\sin\theta_{\mathrm{dS}}}\,\hat{\Pi}\,\hat{T}_{\mathrm{DSSYK}}\,\hat{\Pi} \;\xrightarrow{\theta_{\mathrm{dS}}\ll 1}\; -\frac{1}{\theta_{\mathrm{dS}}}\,\hat{T}_{\mathrm{DSSYK}}, \tag{2.11}$$
together with the **positive** observer inverse temperature
$$\beta_{\mathrm{obs}} \equiv -\sin(\theta_{\mathrm{dS}})\,\beta_{\mathrm{dS}} = 2\pi - 4\theta_{\mathrm{dS}} \;\xrightarrow{\theta_{\mathrm{dS}}\ll 1}\; 2\pi = \beta_{\mathrm{GH}}, \tag{2.12}$$
and the **observer proper-time state**
$$\ket{\Psi_{\mathrm{obs}}(t_s)} \equiv Z_{\beta_{\mathrm{obs}}}^{-1/2}\,e^{-i\hat{H}_{\mathrm{obs}}(t_s - i\beta_{\mathrm{obs}}/2)}\ket{0}. \tag{2.13}$$

**Proof of Exact Equivalence (All $q \in (0,1)$):**
1. *Exact identity of states up to time-reversal and $\hat{\Pi}$:* Substituting $\hat{H}_{\mathrm{obs}} = -\frac{1}{\sin\theta_{\mathrm{dS}}}\hat{T}_{\mathrm{DSSYK}}$, $t_s = \sin(\theta_{\mathrm{dS}})\,\chi$, and $\beta_{\mathrm{obs}} = -\sin(\theta_{\mathrm{dS}})\,\beta_{\mathrm{dS}}$ directly into the evolution exponent gives
   $$-i\hat{H}_{\mathrm{obs}}\!\left(t_s - i\frac{\beta_{\mathrm{obs}}}{2}\right) = -i\hat{H}_{\mathrm{obs}} t_s - \frac{\beta_{\mathrm{obs}}}{2}\hat{H}_{\mathrm{obs}} = +i\hat{T}_{\mathrm{DSSYK}}\chi - \frac{\beta_{\mathrm{dS}}}{2}\hat{T}_{\mathrm{DSSYK}} = -i\hat{T}_{\mathrm{DSSYK}}(-\chi) - \frac{\beta_{\mathrm{dS}}}{2}\hat{T}_{\mathrm{DSSYK}}.$$
   Therefore, using $\mathcal{K}\hat{T}_{\mathrm{DSSYK}}\mathcal{K} = \hat{T}_{\mathrm{DSSYK}}$ and $\hat{\Pi}\hat{T}_{\mathrm{DSSYK}}\hat{\Pi} = -\hat{T}_{\mathrm{DSSYK}}$ with $\hat{\Pi}\ket{0} = \mathcal{K}\ket{0} = \ket{0}$,
   $$\ket{\Psi_{\mathrm{obs}}(t_s)} = \ket{\psi(-\chi)}_{\beta_{\mathrm{dS}}} = \mathcal{K}\ket{\psi(\chi)}_{\beta_{\mathrm{dS}}}, \qquad \hat{\Pi}\ket{\Psi_{\mathrm{obs}}(t_s)} = Z_{|\beta_{\mathrm{dS}}|}^{-1/2}\,e^{-i\hat{T}_{\mathrm{DSSYK}}(\chi - i|\beta_{\mathrm{dS}}|/2)}\ket{0} = \ket{\psi(\chi)}_{|\beta_{\mathrm{dS}}|}. \tag{2.14}$$
   Both identities are exact, and in particular $Z_{\beta_{\mathrm{obs}}}^{\mathrm{obs}} = \bra{0}e^{-\beta_{\mathrm{obs}}\hat{H}_{\mathrm{obs}}}\ket{0} = \bra{0}e^{-\beta_{\mathrm{dS}}\hat{T}_{\mathrm{DSSYK}}}\ket{0} = Z_{\beta_{\mathrm{dS}}} = Z_{|\beta_{\mathrm{dS}}|}$.
2. *Exact preservation of the Krylov basis and Krylov operator:* Since $\hat{H}_{\mathrm{obs}} = -\sin(\theta_{\mathrm{dS}})^{-1}\hat{T}_{\mathrm{DSSYK}}$ is a nonzero real scalar multiple of $\hat{T}_{\mathrm{DSSYK}}$, the Lanczos algorithm applied to $(\hat{H}_{\mathrm{obs}}, \ket{0})$ produces the orthonormal Krylov basis $\ket{K_n^{\mathrm{obs}}} = (-1)^n\ket{n}$ (with Lanczos coefficients $b_n^{\mathrm{obs}} = |b_n|/\sin\theta_{\mathrm{dS}}$ and $a_n^{\mathrm{obs}} = 0$). Hence the Krylov operator is strictly unchanged:
   $$\hat{K}^{\mathrm{obs}} = \sum_{n=0}^\infty n\,\ket{K_n^{\mathrm{obs}}}\bra{K_n^{\mathrm{obs}}} = \sum_{n=0}^\infty n\,\ket{n}\bra{n} = \hat{n} = \frac{\hat{L}_{\mathrm{eff}}}{2|\log q|}. \tag{2.15}$$
3. *Exact identity of Krylov spread complexity:* Since $|\langle n | \mathcal{K}\psi \rangle|^2 = |\langle n | \psi \rangle|^2$,
   $$C_K^{\mathrm{obs}}(t_s) = \bra{\Psi_{\mathrm{obs}}(t_s)}\hat{n}\ket{\Psi_{\mathrm{obs}}(t_s)} = \bra{\psi(\chi)_{\beta_{\mathrm{dS}}}}\hat{n}\ket{\psi(\chi)_{\beta_{\mathrm{dS}}}} = C_K(\chi)_{\beta_{\mathrm{dS}}} \qquad \forall\, q \in (0,1),\;\forall\, t_s \in \mathbb{R}. \tag{2.16}$$
4. *Lower-edge positive-temperature thermodynamics:* Under $\hat{H}_{\mathrm{obs}}$, the spectrum is $E_{\mathrm{obs}}(\theta_{\mathrm{dS}}) = -E(\pi - \theta_{\mathrm{dS}})/\sin\theta_{\mathrm{dS}} = -\frac{E_{\max}\cos\theta_{\mathrm{dS}}}{\sin\theta_{\mathrm{dS}}}$ (with $\theta_{\mathrm{dS}} \ll 1$ now at the **bottom** of the spectrum, $E_{\mathrm{obs}} \approx -E_{\max}/\theta_{\mathrm{dS}} + \frac{\theta_{\mathrm{dS}}}{4|\log q|}$), and $\beta_{\mathrm{obs}} = 2\pi - 4\theta_{\mathrm{dS}} \to 2\pi = \beta_{\mathrm{GH}} > 0$ is the exact Gibbons–Hawking inverse temperature at the static pole.
5. *SYK fermion realization:* Following `arXiv:2412.17785` Sec. SM4, all disorder-averaged moments of $H_{\mathrm{obs}}^{\mathrm{SYK}} = -\frac{1}{\sin\theta_{\mathrm{dS}}} H_{\mathrm{SYK}}$ in the infinite-temperature reference state $\ket{\Omega} = \mathcal{N}^{-1/2}\sum_E\ket{E}$ coincide with $\bra{0}\hat{H}_{\mathrm{obs}}^{2k}\ket{0}$, so the disorder-averaged SYK microscopic problem is $\ket{\Psi_{\mathrm{obs}}^{\mathrm{SYK}}(t_s)} = Z_{\beta_{\mathrm{obs}}}^{-1/2}\,e^{-i H_{\mathrm{obs}}^{\mathrm{SYK}}(t_s - i\beta_{\mathrm{obs}}/2)}\ket{\Omega}$.

### 2.3 State-Independent Canonical Proper-Time Hamiltonian on Full Sine-Dilaton Phase Space

A natural question is whether one can construct a **state-independent** (i.e., $\theta_{\mathrm{dS}}$-independent) Hamiltonian generating the static-pole observer's proper time across the entire phase space. Remarkably, sine-dilaton gravity admits an **exact** closed-form symplectic transformation for all $\theta_{\mathrm{dS}} \in (0, \pi)$:

Along the static pole $\Phi_{\mathrm{sine}} = \pi$ of the full Lorentzian sine-dilaton metric (`arXiv:2510.13986`, Eq. (9); `arXiv:2404.03535`, Sec. 6.1),
$$ds^2\big|_{\Phi_{\mathrm{sine}}=\pi} = -\bigl(2\cos(\pi - \theta_{\mathrm{dS}}) - 2\cos\pi\bigr)\,dt^2 = -(2 - 2\cos\theta_{\mathrm{dS}})\,dt^2 = -4\sin^2\!\left(\frac{\theta_{\mathrm{dS}}}{2}\right) dt^2. \tag{2.17}$$
Thus the exact proper time of the inertial observer at the static pole $\Phi_{\mathrm{sine}} = \pi$ is
$$t_{\mathrm{pode}} = 2\sin\!\left(\frac{\theta_{\mathrm{dS}}}{2}\right) t \;\xrightarrow{\theta_{\mathrm{dS}}\ll 1}\; \theta_{\mathrm{dS}}\,t = t_s. \tag{2.18}$$
Now rewrite the classical sine-dilaton symplectic 2-form $\omega = dt \wedge dH_{\mathrm{grav}}$ with $H_{\mathrm{grav}} = -\frac{\cos(\pi - \theta_{\mathrm{dS}})}{2|\log q|} = +\frac{\cos\theta_{\mathrm{dS}}}{2|\log q|}$ and $E_{\max} = \frac{1}{2|\log q|}$:
$$dH_{\mathrm{grav}} = -\frac{\sin\theta_{\mathrm{dS}}}{2|\log q|}\,d\theta_{\mathrm{dS}} = -\frac{2\sin(\theta_{\mathrm{dS}}/2)\cos(\theta_{\mathrm{dS}}/2)}{2|\log q|}\,d\theta_{\mathrm{dS}} = 2\sin\!\left(\frac{\theta_{\mathrm{dS}}}{2}\right) d\!\left(-\frac{\sin(\theta_{\mathrm{dS}}/2)}{|\log q|}\right). \tag{2.19}$$
Since $d\theta_{\mathrm{dS}} \wedge d\theta_{\mathrm{dS}} = 0$, we obtain the **exact** canonical identity valid for all $\theta_{\mathrm{dS}} \in (0, \pi)$:
$$\omega = dt \wedge dH_{\mathrm{grav}} = dt_{\mathrm{pode}} \wedge dH_{\mathrm{pode}}, \qquad H_{\mathrm{pode}} \equiv -\frac{\sin(\theta_{\mathrm{dS}}/2)}{|\log q|} = -\sqrt{\frac{E_{\max} - H_{\mathrm{grav}}}{|\log q|}}. \tag{2.20}$$
Let us verify its physical properties:
1. **Exact de Sitter first law:** In the dS JT limit $\theta_{\mathrm{dS}} \ll 1$, $H_{\mathrm{pode}} = -\frac{\theta_{\mathrm{dS}}}{2|\log q|} = -\frac{\Phi_h}{2|\log q|}$ and $S_{\mathrm{dS}} = S_0 + \frac{\pi\theta_{\mathrm{dS}}}{|\log q|}$, giving
   $$\frac{dS_{\mathrm{dS}}}{dH_{\mathrm{pode}}} = -2\pi = -\beta_{\mathrm{GH}}, \qquad \text{or for }\; H_{\mathrm{obs}}^{\mathrm{can}} \equiv -H_{\mathrm{pode}} = +\sqrt{\frac{E_{\max} - H_{\mathrm{grav}}}{|\log q|}}:\;\; \frac{dS_{\mathrm{dS}}}{dH_{\mathrm{obs}}^{\mathrm{can}}} = +2\pi = \beta_{\mathrm{GH}}, \tag{2.21}$$
   precisely matching the Gibbons–Hawking / static-patch observer first law (negative $dS/dE_{\mathrm{bulk}}$ for $H_{\mathrm{pode}}$, positive $dS/dE_{\mathrm{obs}}$ for the observer clock energy $H_{\mathrm{obs}}^{\mathrm{can}}$). At finite $\theta_{\mathrm{dS}}$, the proper surface gravity at the cosmological horizon is $\kappa_{\mathrm{pode}} = \frac{\sin\theta_{\mathrm{dS}}}{2\sin(\theta_{\mathrm{dS}}/2)} = \cos(\theta_{\mathrm{dS}}/2)$, giving proper Gibbons–Hawking inverse temperature $\beta_{\mathrm{GH}}^{\mathrm{pode}} = \frac{2\pi}{\cos(\theta_{\mathrm{dS}}/2)}$ and true DSSYK saddle inverse temperature $\beta_{\mathrm{pode}} = \frac{2\pi - 4\theta_{\mathrm{dS}}}{\cos(\theta_{\mathrm{dS}}/2)} \to 2\pi$.
2. **Exact classical coincidence ($q \to 1^-$) vs. finite-$q$ Krylov distinction:** Promoting $H_{\mathrm{obs}}^{\mathrm{can}}$ to the positive self-adjoint operator $\hat{H}_{\mathrm{obs}}^{\mathrm{can}} = \sqrt{(E_{\max} - \hat{T}_{\mathrm{DSSYK}})/|\log q|}$ on $\mathcal{H}_{\mathrm{chord}}$, linearization around any saddle $\theta' = \theta_{\mathrm{dS}} + \delta\theta$ (with width $\Delta\theta = O(\sqrt{|\log q|})$ as $q \to 1^-$) gives
   $$H_{\mathrm{obs}}^{\mathrm{can}}(\theta') = \frac{\sin(\theta_{\mathrm{dS}}/2)}{|\log q|} + \frac{\cos(\theta_{\mathrm{dS}}/2)}{2|\log q|}\,\delta\theta + O(\delta\theta^2) = \text{const} + \frac{E_{\max} - E(\pi - \theta')}{2\sin(\theta_{\mathrm{dS}}/2)} + O(\delta\theta^2), \tag{2.22}$$
   so $H_{\mathrm{obs}}^{\mathrm{can}}(\theta')\,t_{\mathrm{pode}} = \text{const} - E(\pi - \theta')\,\chi + O(\delta\theta^2)$. Consequently, the chord-number expectation value $2|\log q|\bra{\Psi_{\mathrm{can}}(t_{\mathrm{pode}})}\hat{n}\ket{\Psi_{\mathrm{can}}(t_{\mathrm{pode}})}$ in $\ket{\Psi_{\mathrm{can}}(t_{\mathrm{pode}})} = Z_{\beta_{\mathrm{pode}}}^{-1/2}e^{-i\hat{H}_{\mathrm{obs}}^{\mathrm{can}}(t_{\mathrm{pode}} - i\beta_{\mathrm{pode}}/2)}\ket{0}$ converges at $O(|\log q|)$ to the **exact same classical curve**
   $$2\log\cosh\!\left(\frac{\pi\,t_{\mathrm{pode}}}{\beta_{\mathrm{GH}}^{\mathrm{pode}}}\right) - 2\log\sin\theta_{\mathrm{dS}} = 2\log\cosh\!\left(\frac{\cos(\theta_{\mathrm{dS}}/2)\,t_{\mathrm{pode}}}{2}\right) - 2\log\sin\theta_{\mathrm{dS}} \;\xrightarrow{\theta_{\mathrm{dS}}\ll 1}\; 2\log\cosh\!\left(\frac{t_s}{2}\right) - 2\log\theta_{\mathrm{dS}}. \tag{2.23}$$
   However, because $\hat{H}_{\mathrm{obs}}^{\mathrm{can}}$ is a **nonlinear** function of $\hat{T}_{\mathrm{DSSYK}}$, it is **not** tridiagonal in the chord basis $\{\ket{n}\}$ at finite $q < 1$ (e.g., $\bra{2}\hat{H}_{\mathrm{obs}}^{\mathrm{can}}\ket{0} \neq 0$, verified explicitly in `verify_all.py` Suite 1c). Thus:
   - $\hat{H}_{\mathrm{obs}} = -\sin(\theta_{\mathrm{dS}})^{-1}\hat{T}_{\mathrm{DSSYK}}$ is the unique linear observer Hamiltonian whose **exact** Krylov basis coincides with the chord basis $\{\ket{n}\}$ at all $q \in (0, 1)$;
   - $\hat{H}_{\mathrm{obs}}^{\mathrm{can}} = +\sqrt{(E_{\max} - \hat{T}_{\mathrm{DSSYK}})/|\log q|}$ is the unique **state-independent** canonical generator of static-pole proper time on phase space, matching $\hat{H}_{\mathrm{obs}}$ and the classical chord length identically as $q \to 1^-$.

---

## 3. Proof of Theorem 2: Symmetry and Anchoring Derivation of the Milne-to-Pole Map

### 3.1 Embedding Space $\mathbb{R}^{1,2}$ and Identity of the $\mathfrak{so}(1,2)$ Boost Generator

Represent $\mathrm{dS}_2$ of unit radius ($l_{\mathrm{dS}} = 1$; general $l_{\mathrm{dS}}$ follows by scaling $X_A \to l_{\mathrm{dS}} X_A$) as the hyperboloid
$$\mathrm{dS}_2 = \bigl\{X = (X_0, X_1, X_2) \in \mathbb{R}^{1,2} : X \cdot X \equiv -X_0^2 + X_1^2 + X_2^2 = 1\bigr\}. \tag{3.1}$$
Its connected isometry group is $\mathrm{SO}_0(1,2) \cong \mathrm{PSL}(2, \mathbb{R})$. Consider the hyperbolic boost generator $K \in \mathfrak{so}(1,2)$ in the $(X_0, X_1)$-plane:
$$K = X_1\frac{\partial}{\partial X_0} + X_0\frac{\partial}{\partial X_1}, \qquad e^{s K}\begin{pmatrix} X_0 \\ X_1 \\ X_2 \end{pmatrix} = \begin{pmatrix} X_0\cosh s + X_1\sinh s \\ X_0\sinh s + X_1\cosh s \\ X_2 \end{pmatrix}. \tag{3.2}$$
Its squared norm on $\mathrm{dS}_2$ is
$$g(K, K) = -X_1^2 + X_0^2 = X_2^2 - 1, \tag{3.3}$$
which is **timelike** for $|X_2| < 1$ (the two static patches), **null** on $|X_2| = 1$ (the cosmological horizons), and **spacelike** for $|X_2| > 1$ (the future and past Milne patches). In the coordinate charts covering all patches of interest:

1. **Future Milne patch** ($\mathcal{M}^+$: $X_2 > 1$, $X_0 > |X_1|$):
   $$X = \bigl(\sinh\tau_M\cosh w_F,\; \sinh\tau_M\sinh w_F,\; \cosh\tau_M\bigr), \qquad ds^2 = -d\tau_M^2 + \sinh^2\tau_M\,dw_F^2. \tag{3.4}$$
   Differentiating gives $\partial_{w_F} X = (X_1, X_0, 0)$, so **$K = +\partial_{w_F} = \theta_{\mathrm{dS}}^{-1}\partial_{t_F}$**, and $e^{sK}: w_F \mapsto w_F + s$.

2. **Past Milne patch** ($\mathcal{M}^-$: $X_2 > 1$, $X_0 < -|X_1|$, with $w_P$ oriented to the right in the Penrose diagram, matching `arXiv:2510.13986` Fig. 2 & App. B):
   $$X = \bigl(-\sinh\tau_M\cosh w_P,\; \sinh\tau_M\sinh w_P,\; \cosh\tau_M\bigr), \qquad ds^2 = -d\tau_M^2 + \sinh^2\tau_M\,dw_P^2. \tag{3.5}$$
   Differentiating gives $\partial_{w_P} X = (-\sinh\tau_M\sinh w_P, \sinh\tau_M\cosh w_P, 0) = (-X_1, -X_0, 0)$, so **$K = -\partial_{w_P} = -\theta_{\mathrm{dS}}^{-1}\partial_{t_P}$**, and $e^{sK}: w_P \mapsto w_P - s$.

3. **Right static patch** ($\mathcal{P}_R$: $|X_2| < 1$, $X_1 > |X_0|$):
   $$X = \bigl(\sqrt{1 - r^2}\sinh t_s,\; \sqrt{1 - r^2}\cosh t_s,\; r\bigr), \qquad r = \cos\phi = \frac{\Phi_{\mathrm{dS}}}{\theta_{\mathrm{dS}}} \in (-1, 1), \tag{3.6}$$
   with metric $ds^2 = -(1 - r^2)\,dt_s^2 + (1 - r^2)^{-1} dr^2$. Differentiating gives $\partial_{t_s} X = (X_1, X_0, 0)$, so **$K = +\partial_{t_s} = \theta_{\mathrm{dS}}^{-1}\partial_t$**, and $e^{sK}: t_s \mapsto t_s + s$. Along the **static pole** $r = X_2 = 0$ ($\Phi_{\mathrm{dS}} = 0$, $\Phi_{\mathrm{sine}} = \pi$), Eq. (3.3) gives $g(K, K)|_{r=0} = -1$, proving that $K$ is the **unit-normalized** proper-time generator of the static-pole observer.

4. **Cosmological horizons** ($\mathcal{H}^\pm$ at $X_2 = 1$, $X_0 = \pm X_1$): Introducing the tortoise coordinate $r^*(r) = \int_0^r \frac{dr'}{1 - r'^2} = \operatorname{arctanh}(r) \to +\infty$ as $r \to 1^-$, the coordinates that remain finite on the horizons are
   $$u = t_s - r^* \quad (\text{finite on }\mathcal{H}^+:\; r \to 1^-,\, t_s \to +\infty), \qquad v = t_s + r^* \quad (\text{finite on }\mathcal{H}^-:\; r \to 1^-,\, t_s \to -\infty). \tag{3.7}$$
   Taking the limit $r \to 1^-$ ($\sqrt{1 - r^2} \sim 2e^{-r^*}$) in Eq. (3.6) gives the exact horizon parametrizations
   $$F_{\mathcal{H}^+}(u_F) = \bigl(e^{u_F},\; e^{u_F},\; 1\bigr), \qquad P_{\mathcal{H}^-}(v_P) = \bigl(-e^{-v_P},\; e^{-v_P},\; 1\bigr), \tag{3.8}$$
   where the bifurcation point $(0, 0, 1)$ lies at $u_F \to -\infty$ and $v_P \to +\infty$. Applying $e^{sK}$ gives
   $$e^{sK} F_{\mathcal{H}^+}(u_F) = F_{\mathcal{H}^+}(u_F + s), \qquad e^{sK} P_{\mathcal{H}^-}(v_P) = P_{\mathcal{H}^-}(v_P + s), \tag{3.9}$$
   so **$K = +\partial_{u_F}$ on $\mathcal{H}^+$ and $K = +\partial_{v_P}$ on $\mathcal{H}^-$**.

Thus, the generator of future Milne spatial translations and the generator of static-pole proper-time evolution are **strictly identical** elements of $\mathfrak{so}(1,2)$ (not merely conjugate!).

### 3.2 Derivation of the Exact Map $\chi \mapsto \tau = \Delta t_s$ from Anchoring and Analytic Continuation

We now derive the exact numerical coefficient (confirming $\tau = w_0 = \theta_{\mathrm{dS}}\chi$, with no factor of $2$ or $1/2$ discrepancy) from three mutually reinforcing geometric arguments:

1. **Symmetry reduction of two-endpoint anchoring:**
   - *At $\mathcal{I}^\pm$ (`arXiv:2510.13986`):* The slice is anchored at $P_{\mathcal{I}^-}(\tau_c, w_P)$ and $F_{\mathcal{I}^+}(\tau_c, w_F)$ ($\tau_c \to \infty$, $\cosh\tau_c = 1/(\theta_{\mathrm{dS}}\epsilon)$). Under the global isometry $e^{sK}$, $(w_F, w_P) \mapsto (w_F + s, w_P - s)$, so the geodesic length depends exclusively on the boost-invariant sum $w_F + w_P$. Indeed,
     $$P_{\mathcal{I}^-} \cdot F_{\mathcal{I}^+} = \sinh^2\tau_c\,\cosh(w_F + w_P) + \cosh^2\tau_c = \frac{e^{2\tau_c}}{2}\cosh^2\!\left(\frac{w_F + w_P}{2}\right) + O(1). \tag{3.10}$$
     Symmetric anchoring $w_F = w_P = w_0/2$ (with $w_0 = \theta_{\mathrm{dS}}\chi$ in the unrescaled DSSYK coordinate, or $w_0 = \tilde{\chi}$ in the dimensionless Milne coordinate) has $w_F + w_P = w_0$ and is **isometric** via $e^{(w_0/2)K}$ to holding $P_{\mathcal{I}^-}$ fixed at $w_P = 0$ and evolving $F_{\mathcal{I}^+}$ by the single-sided boost $e^{w_0 K}$ (i.e., $w_F: 0 \mapsto w_0$).
   - *At the static pole $r = 0$ (`arXiv:2508.10093`, Sec. II):* Anchoring at $(r = 0, t_P)$ and $(r = 0, t_F)$, the global isometry $e^{sK}$ shifts $(t_P, t_F) \mapsto (t_P + s, t_F + s)$, so any covariant volume depends exclusively on the proper-time elapsed $\tau \equiv t_F - t_P$. Symmetric anchoring $t_F = -t_P = \tau/2$ is **isometric** via $e^{(\tau/2)K}$ to holding $t_P = 0$ fixed and evolving the future anchor by the single-sided boost $e^{\tau K}$ (i.e., $t_F: 0 \mapsto \tau$).
   - *At the cosmological horizons $\mathcal{H}^\pm$ (`arXiv:2508.10093`, Sec. III):* Anchoring at $P_{\mathcal{H}^-}(v_P)$ and $F_{\mathcal{H}^+}(u_F)$, global $e^{sK}$-invariance fixes dependence solely on $\Delta u \equiv u_F - v_P$, and symmetric anchoring $u_F = -v_P = \Delta u/2$ is isometric to fixing $v_P = 0$ and acting on $F_{\mathcal{H}^+}$ with $e^{\Delta u\,K}$.
   - Matching the **same single-sided $\mathrm{SO}_0(1,2)$ boost parameter** $e^{sK}$ acting on the future endpoint while keeping the past endpoint fixed yields immediately:
     $$s = w_0 = \tau = \Delta u \implies \tau \equiv \Delta t_s = w_0 = \theta_{\mathrm{dS}}\,\chi = \frac{2\pi}{|\beta_{\mathrm{dS}}|}\,\chi \qquad (\text{general }l_{\mathrm{dS}}:\;\tau = l_{\mathrm{dS}}\theta_{\mathrm{dS}}\chi). \tag{3.11}$$

2. **Exact null-ray projection $\mathcal{I}^\pm \to \mathcal{H}^\pm$:**
   Along a radial null ray from $\mathcal{I}^+$ ($\tau_M \to \infty$, $w = w_F$) down to the future cosmological horizon $\mathcal{H}^+$ ($\tau_M \to 0^+$), $dw/d\tau_M = -1/\sinh\tau_M$ gives $w(\tau_M) = w_F - \log\tanh(\tau_M/2)$. Substituting into Eq. (3.4) yields
   $$X_0 + X_1 = \sinh\tau_M\,e^{w(\tau_M)} = 2\cosh^2(\tau_M/2)\,e^{w_F} \xrightarrow{\tau_M \to 0^+} 2 e^{w_F}, \qquad X_0 - X_1 = 2\sinh^2(\tau_M/2)\,e^{-w_F} \to 0, \qquad X_2 \to 1, \tag{3.12}$$
   so the null ray lands on $\mathcal{H}^+$ at $(e^{w_F}, e^{w_F}, 1) = F_{\mathcal{H}^+}(u_F = w_F)$. Symmetrically, the null ray from $\mathcal{I}^-$ at $w_P$ lands on $\mathcal{H}^-$ at $P_{\mathcal{H}^-}(v_P = -w_P)$. Hence $w_F = w_P = w_0/2$ maps to $u_F = -v_P = w_0/2$, giving $\Delta u = u_F - v_P = w_0 = \theta_{\mathrm{dS}}\chi$.

3. **Exact complexified analytic continuation $\mathcal{M}^\pm \to \mathcal{P}_R$:**
   Comparing Eqs. (3.4)–(3.5) with Eq. (3.6) ($r = \cos\phi$, $\sqrt{1 - r^2} = \sin\phi$), the exact analytic continuation mapping the future and past Milne patches onto the right static patch is
   $$\tau_M = i\phi, \qquad w_F = +t_F - i\frac{\pi}{2}, \qquad w_P = -t_P - i\frac{\pi}{2}. \tag{3.13}$$
   Verification: $\sinh(i\phi)\cosh(t_F - i\frac{\pi}{2}) = (i\sin\phi)(-i\sinh t_F) = \sin\phi\sinh t_F$, $\sinh(i\phi)\sinh(t_F - i\frac{\pi}{2}) = \sin\phi\cosh t_F$, $\cosh(i\phi) = \cos\phi$, and for the past patch $-\sinh(i\phi)\cosh(-t_P - i\frac{\pi}{2}) = -(i\sin\phi)(+i\sinh t_P) = \sin\phi\sinh t_P$, $\sinh(i\phi)\sinh(-t_P - i\frac{\pi}{2}) = \sin\phi\cosh t_P$. Consequently,
   $$w_F + w_P = (t_F - t_P) - i\pi = \tau - i\pi. \tag{3.14}$$
   Thus $\partial_\tau = \partial_{w_0} = \theta_{\mathrm{dS}}^{-1}\partial_\chi$ holds identically, while the **constant imaginary shift $-i\pi$** (together with $\tau_M = i\phi$ replacing the divergent real cutoff $\tau_c \to \infty$ by a finite angle $\phi \in (0, \pi/2]$) transforms the exact inner product (3.10) into
   $$P \cdot F = \sinh^2(i\phi)\cosh(\tau - i\pi) + \cosh^2(i\phi) = \sin^2\phi\cosh\tau + \cos^2\phi = 1 + 2\sin^2\phi\sinh^2\!\left(\frac{\tau}{2}\right), \tag{3.15}$$
   which explains *geometrically* why $\cosh(\tau/2)$ at $\mathcal{I}^\pm$ becomes $\sinh(\tau/2)$ inside the static patch (and why the asymptotic slope $1$ is preserved while the finite-time curve necessarily changes!).

---

## 4. Proof of Theorem 3: Unconditional Finite-Time No-Go Theorem and Static/Milne Decomposition

Under the symmetry-determined clock map $\tau = \theta_{\mathrm{dS}}\chi$ ($l_{\mathrm{dS}} = 1$), the microscopic DSSYK complexity change from $\tau = 0$ is
$$\Delta\mathcal{C}_{\mathrm{DSSYK}}(\tau) = 2\log\cosh\!\left(\frac{\tau}{2}\right). \tag{4.1}$$
We now prove that **no** bare (undressed, $d = 1$) timelike geodesic length observable strictly within one static patch can reproduce Eq. (4.1) at finite $\tau$.

### 4.1 Proof of the Unconditional Finite-Time No-Go Theorem

**Theorem 3a (No-Go for Bare Timelike Geodesics in $\overline{\mathcal{P}}_R$).**
Let $P_0 = (a_0, a_1, a_2)$ and $F_0 = (b_0, b_1, b_2)$ be **any** two points in the closed right static patch $\overline{\mathcal{P}}_R = \{X \in \mathrm{dS}_2 : |X_2| \le 1,\; X_1 \ge |X_0|\}$, and let $D(\tau) = -i L(P(\tau), F(\tau)) = \operatorname{arcosh}(P_0 \cdot e^{\tau K} F_0)$ be the bare timelike geodesic length between $P(\tau) = e^{-(\tau/2)K} P_0$ and $F(\tau) = e^{+(\tau/2)K} F_0$ (equivalently $P_0$ and $e^{\tau K} F_0$). Then:
1. There exist **no** $(P_0, F_0) \in \overline{\mathcal{P}}_R \times \overline{\mathcal{P}}_R$ and **no** positive normalization constant $c > 0$ such that $c\,[D(\tau) - D(0)] = 2\log\cosh(\tau/2)$ holds on any non-empty open interval $I \subset \mathbb{R}$.
2. Even allowing a cutoff family $(P_0^{(\epsilon)}, F_0^{(\epsilon)}) \in \overline{\mathcal{P}}_R \times \overline{\mathcal{P}}_R$ with $D^{(\epsilon)}(0) \to \infty$, no limit inside $\overline{\mathcal{P}}_R$ can converge to $2\log\cosh(\tau/2)$.

**Proof.**
Introduce lightcone coordinates $a_\pm \equiv a_1 \pm a_0$ and $b_\pm \equiv b_1 \pm b_0$. Because $P_0, F_0 \in \overline{\mathcal{P}}_R$, we have
$$a_\pm \ge 0, \qquad b_\pm \ge 0, \qquad a_+ a_- = 1 - a_2^2 \ge 0, \qquad b_+ b_- = 1 - b_2^2 \ge 0, \qquad |a_2| \le 1,\quad |b_2| \le 1. \tag{4.2}$$
Direct computation of the Minkowski inner product gives
$$\cosh D(\tau) = P_0 \cdot e^{\tau K} F_0 = A\cosh\tau + B\sinh\tau + C = \frac{1}{2} a_- b_+ e^\tau + \frac{1}{2} a_+ b_- e^{-\tau} + a_2 b_2, \tag{4.3}$$
where $A = a_1 b_1 - a_0 b_0$, $B = a_1 b_0 - a_0 b_1$, and $C = a_2 b_2$ with $|C| = |a_2 b_2| \le 1$.

Suppose for contradiction that $c\,[D(\tau) - D_0] = 2\log\cosh(\tau/2)$ on an open interval $I$ where $P_0 \cdot e^{\tau K} F_0 > 1$ (with $D_0 = D(0) \ge 0$ finite and $c > 0$). Both $D(\tau) = \operatorname{arcosh}(\frac{1}{2}a_- b_+ e^\tau + \frac{1}{2}a_+ b_- e^{-\tau} + C)$ and $D_0 + \frac{2}{c}\log\cosh(\tau/2)$ are real-analytic on the connected component of $\{\tau \in \mathbb{R} : P_0 \cdot e^{\tau K} F_0 > 1\}$ containing $I$.
- If $a_- b_+ = 0$, then as $\tau \to +\infty$ either $P_0 \cdot e^{\tau K} F_0 \to C \le 1$ (leaving the timelike domain) or $D(\tau)$ stays bounded, contradicting $\frac{2}{c}\log\cosh(\tau/2) \to +\infty$; hence $a_- b_+ > 0$, so $P_0 \cdot e^{\tau K} F_0 > 1$ for all sufficiently large $\tau$, and by the identity theorem for real-analytic functions the equality extends to all $\tau \ge \tau_0$.
- Comparing leading $\tau \to +\infty$ asymptotics, $\operatorname{arcosh}(\frac{1}{2}a_- b_+ e^\tau + O(1)) = \tau + \log(a_- b_+) + O(e^{-\tau})$, whereas $D_0 + \frac{2}{c}\log\cosh(\tau/2) = \frac{1}{c}\tau + D_0 - \frac{2}{c}\log 2 + O(e^{-\tau})$. Therefore **$c = 1$ is uniquely forced**.
- Setting $c = 1$ and exponentiating $D(\tau) = D_0 + 2\log\cosh(\tau/2)$ gives $e^{D(\tau)} = e^{D_0}\cosh^2(\tau/2) = \frac{e^{D_0}}{2}(\cosh\tau + 1)$, and hence
  $$\cosh D(\tau) = \frac{1}{2}\!\left(e^{D(\tau)} + e^{-D(\tau)}\right) = \frac{e^{D_0}}{4}(\cosh\tau + 1) + \frac{e^{-D_0}}{\cosh\tau + 1}. \tag{4.4}$$
  Setting $z = e^\tau$, Eq. (4.3) is a **Laurent polynomial** $\frac{1}{2}a_- b_+ z + \frac{1}{2}a_+ b_- z^{-1} + C$, which is holomorphic on $\mathbb{C}\setminus\{0\}$ and has zero Fourier harmonics $e^{-k\tau}$ for all $k \ge 2$. By contrast, Eq. (4.4) equals
  $$\frac{e^{D_0}}{8}(z + z^{-1} + 2) + \frac{2 e^{-D_0} z}{(z + 1)^2}, \tag{4.5}$$
  which has a **double pole at $z = -1$** with strictly nonzero coefficient $2 e^{-D_0} > 0$ (equivalently, its large-$\tau$ expansion contains infinitely many nonzero harmonics $2 e^{-D_0}\sum_{k=1}^\infty (-1)^{k-1} k\, e^{-k\tau}$). This is a contradiction, proving (1).

To prove (2), note that eliminating the rational obstruction $\frac{e^{-D_0}}{\cosh\tau + 1}$ requires a divergent cutoff $D_0^{(\epsilon)} \to \infty$ ($e^{-D_0^{(\epsilon)}} \to 0$). In that limit, matching the surviving Laurent polynomial $\frac{e^{D_0^{(\epsilon)}}}{4}(\cosh\tau + 1)$ against Eq. (4.3) demands
$$C^{(\epsilon)} = a_2^{(\epsilon)} b_2^{(\epsilon)} \sim \frac{e^{D_0^{(\epsilon)}}}{4} \longrightarrow +\infty. \tag{4.6}$$
However, on the entire closed static patch $\overline{\mathcal{P}}_R$ we have $|a_2^{(\epsilon)}| \le 1$ and $|b_2^{(\epsilon)}| \le 1$, so $|C^{(\epsilon)}| \le 1$ uniformly. Thus $C^{(\epsilon)} \to +\infty$ is impossible inside $\overline{\mathcal{P}}_R$: it can be realized **only** by sending $|a_2^{(\epsilon)}|, |b_2^{(\epsilon)}| \to \infty$ with the same sign—i.e., by pushing both anchor points out of the static patch to past and future infinity $\mathcal{I}^\pm$ in the Milne patches! $\blacksquare$

### 4.2 Exact Static-Patch vs. Milne-Patch Decomposition of the $\mathcal{I}^\pm$-Anchored Slice

Theorem 3a has a transparent geometric realization directly along the $\mathcal{I}^\pm$-anchored geodesic of `arXiv:2510.13986`. From Appendix B of `arXiv:2510.13986`, the timelike geodesic anchored at $w_F = w_P = w_0/2 = \tau/2$ has conserved momentum $E = \tanh(\tau/2)$ and turning point inside the right static patch at
$$\tau_* = \frac{1}{\sqrt{1 - E^2}} = \cosh\!\left(\frac{\tau}{2}\right) \iff r_{\min} = \frac{1}{\tau_*} = \operatorname{sech}\!\left(\frac{\tau}{2}\right) \in (0, 1]. \tag{4.7}$$
Split its total timelike length at the cosmological horizons $r = 1$ ($\tau = 1$):

1. **Portion strictly inside the static patch** ($r \in [r_{\min}, 1]$, doubled by time-reflection symmetry):
   $$-i\,L_{\mathrm{static\text{-}seg}}(\tau) = 2\int_{r_{\min}}^{1} \frac{dr}{\sqrt{r^2 - r_{\min}^2}} = 2\operatorname{arcosh}\!\left(\frac{1}{r_{\min}}\right) = 2\operatorname{arcosh}\!\left(\cosh\frac{\tau}{2}\right) = |\tau|. \tag{4.8}$$
   Its horizon-crossing coordinates on $\mathcal{H}^\pm$ are determined by $p = E = \tanh(|\tau|/2)$ and $r_{\min} = \operatorname{sech}(|\tau|/2)$ via the exact horizon formula derived in Section 5.2 below:
   $$e^{u_F^{\mathrm{geo}}} = e^{-v_P^{\mathrm{geo}}} = \frac{p}{\sqrt{1 - p^2}} = \sinh\!\left(\frac{|\tau|}{2}\right) \implies u_F^{\mathrm{geo}} = -v_P^{\mathrm{geo}} = \log\sinh\!\left(\frac{|\tau|}{2}\right). \tag{4.9}$$
   As $\tau \to 0$, $u_F^{\mathrm{geo}} \to -\infty$ and $r_{\min} \to 1$, so the $\tau = 0$ slice passes through the bifurcation point $(0, 0, 1)$ with zero static-patch length.

2. **Portion outside the static patch (past and future Milne patches, $\tau \in [\tilde{\epsilon}, 1]$ with $\tilde{\epsilon} = \theta_{\mathrm{dS}}\epsilon \to 0$):**
   $$-i\,L_{\mathrm{Milne}}(\tau) = 2\int_{\tilde{\epsilon}}^{1} \frac{d\tau'}{\tau'\sqrt{1 - (\tau'/\tau_*)^2}} = 2\left[\operatorname{arsech}\!\left(\frac{\tilde{\epsilon}}{\tau_*}\right) - \operatorname{arsech}\!\left(\frac{1}{\tau_*}\right)\right] = 2\log\!\left(\frac{2}{\theta_{\mathrm{dS}}\epsilon}\right) + 2\log\cosh\!\left(\frac{\tau}{2}\right) - |\tau| + O(\epsilon^2). \tag{4.10}$$
   After holographic renormalization (subtracting $2\log(2/\epsilon)$), the change from $\tau = 0$ is
   $$\Delta(-i\,L_{\mathrm{Milne,ren}})(\tau) = 2\log\cosh\!\left(\frac{\tau}{2}\right) - |\tau| = -2\log 2 + 2\log\!\left(1 + e^{-|\tau|}\right) \in (-2\log 2,\; 0]. \tag{4.11}$$

Equations (4.8) and (4.11) sum identically to $\Delta\mathcal{C}_{\mathrm{DSSYK}}(\tau) = 2\log\cosh(\tau/2)$. Thus **the static-patch portion is purely linear ($|\tau|$) for all $\tau$**, and **100% of the finite-time curvature (smooth quadratic onset $\frac{1}{4}\tau^2$ and asymptotic offset $-2\log 2$) originates in the Milne patches outside the cosmological horizon**.

---

## 5. Proof of Theorem 4: Complete Classification of In-Patch Timelike Extremal-Volume Observables

We now evaluate **every** candidate normalized timelike extremal-volume observable strictly within one static patch of $\mathrm{dS}_2$ ($l_{\mathrm{dS}} = 1$) and compare both its finite-$\tau$ change from its reference value and its asymptotic slope against $\Delta\mathcal{C}_{\mathrm{DSSYK}}(\tau) = 2\log\cosh(\tau/2)$.

### 5.1 Static-Pole Observer Anchoring ($d = 1$ and Rigorous $d \to 1^+$ Limit of Mohan–Sybesma Sec. II)

In Mohan–Sybesma (`arXiv:2508.10093`, Sec. II), a spherically symmetric timelike codimension-1 surface in $\mathrm{dS}_{d+1}$ ($ds^2 = -f(r)\,dt_s^2 + f(r)^{-1} dr^2 + r^2 d\Omega_{d-1}^2$, $f(r) = 1 - r^2$) is anchored at $r = 0$ at $t_P = -\tau/2$ and $t_F = +\tau/2$ (or $t_P = 0, t_F = \tau$). Its radial equation of motion is a scattering problem in the effective potential
$$V_{\mathrm{eff}}(r) = r^{2(d-1)}(1 - r^2), \qquad r_a(d) = \sqrt{\frac{d - 1}{d}}, \qquad p_{\max}(d) = r_a^{d-1}\sqrt{1 - r_a^2} = \frac{1}{\sqrt{d}}\left(\frac{d - 1}{d}\right)^{\frac{d-1}{2}}. \tag{5.1}$$

**Exact $d = 1$ analysis:** Setting $d = 1$ directly gives $V_{\mathrm{eff}}(r) = 1 - r^2$, whose **unique global maximum** is $V_{\mathrm{eff}}(0) = 1$ at the static pole $r = 0$ itself ($r_a = 0$). Any timelike geodesic passing through $r = 0$ has $p^2 = \dot{r}^2 + (1 - r^2) \ge 1$, so $\dot{r}^2 = (p^2 - 1) + r^2 > 0$ for all $r \neq 0$; it can never turn around and return to $r = 0$. Consequently, **no deflected return geodesic exists in $d = 1$**: the unique timelike extremal curve connecting $(0, -\tau/2)$ and $(0, +\tau/2)$ is the static pole $r \equiv 0$ itself, with bare timelike length
$$-i\,L_{\mathrm{pole}}(\tau) = |\tau|, \qquad \Delta\mathcal{V}_{\mathrm{pole,norm}}(\tau) = |\tau|. \tag{5.2}$$

**Rigorous $d \to 1^+$ continuation:** Set $\varepsilon = d - 1 > 0$, so $r_a = \sqrt{\varepsilon/(1+\varepsilon)} \to 0^+$ and $p_{\max}(d) \to 1$. Parametrize any turning point $r_{\min} \in (0, r_a)$ by $r_{\min} = \alpha\, r_a$ with fixed $\alpha \in (0, 1)$. Then $p(\alpha)^2 = r_{\min}^{2\varepsilon}(1 - r_{\min}^2) \to 1$ as $\varepsilon \to 0^+$. Substituting $r = r_{\min} u$ ($u \in (0, 1)$) into Mohan–Sybesma Eq. (14) gives
$$p^2 - r^{2\varepsilon}(1 - r^2) = r_{\min}^{2\varepsilon}\bigl[(1 - r_{\min}^2) - u^{2\varepsilon}(1 - r_{\min}^2 u^2)\bigr] = r_{\min}^{2\varepsilon}\Bigl(\varepsilon\bigl[-2\log u - \alpha^2(1 - u^2)\bigr] + O(\varepsilon^2)\Bigr). \tag{5.3}$$
Because $dr = r_{\min} du = \alpha\sqrt{\varepsilon}\,du + O(\varepsilon^{3/2})$, the factors of $\sqrt{\varepsilon}$ cancel identically:
$$\lim_{d \to 1^+} \tau(\alpha) = 2\int_0^1 \frac{\alpha\,du}{\sqrt{-2\log u - \alpha^2(1 - u^2)}}, \tag{5.4}$$
which increases strictly and continuously from $0$ (as $\alpha \to 0^+$) to $+\infty$ (as $\alpha \to 1^-$, since near $u = 1$ the radicand behaves as $2(1 - \alpha^2)(1 - u) + (1 + \alpha^2)(1 - u)^2$). Simultaneously, the normalized volume functional (`arXiv:2508.10093`, Eq. (12)) obeys
$$\lim_{d \to 1^+} \frac{-i\,\mathcal{V}_{\mathrm{obs}}^{(d)}(\tau(\alpha))}{\Omega_{d-1}\,p_{\max}(d)} = \lim_{\varepsilon \to 0^+} \frac{2}{p_{\max}}\int_0^1 \frac{r_{\min}^{2\varepsilon} u^{2\varepsilon} r_{\min}\,du}{r_{\min}^\varepsilon\sqrt{\varepsilon[-2\log u - \alpha^2(1-u^2)] + O(\varepsilon^2)}} = 2\int_0^1 \frac{\alpha\,du}{\sqrt{-2\log u - \alpha^2(1 - u^2)}} = \tau(\alpha)! \tag{5.5}$$
Therefore, **for every fixed $\tau \ge 0$, the nontrivial deflected observer-anchored surfaces of Mohan–Sybesma collapse pointwise onto the static pole as $d \to 1^+$**, yielding $\Delta\mathcal{V}_{\mathrm{obs,norm}}^{(1^+)}(\tau) = |\tau|$.
In Mohan–Sybesma's complexity normalization $C_{\mathrm{MS}} = \mathcal{V}/(G_N \ell_r)$ with min-max reference scale $\ell_r(d) = i l_{\mathrm{dS}}\arccos\sqrt{(d-1)/d} \to i l_{\mathrm{dS}}\frac{\pi}{2}$, the asymptotic growth rate is $\frac{dC_{\mathrm{MS}}}{d\tau} \to \frac{8\pi}{\pi/2} S T = 16 S T = \frac{2\Omega_0}{\pi G_N l_{\mathrm{dS}}}$, so $\Delta\mathcal{V}_{\mathrm{pole,norm}} = \frac{\pi G_N l_{\mathrm{dS}}}{2\Omega_0}\Delta C_{\mathrm{MS}}$ matches $\Delta\mathcal{C}_{\mathrm{DSSYK}}(\tau)$ in asymptotic slope ($= 1$), while strictly exceeding it at every finite $\tau \neq 0$ by
$$\Delta\mathcal{V}_{\mathrm{pole,norm}}(\tau) - \Delta\mathcal{C}_{\mathrm{DSSYK}}(\tau) = |\tau| - 2\log\cosh\!\left(\frac{\tau}{2}\right) = 2\log 2 - 2\log\!\left(1 + e^{-|\tau|}\right) \in (0,\; 2\log 2). \tag{5.6}$$

### 5.2 Cosmological-Horizon Anchoring ($d = 1$ Mohan–Sybesma Sec. III)

Now consider timelike geodesics inside the right static patch anchored on the past cosmological horizon $\mathcal{H}^-$ at $v_P$ and the future cosmological horizon $\mathcal{H}^+$ at $u_F$ (as noted in Eq. (3.7), with $r^* = +\operatorname{arctanh}(r) \to +\infty$ at $r \to 1^-$, the finite coordinates on $\mathcal{H}^+$ and $\mathcal{H}^-$ are $u = t_s - r^*$ and $v = t_s + r^*$, respectively; the $+1$ in Eq. (22) of `arXiv:2508.10093` corresponds to the black-hole sign $r^* \to -\infty$, whereas on $\mathcal{H}^+$ with $r^* \to +\infty$ the finite integral uses $du/dr = (1 - r^2)^{-1}[p/\sqrt{r^2 - r_{\min}^2} - 1]$).

From Eq. (3.8), the exact embedding-space inner product is
$$P_{\mathcal{H}^-}(v_P) \cdot F_{\mathcal{H}^+}(u_F) = 1 + 2 e^{u_F - v_P} = 1 + 2\sinh^2\!\left(\frac{-i L_{\mathcal{H}}}{2}\right), \tag{5.7}$$
yielding the exact closed-form timelike length
$$-i\,L_{\mathcal{H}}(u_F, v_P) = 2\operatorname{arsinh}\!\left(e^{(u_F - v_P)/2}\right) = 2\log\!\left(e^{(u_F - v_P)/2} + \sqrt{1 + e^{u_F - v_P}}\right). \tag{5.8}$$
As an independent check from the radial ODE in $d = 1$ ($r_{\min} = \sqrt{1 - p^2} \in (0, 1)$):
$$-i\,L_{\mathcal{H}} = 2\int_{r_{\min}}^1 \frac{dr}{\sqrt{r^2 - r_{\min}^2}} = 2\operatorname{arcosh}\!\left(\frac{1}{\sqrt{1 - p^2}}\right) = 2\operatorname{arsinh}\!\left(\frac{p}{\sqrt{1 - p^2}}\right), \tag{5.9}$$
and integrating $\frac{d}{dr}\operatorname{arctanh}\!\left(\frac{\sqrt{r^2 - r_{\min}^2}}{p r}\right) = \frac{p}{(1 - r^2)\sqrt{r^2 - r_{\min}^2}}$ from $r_{\min}$ to $\Lambda = 1 - \delta$ gives
$$u_F = \lim_{\delta \to 0^+}\left[\operatorname{arctanh}\!\left(\frac{\sqrt{\Lambda^2 - r_{\min}^2}}{p\Lambda}\right) - \operatorname{arctanh}(\Lambda)\right] = \log\!\left(\frac{p}{\sqrt{1 - p^2}}\right) \implies e^{u_F} = \frac{p}{\sqrt{1 - p^2}} = \sinh\!\left(\frac{-i L_{\mathcal{H}}}{2}\right), \tag{5.10}$$
recovering Eq. (5.8) identically (and verifying $\frac{d(-i L_{\mathcal{H}})}{d\Delta u} = \frac{e^{\Delta u/2}}{\sqrt{1 + e^{\Delta u}}} = p \to 1$ as $\Delta u = u_F - v_P \to +\infty$).

Comparing with $\Delta\mathcal{C}_{\mathrm{DSSYK}}(\tau) = 2\log\cosh(\tau/2)$:
- **Under the null-ray horizon map** $u_F = -v_P = \tau/2$ (Section 3.2, matching `arXiv:2510.13986` App. E):
  - Reference at $\tau = 0$: $-i L_{\mathcal{H}}(0) = 2\operatorname{arsinh}(1) = 2\log(1 + \sqrt{2})$.
  - Change from $\tau = 0$: $\Delta\mathcal{V}_{\mathcal{H}}(\tau) = 2\operatorname{arsinh}(e^{\tau/2}) - 2\operatorname{arsinh}(1)$.
  - **Asymptotic slope** ($\tau \to +\infty$): $1$ (exact match).
  - **Finite time:** Strictly disagrees for all $\tau \neq 0$; not even in $\tau$; has nonzero first derivative $\frac{1}{\sqrt{2}}$ at $\tau = 0$; as $\tau \to +\infty$, $\Delta\mathcal{V}_{\mathcal{H}}(\tau) = \tau + 2\log\frac{2}{1+\sqrt{2}} + O(e^{-\tau})$, leaving a permanent asymptotic excess $2\log\frac{4}{1+\sqrt{2}} \approx +1.009842$ over $\Delta\mathcal{C}_{\mathrm{DSSYK}}(\tau) = \tau - 2\log 2 + O(e^{-\tau})$.
  - Referenced instead to the bifurcation surface $\tau \to -\infty$ (where $-i L_{\mathcal{H}} \to 0$), $-i L_{\mathcal{H}}(\tau) = 2\operatorname{arsinh}(e^{\tau/2}) = \tau + 2\log 2 + O(e^{-\tau})$ has a permanent asymptotic excess of $+4\log 2 \approx +2.772589$ over $2\log\cosh(\tau/2)$.
- **Under the geodesic-intersection map** $u_F^{\mathrm{geo}} = -v_P^{\mathrm{geo}} = \log\sinh(|\tau|/2)$ (Eq. (4.9)): $-i L_{\mathcal{H}} = 2\operatorname{arsinh}(\sinh(|\tau|/2)) = |\tau|$, reproducing the static-patch segment (4.8).

### 5.3 Stretched-Horizon / Constant-$r_0$ Anchoring ($0 < r_0 < 1$)

Anchoring symmetrically on any constant-radius timelike worldline $r = r_0 \in (0, 1)$ at $t_P = -\tau/2$ and $t_F = +\tau/2$, Eq. (3.15) (with $\sin\phi = \sqrt{1 - r_0^2}$) gives the exact closed-form length
$$\Delta\mathcal{V}_{r_0}(\tau) = -i\,L_{r_0}(\tau) = 2\operatorname{arsinh}\!\left(\sqrt{1 - r_0^2}\,\sinh\!\left(\frac{|\tau|}{2}\right)\right). \tag{5.11}$$
- **Asymptotic slope** ($\tau \to \infty$): $1$ (exact match for every $r_0 \in [0, 1)$).
- **Large-$\tau$ expansion:** $\Delta\mathcal{V}_{r_0}(\tau) = |\tau| + \log(1 - r_0^2) + O(e^{-|\tau|})$. Even at the unique radius $r_0 = \sqrt{3}/2$ where the asymptotic constant $\log(1 - r_0^2) = -2\log 2$ also matches $\Delta\mathcal{C}_{\mathrm{DSSYK}}(\tau)$, the finite-time curves strictly disagree for every $\tau \neq 0$:
  $$\Delta\mathcal{V}_{\sqrt{3}/2}(\tau) = \frac{1}{2}|\tau| + O(|\tau|^3) \quad (\text{linear, kink at }\tau = 0) \qquad \text{vs.} \qquad \Delta\mathcal{C}_{\mathrm{DSSYK}}(\tau) = \frac{1}{4}\tau^2 + O(\tau^4) \quad (\text{smooth quadratic}). \tag{5.12}$$
(We also note for completeness that anchoring across opposite static-patch horizons $P_{\mathcal{H}_L^-}(v_P) = (-e^{-v_P}, e^{-v_P}, -1)$ and $F_{\mathcal{H}_R^+}(u_F) = (e^{u_F}, e^{u_F}, +1)$ gives $P \cdot F = 2 e^{u_F - v_P} - 1$, hence $-i L = 2\operatorname{arcosh}(e^{\tau/2})$, which is timelike only for $\tau > 0$ and has a square-root singularity $2\sqrt{\tau}$ at $\tau = 0^+$.)

### 5.4 Dilaton-Dressed In-Patch Volumes ($W(r) = \Phi_{\mathrm{dS}}/\theta_{\mathrm{dS}} = r$ and $W(r) = r^{d-1}$)

Following Mohan–Sybesma (`arXiv:2508.10093`, Discussion), one may dress the 2D static-patch volume functional with a static dilaton weight $W(r) > 0$:
$$\mathcal{V}_W = i \int W(r)\sqrt{f(r)\dot{t}_s^2 - \frac{\dot{r}^2}{f(r)}}\,d\lambda, \qquad V_{\mathrm{eff}}(r) = W(r)^2 (1 - r^2). \tag{5.13}$$
In $\mathrm{dS}_2$ JT gravity, the general static solution of the dilaton equation $\nabla_\mu\nabla_\nu\Phi + g_{\mu\nu}\Phi = 0$ is $\Phi(r) = \Phi_0 + \theta_{\mathrm{dS}} r$.
- If $\Phi_0 > 0$ (as for $\Phi_{\mathrm{sine}} = \pi - \theta_{\mathrm{dS}} r$), then $W(0) = \Phi_0 > 0$, so $V_{\mathrm{eff}}(0) > 0$ and any pole-anchored extremal curve starts linearly ($\propto |\tau|$) at small $\tau$, never quadratically.
- For the pure dynamical JT dilaton weight $W(r) = \Phi_{\mathrm{dS}}(r)/\theta_{\mathrm{dS}} = r$ (identical to the $d = 2$, i.e. $\mathrm{dS}_3$, Mohan–Sybesma functional!), $V_{\mathrm{eff}}(r) = r^2(1 - r^2)$ peaks at $r_a = 1/\sqrt{2}$ with $p_{\max} = 1/2$. Normalizing to unit asymptotic slope ($\Delta\mathcal{V}_{\Phi,\mathrm{obs}}^{\mathrm{norm}} \equiv \frac{-i\mathcal{V}_\Phi}{\theta_{\mathrm{dS}} p_{\max}} = 2\,\frac{-i\mathcal{V}_\Phi}{\theta_{\mathrm{dS}}}$):
  1. **Small-$\tau$ expansion:** For $r_{\min} \ll 1$, $p = r_{\min}\sqrt{1 - r_{\min}^2} \approx r_{\min}$ and $\tau = 2\int_0^{r_{\min}} \frac{p\,dr}{(1-r^2)\sqrt{p^2 - r^2(1-r^2)}} = \pi r_{\min} + O(r_{\min}^3)$. Thus $\frac{d}{d\tau}\Delta\mathcal{V}_{\Phi,\mathrm{obs}}^{\mathrm{norm}} = 2p = \frac{2}{\pi}\tau + O(\tau^3)$, integrating to
     $$\Delta\mathcal{V}_{\Phi,\mathrm{obs}}^{\mathrm{norm}}(\tau) = \frac{1}{\pi}\,\tau^2 + O(\tau^4) \approx 0.318310\,\tau^2 \qquad \text{vs.} \qquad \Delta\mathcal{C}_{\mathrm{DSSYK}}(\tau) = \frac{1}{4}\,\tau^2 + O(\tau^4) = 0.250000\,\tau^2, \tag{5.14}$$
     which is steeper by the exact factor $4/\pi \approx 1.273240$.
  2. **Exact closed-form asymptotic offset:** Using the Legendre-transform identity
     $$\Delta\mathcal{V}_{\Phi,\mathrm{obs}}^{\mathrm{norm}}(\tau) - 2p\tau = 4\int_0^{r_{\min}} \frac{r^2(1-r^2) - p^2}{(1-r^2)\sqrt{p^2 - r^2(1-r^2)}}\,dr = -4\int_0^{r_{\min}} \frac{\sqrt{p^2 - r^2(1 - r^2)}}{1 - r^2}\,dr, \tag{5.15}$$
     as $\tau \to \infty$ we have $r_{\min} \to 1/\sqrt{2}$, $p \to 1/2$, and $p^2 - r^2(1 - r^2) \to (1/2 - r^2)^2$ becomes a **perfect square**! Evaluating the resulting elementary integral gives the exact closed form
     $$\lim_{\tau\to\infty}\Bigl[\Delta\mathcal{V}_{\Phi,\mathrm{obs}}^{\mathrm{norm}}(\tau) - \tau\Bigr] = -4\int_0^{1/\sqrt{2}} \frac{\frac{1}{2} - r^2}{1 - r^2}\,dr = -4\int_0^{1/\sqrt{2}} \left(1 - \frac{1}{2(1 - r^2)}\right)dr = 2\log(1 + \sqrt{2}) - 2\sqrt{2} \approx -1.065680, \tag{5.16}$$
     yielding a permanent positive asymptotic excess over $\Delta\mathcal{C}_{\mathrm{DSSYK}}(\tau) = \tau - 2\log 2 + O(e^{-\tau})$ of
     $$\lim_{\tau\to\infty}\Bigl[\Delta\mathcal{V}_{\Phi,\mathrm{obs}}^{\mathrm{norm}}(\tau) - \Delta\mathcal{C}_{\mathrm{DSSYK}}(\tau)\Bigr] = 2\log\!\bigl(2(1 + \sqrt{2})\bigr) - 2\sqrt{2} \approx +0.320614. \tag{5.17}$$
  3. **General higher-dimensional reductions $W(r) = r^{d-1}$ ($d > 1$):** At small $r_{\min}$, $\tau \sim 2 I(d)\,r_{\min}$ with $I(d) = \int_0^1 \frac{du}{\sqrt{1 - u^{2(d-1)}}} = \frac{\sqrt{\pi}\,\Gamma(\frac{1}{2(d-1)})}{2(d-1)\Gamma(\frac{1}{2(d-1)} + \frac{1}{2})}$, while $p \sim r_{\min}^{d-1} \propto \tau^{d-1}$, so $\Delta\mathcal{V}_{\mathrm{obs,norm}}^{(d)}(\tau) \propto \tau^d$—not even quadratic for any $d \neq 2$!

### 5.5 Exact Abel-Inversion Uniqueness Theorem for General Weights $W(r)$

Could *any* monotonic static radial weight $W(r)$ on $[0, 1]$ with $W(0) = 0$ produce $\Delta\mathcal{V}_W^{\mathrm{norm}}(\tau) = 2\log\cosh(\tau/2)$ for observer anchoring at $r = 0$? By Hamilton–Jacobi ($\frac{d}{d\tau}(-i\mathcal{V}_W) = p$), this holds if and only if $p(\tau) = \tanh(\tau/2)$, i.e. $\tau(p) = 2\operatorname{arctanh}(p)$ for $p \in [0, 1)$. Setting $u(r) \equiv \sqrt{V_{\mathrm{eff}}(r)} = W(r)\sqrt{1 - r^2} \in [0, 1]$ (increasing on $[0, r_a]$) and $f(u) \equiv \frac{dr^*}{du}$ (where $r^* = \operatorname{arctanh} r$), the boundary-time integral becomes the Abel equation
$$\operatorname{arctanh}(p) = \int_0^p \frac{p\,f(u)}{\sqrt{p^2 - u^2}}\,du \iff \frac{\operatorname{arctanh}(\sqrt{x})}{\sqrt{x}} = \int_0^x \frac{g(y)\,dy}{\sqrt{x - y}}, \qquad x = p^2,\;\; y = u^2,\;\; g(y) = \frac{f(\sqrt{y})}{2\sqrt{y}}. \tag{5.18}$$
Applying Abel's inversion formula term by term to $\frac{\operatorname{arctanh}(\sqrt{x})}{\sqrt{x}} = \sum_{n=0}^\infty \frac{x^n}{2n+1}$ gives
$$g(y) = \frac{1}{\pi}\frac{d}{dy}\int_0^y \frac{dx}{\sqrt{y - x}}\sum_{n=0}^\infty \frac{x^n}{2n+1} = \frac{1}{\pi}\sum_{n=0}^\infty \frac{2^{2n}(n!)^2}{(2n+1)!}\,y^{n - 1/2} = \frac{\arcsin(\sqrt{y})}{\pi\,y\sqrt{1 - y}}, \tag{5.19}$$
using the standard series $\frac{\arcsin u}{\sqrt{1 - u^2}} = \sum_{n=0}^\infty \frac{2^{2n}(n!)^2}{(2n+1)!} u^{2n+1}$. Therefore the **unique** radial weight reproducing $2\log\cosh(\tau/2)$ is determined implicitly by
$$\frac{dr^*}{du} = f(u) = \frac{2}{\pi}\frac{\arcsin u}{u\sqrt{1 - u^2}}, \qquad r^*(u) = \frac{2}{\pi}\int_0^u \frac{\arcsin s}{s\sqrt{1 - s^2}}\,ds, \qquad W_{\mathrm{Abel}}(r) = \frac{u(r)}{\sqrt{1 - r^2}}, \tag{5.20}$$
with accumulation surface at $r_a^* = \frac{2}{\pi}\int_0^{\pi/2} \frac{\alpha\,d\alpha}{\sin\alpha} = \frac{4G}{\pi}$ ($G \approx 0.915965594177$ is Catalan's constant), i.e. $r_a^{\mathrm{Abel}} = \tanh(4G/\pi) \approx 0.823064231680$. Because $W_{\mathrm{Abel}}(r)$ is a non-elementary transcendental function unrelated to the metric or the dS JT dilaton $\Phi_{\mathrm{dS}} = \theta_{\mathrm{dS}} r$, **no geometric or dilaton-dressed extremal-volume observable of dS JT gravity (or any $\mathrm{dS}_{d+1}$ reduction) matches the DSSYK curve at finite observer time**.

---

## 6. Quantitative Finite-Time and Asymptotic Comparison Summary

All observables below are normalized to unit asymptotic slope as $\tau = \Delta t_s = \theta_{\mathrm{dS}}\chi \to +\infty$ ($l_{\mathrm{dS}} = 1$; restore $l_{\mathrm{dS}}$ via $\tau \to \tau/l_{\mathrm{dS}}$, asymptotic slope $1/l_{\mathrm{dS}} = 2\pi T_{\mathrm{GH}}$):

| Observable (normalized to unit asymptotic slope) | Exact formula $\Delta\mathcal{V}_{\mathrm{norm}}(\tau)$ | Small-$\tau$ behavior | Asymptotic form ($\tau \to +\infty$) | Finite-$\tau$ match to DSSYK? | Asymptotic slope match? |
| :--- | :--- | :--- | :--- | :---: | :---: |
| **DSSYK / $\mathcal{I}^\pm$-anchored** (`2510.13986`) | $2\log\cosh(\tau/2)$ | $\frac{1}{4}\tau^2 - \frac{1}{96}\tau^4$ | $\tau - 2\log 2 \approx \tau - 1.386294$ | Reference | Reference ($1$) |
| **Static-pole anchored** ($d=1$ & $d\to 1^+$ MS Sec. II) | $|\tau|$ | $|\tau|$ (linear kink) | $\tau + 0$ (excess $+2\log 2$) | **NO** | **YES** ($1$) |
| **Static-patch segment of $\mathcal{I}^\pm$ slice** | $|\tau|$ | $|\tau|$ (linear kink) | $\tau + 0$ (excess $+2\log 2$) | **NO** | **YES** ($1$) |
| **Horizon anchored, null-ray map** (MS Sec. III, $\tau=0$ ref) | $2\operatorname{arsinh}(e^{\tau/2}) - 2\operatorname{arsinh}(1)$ | $\frac{1}{\sqrt{2}}\tau + \frac{1}{8\sqrt{2}}\tau^2$ | $\tau + 2\log\frac{2}{1+\sqrt{2}} \approx \tau - 0.376453$ | **NO** | **YES** ($1$) |
| **Horizon anchored, bifurcation ref** ($\tau\to -\infty$ ref) | $2\operatorname{arsinh}(e^{\tau/2})$ | $2\operatorname{arsinh}(1) + \frac{1}{\sqrt{2}}\tau$ | $\tau + 2\log 2 \approx \tau + 1.386294$ | **NO** | **YES** ($1$) |
| **Stretched horizon** ($r_0 \in (0,1)$, e.g. $r_0 = \sqrt{3}/2$) | $2\operatorname{arsinh}(\sqrt{1-r_0^2}\sinh(\|\tau\|/2))$ | $\sqrt{1-r_0^2}\|\tau\|$ | $\tau + \log(1 - r_0^2)$ ($-2\log 2$ at $r_0=\frac{\sqrt{3}}{2}$) | **NO** | **YES** ($1$) |
| **JT-dilaton dressed** ($W(r)=r$, $d=2$ MS Sec. II) | $4\int_0^{r_{\min}}\frac{r^2\,dr}{\sqrt{p^2-r^2(1-r^2)}}$ | $\frac{1}{\pi}\tau^2 \approx 0.3183\tau^2$ | $\tau + 2\log(1+\sqrt{2}) - 2\sqrt{2} \approx \tau - 1.065680$ | **NO** | **YES** ($1$) |

Representative numerical values from `verify_all.py` (Suite 7):

| $\tau = \theta_{\mathrm{dS}}\chi$ | $\Delta\mathcal{C}_{\mathrm{DSSYK}}$ | Pole / Static seg | Horizon (null, $\tau=0$ ref) | Stretched ($r_0=\sqrt{3}/2$) | Dilaton ($d=2$) | $\frac{d}{d\tau}\Delta\mathcal{C}_{\mathrm{DSSYK}}$ | $\frac{d}{d\tau}\Delta\mathcal{V}_{\Phi,\mathrm{obs}}^{\mathrm{norm}}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0.00$ | $0.000000$ | $0.000000$ | $0.000000$ | $0.000000$ | $0.000000$ | $0.000000$ | $0.000000$ |
| $0.25$ | $0.015584$ | $0.250000$ | $0.182177$ | $0.125244$ | $0.019816$ | $0.124353$ | $0.157906$ |
| $0.50$ | $0.061860$ | $0.500000$ | $0.374600$ | $0.251945$ | $0.078346$ | $0.244919$ | $0.308574$ |
| $1.00$ | $0.240229$ | $1.000000$ | $0.786305$ | $0.515373$ | $0.299870$ | $0.462117$ | $0.565984$ |
| $2.00$ | $0.867562$ | $2.000000$ | $1.688018$ | $1.116327$ | $1.037204$ | $0.761594$ | $0.863158$ |
| $4.00$ | $2.650005$ | $4.000000$ | $3.632643$ | $2.713889$ | $2.940815$ | $0.964028$ | $0.990865$ |
| $8.00$ | $6.614376$ | $8.000000$ | $7.623715$ | $6.615715$ | $6.934343$ | $0.999329$ | $0.999968$ |

---

## 7. Independent Computational Verification Summary

All analytical derivations are independently verified in `verify_all.py` (exact output recorded in `verification_output.txt`) across seven test suites:
- **Suite 1 (DSSYK Chord Space):** Cross-checks Jacobi-modular continuous $q$-Hermite spectral quadrature against direct finite-dimensional tridiagonal Lanczos diagonalization (relative agreement $1.4\times 10^{-14}$ at $q = 0.85$, $3.5\times 10^{-14}$ at $q = 0.90$); verifies exact chiral parity $\|\hat{\Pi}\hat{T}\hat{\Pi} + \hat{T}\|_\infty = 0$ and exact equality $|C_K^{\mathrm{obs}}(t_s) - C_K(\chi)_{\beta_{\mathrm{dS}}}| < 10^{-12}$ at all $q \in [0.90, 0.995]$ and multiple $\theta_{\mathrm{dS}} \in \{0.15, 0.25, 0.40\}$; verifies clean $O(|\log q|)$ convergence to $2\log\cosh(t_s/2) - 2\log\sin\theta_{\mathrm{dS}}$ for both $\hat{H}_{\mathrm{obs}}$ and the canonical pode Hamiltonian $\hat{H}_{\mathrm{obs}}^{\mathrm{can}}$, plus the exact symplectic Jacobian ratio $= 1$ to $10^{-15}$ and nonzero finite-$q$ matrix element $\bra{2}\hat{H}_{\mathrm{obs}}^{\mathrm{can}}\ket{0} = -6.144\times 10^{-2}$ (contrasting with exact tridiagonality $\bra{2}\hat{H}_{\mathrm{obs}}\ket{0} = 0$).
- **Suite 2 ($\mathrm{SO}(1,2)$ Embedding Space):** Verifies $K = +\partial_{w_F} = -\partial_{w_P} = +\partial_{t_s}$, $g(K,K)|_{r=0} = -1$, anchoring isometry, null-ray projection $\mathcal{I}^+ \to \mathcal{H}^+$, and analytic continuation $w_F + w_P = \Delta t_s - i\pi$ to $< 10^{-15}$.
- **Suite 3 (Direct Geodesic BVP Solver):** Independently integrates the 2nd-order Euler–Lagrange timelike geodesic ODEs in global coordinates $(\sigma, \varphi)$ via `scipy.integrate.solve_bvp`, verifying the $\mathcal{I}^\pm$ lengths, the static-patch segment $-i L_{\mathrm{static\text{-}seg}} = |w_0|$, the renormalized Milne exterior $2\log\cosh(w_0/2) - |w_0|$, and the pole, stretched-horizon, and horizon-anchored lengths to $< 10^{-11}$ (and $< 10^{-14}$ for in-patch geodesics).
- **Suite 4 (No-Go Stress Test):** Verifies the exact obstruction identity (4.4) to $< 10^{-13}$ and confirms across 5,000 sampled anchor pairs in $\overline{\mathcal{P}}_R \times \overline{\mathcal{P}}_R$ (allowing arbitrary scale $c > 0$) that the $L^\infty$ residual against $2\log\cosh(\tau/2)$ is strictly bounded below by $> 0.11$.
- **Suite 5 ($d \to 1^+$ Collapse):** Smooth, cancellation-free numerical integration verifies pointwise convergence $\Delta\mathcal{V}_{\mathrm{obs,norm}}^{(d)}(\tau) \to |\tau|$ as $d \to 1^+$ (error $1.85\times 10^{-3}$ at $d = 1.001$) and $\ell_r(d)/i \to \pi/2$.
- **Suite 6 (Dilaton Dressing & Abel Inversion):** Verifies $\Delta\mathcal{V}_{\Phi,\mathrm{obs}}^{\mathrm{norm}}(\tau) = \frac{1}{\pi}\tau^2 + O(\tau^4)$, the exact closed-form asymptotic offset $2\log(1+\sqrt{2}) - 2\sqrt{2}$ to $9.33\times 10^{-14}$, the small-$\tau$ exponent $d$ for $W(r) = r^{d-1}$, and the Abel-inversion weight $f(u) = \frac{2}{\pi}\frac{\arcsin u}{u\sqrt{1-u^2}}$ to $< 5\times 10^{-16}$.
- **Suite 7 (Comparison Table):** Reproduces the complete finite-time and asymptotic comparison table above.

---

## 8. Sources Used

- V. Mohan and W. Sybesma, *De Sitter Complexity Grows Linearly in the Static Patch*, Phys. Rev. D 113, L121902 (2026), https://arxiv.org/abs/2508.10093
- M. P. Heller, F. Ori, J. Papalini, T. Schuhmann, and M.-T. Wang, *De Sitter holographic complexity from Krylov complexity in DSSYK*, https://arxiv.org/abs/2510.13986
- M. P. Heller, J. Papalini, and T. Schuhmann, *Krylov Spread Complexity as Holographic Complexity beyond Jackiw–Teitelboim Gravity*, Phys. Rev. Lett. 135, 151602 (2025), https://arxiv.org/abs/2412.17785
- A. Blommaert, T. G. Mertens, and J. Papalini, *The dilaton gravity hologram of double-scaled SYK*, https://arxiv.org/abs/2404.03535
- A. Blommaert, A. Levine, T. G. Mertens, J. Papalini, and K. Parmentier, *An entropic puzzle in periodic dilaton gravity and DSSYK*, JHEP 07 (2025) 093, https://arxiv.org/abs/2411.16922
- J. Maldacena, G. J. Turiaci, and Z. Yang, *Two dimensional Nearly de Sitter gravity*, JHEP 01 (2021) 139, https://arxiv.org/abs/1904.01911
- K. Okuyama, *de Sitter JT gravity from double-scaled SYK*, JHEP 08 (2025) 181, https://arxiv.org/abs/2505.08116
