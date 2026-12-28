# DSSYK fixed-clock probabilities, the bare-geodesic obstruction and an exact weighted static-patch match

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


### 1.3 Scope after review

At fixed saddle the forward clock change preserves every chord probability. The opposite sign of the linear Hamiltonian on the same real preparation conjugates the amplitudes. The full metric has a different lapse. For the positive root $H_+$, $\langle2|H_+|0\rangle=-1/16+O(h)$ with $h=|\log q|$. Only the rescaled entry for $hH_+$ is of order $h$. Bare boosted geodesics and the specified JT linear weight miss the finite-time curve. An explicit function of the normalized dilaton in (5.20) reproduces it exactly on the pole-anchored branch.

The fixed-clock identity transports the linear semiclassical result of Heller et al. The Abel data determine the increasing branch only. A microscopic derivation selecting a particular weight, a unique observer theory and convergence for nonlinear chord expectations remain open.

I withdraw the general exclusion of dilaton weights and the nonlinear limit previously asserted in (2.23). Sections 2.2–2.4 distinguish time orientation, preparation, clock and normalization. The positive root in the numerical comparison has reversed orientation and a different preparation. Its data are diagnostic only.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11158#issuecomment-8148553526)

## 2. Theorem 1. Chord probabilities at fixed clock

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
Because the DSSYK spectrum $[-E_{\max}, +E_{\max}]$ is bounded, $e^{-\beta_{\mathrm{dS}}\hat{T}_{\mathrm{DSSYK}}}$ is strictly convergent at every $q \in (0, 1)$, and in the leading classical normalization $E_{\max}^{\rm cl}=1/(2|\log q|)$ its saddle-point exponent $F(\theta') = S(\pi - \theta') - \beta_{\mathrm{dS}} E(\pi - \theta')$ has a **strict local maximum** at $\theta' = \theta_{\mathrm{dS}}$:
$$F'(\theta_{\mathrm{dS}}) = 0, \qquad F''(\theta_{\mathrm{dS}}) = -\frac{(\pi - 2\theta_{\mathrm{dS}})\cot\theta_{\mathrm{dS}} + 2}{|\log q|} \xrightarrow{\theta_{\mathrm{dS}}\ll 1} -\frac{\pi}{|\log q|\,\theta_{\mathrm{dS}}} < 0. \tag{2.7}$$
In the classical limit $q \to 1^-$, we take as semiclassical input the linear evolution in `arXiv:2412.17785` Eq. (4) and `arXiv:2510.13986` Eq. (16) to
$$\lim_{q\to 1^-} 2|\log q|\,C_K(\chi)_{\beta_{\mathrm{dS}}} = 2\log\cosh\!\left(\frac{\chi\sin\theta_{\mathrm{dS}}}{2}\right) - 2\log(\sin\theta_{\mathrm{dS}}) \;\xrightarrow{\theta_{\mathrm{dS}}\ll 1}\; 2\log\cosh\!\left(\frac{\theta_{\mathrm{dS}}\chi}{2}\right) - 2\log\theta_{\mathrm{dS}}. \tag{2.8}$$


### 2.2 Preparation and forward orientation

Write $h=|\log q|$, $T=\hat T_{\mathrm{DSSYK}}$, $\theta=\theta_{\rm dS}$ and $\beta=\beta_{\rm dS}<0$. The thermal filtering in (2.5) is a preparation assumption from the boundary problem, with no assertion of ensemble uniqueness. More explicitly the cyclic spectral measure of $|0\rangle$ is the measure $d\mu$ of (2.3). Weighting it by $e^{-\beta E}$ and taking the positive square root in the real spectral representation gives
$$v=Z^{-1/2}e^{-\beta T/2}|0\rangle,\qquad Z=\int e^{-\beta E}d\mu(E).$$
This is a finite vacuum matrix element since $T$ is bounded for each fixed $q$. There is no trace-class assumption.

For any positive constant lapse $a$, choose $s=a\chi$ increasing toward the future on the right pole (the boost convention of `3). The chain rule applied to $e^{-i\chi T}v$ gives $H_s=T/a$. The inverse temperature parameter becomes $\beta_s=a\beta$ so that the state at zero time is exactly $v$. Thus for every $n$, all real times and fixed $q$,
$$|\langle n|e^{-isH_s}v\rangle|^2=|\langle n|e^{-i\chi T}v\rangle|^2.$$
The expectation identity follows by summing nonnegative terms. Finiteness also follows by expanding the exponential in (2.5), since reaching site $n$ requires at least $n$ powers of the bounded Jacobi operator.

There are two useful sign checks. With $\Pi|n\rangle=(-1)^n|n\rangle$ we have $\Pi T\Pi=-T$. Transforming the entire representation gives generator $-T/a$ and initial state $\Pi v$, leaving the probabilities unchanged. Alternatively flip the sign of the Hamiltonian and of the inverse temperature together, keeping $v$. This latter evolution, used for `obs_linear` in the script, is the complex conjugate of the forward one in the real chord basis. It reverses the clock. Positive inverse temperature in that convention does not give equality of the evolving vectors.

For the spectral saddle in (2.8), $a=\sin\theta$ gives a convenient dimensionless time $s$. The full pole clock at fixed saddle instead uses $a_p=2\sin(\theta/2)$, hence $s=\cos(\theta/2)t_{\rm pode}$ for the same coordinate interval. Both agree with $t_s=\theta\chi$ at leading JT order with $\theta\chi$ fixed. In particular (2.8) gives the increment $2\log\cosh(s/2)$ for the rescaled *linear* chord expectation. Sections 3–6 use the JT boost time $\tau=\Delta t_s$. Identifying the boost does not fix an initial state or a radial weight.

### 2.3 Varying the saddle

Along the static pole $\Phi_{\mathrm{sine}} = \pi$ of the full Lorentzian sine-dilaton metric (`arXiv:2510.13986`, Eq. (9); `arXiv:2404.03535`, Sec. 6.1),
$$ds^2\big|_{\Phi_{\mathrm{sine}}=\pi} = -\bigl(2\cos(\pi - \theta_{\mathrm{dS}}) - 2\cos\pi\bigr)\,dt^2 = -(2 - 2\cos\theta_{\mathrm{dS}})\,dt^2 = -4\sin^2\!\left(\frac{\theta_{\mathrm{dS}}}{2}\right) dt^2. \tag{2.17}$$
Thus the exact proper time of the inertial observer at the static pole $\Phi_{\mathrm{sine}} = \pi$ is
$$t_{\mathrm{pode}} = 2\sin\!\left(\frac{\theta_{\mathrm{dS}}}{2}\right) t \;\xrightarrow{\theta_{\mathrm{dS}}\ll 1}\; \theta_{\mathrm{dS}}\,t = t_s. \tag{2.18}$$
Now rewrite the classical sine-dilaton symplectic 2-form $\omega = dt \wedge dH_{\mathrm{grav}}$ with $H_{\mathrm{grav}} = -\frac{\cos(\pi - \theta_{\mathrm{dS}})}{2|\log q|} = +\frac{\cos\theta_{\mathrm{dS}}}{2|\log q|}$ and $E_{\max} = \frac{1}{2|\log q|}$:
$$dH_{\mathrm{grav}} = -\frac{\sin\theta_{\mathrm{dS}}}{2|\log q|}\,d\theta_{\mathrm{dS}} = -\frac{2\sin(\theta_{\mathrm{dS}}/2)\cos(\theta_{\mathrm{dS}}/2)}{2|\log q|}\,d\theta_{\mathrm{dS}} = 2\sin\!\left(\frac{\theta_{\mathrm{dS}}}{2}\right) d\!\left(-\frac{\sin(\theta_{\mathrm{dS}}/2)}{|\log q|}\right). \tag{2.19}$$
Since $d\theta_{\mathrm{dS}} \wedge d\theta_{\mathrm{dS}} = 0$, we obtain the **exact** canonical identity valid for all $\theta_{\mathrm{dS}} \in (0, \pi)$:
$$\omega = dt \wedge dH_{\mathrm{grav}} = dt_{\mathrm{pode}} \wedge dH_{\mathrm{pode}}, \qquad H_{\mathrm{pode}} \equiv -\frac{\sin(\theta_{\mathrm{dS}}/2)}{|\log q|} = -\sqrt{\frac{E_{\max} - H_{\mathrm{grav}}}{|\log q|}}. \tag{2.20}$$

Here $t$ is the unscaled coordinate, so its interval is $\chi$. The derivative of the negative root in (2.20) with respect to classical energy is $[2\sqrt{h(E_{\max}^{\rm cl}-E)}]^{-1}=1/a_p>0$. This is the forward choice. The positive root has the other orientation. Quantizing the negative root using the exact edge (2.2) is a possible prescription. A classical change of canonical coordinates by itself proves no limit for an unbounded chord observable. The suite's positive-root thermal filtering also differs from $v$, because its exponent is nonlinear in energy. The earlier (2.23) is withdrawn.

### 2.4 Size of the first forbidden Jacobi entry

Let $X=T/E_{\max}$ at the exact finite-$q$ edge and $H_+=\sqrt{E_{\max}/h}\sqrt{1-X}$. Then $\|X\|\le1$ and its fixed off-diagonal entries have magnitude $\sqrt{1-e^{-2nh}}/2$. The binomial series for the square root is absolutely summable even at the spectral endpoints (coefficients decay as $k^{-3/2}$). Odd powers cannot connect 0 and 2. The quadratic term contains
$$\langle2|X^2|0\rangle=\tfrac14\sqrt{(1-e^{-2h})(1-e^{-4h})}=h/\sqrt2+O(h^2).$$
For all $k\ge4$ the absolute matrix element of $X^k$ is at most $\|X^2|2\rangle\|\ \|X^2|0\rangle\|=O(h^2)$. Each of these two norms is $O(h)$ by the finitely many length-two paths at fixed sites. Multiplying the coefficient $-1/8$ and the summed remainder by $\sqrt{E_{\max}/h}=(1+O(h))/(\sqrt2 h)$ gives
$$\langle2|H_+|0\rangle=-1/16+O(h),\qquad \langle2|hH_+|0\rangle=-h/16+O(h^2).$$
The entry for the forward root has the opposite sign. In fact at every finite $q$ the even paths have nonnegative products and the nonconstant square-root coefficients are negative, so the entry cannot vanish. The rate concerns this fixed entry only.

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


Assume equality on a real open interval with finite $D_0=D(0)$. Taking cosh gives an identity between (4.3) and $\cosh(D_0+2\log\cosh(\tau/2)/c)$. Both are real analytic on the full real axis, even where the geodesic expression using arcosh may cease to be timelike. The identity therefore extends to all real arguments. The right hand side grows exponentially at positive infinity, forcing $a_-b_+>0$ and then $c=1$ by the growth exponent.

- Setting $c = 1$ and exponentiating $D(\tau) = D_0 + 2\log\cosh(\tau/2)$ gives $e^{D(\tau)} = e^{D_0}\cosh^2(\tau/2) = \frac{e^{D_0}}{2}(\cosh\tau + 1)$, and hence
  $$\cosh D(\tau) = \frac{1}{2}\!\left(e^{D(\tau)} + e^{-D(\tau)}\right) = \frac{e^{D_0}}{4}(\cosh\tau + 1) + \frac{e^{-D_0}}{\cosh\tau + 1}. \tag{4.4}$$
  Setting $z = e^\tau$, Eq. (4.3) is a **Laurent polynomial** $\frac{1}{2}a_- b_+ z + \frac{1}{2}a_+ b_- z^{-1} + C$, which is holomorphic on $\mathbb{C}\setminus\{0\}$ and has zero Fourier harmonics $e^{-k\tau}$ for all $k \ge 2$. By contrast, Eq. (4.4) equals
  $$\frac{e^{D_0}}{8}(z + z^{-1} + 2) + \frac{2 e^{-D_0} z}{(z + 1)^2}, \tag{4.5}$$
  which has a **double pole at $z = -1$** with nonzero leading Laurent coefficient $-2 e^{-D_0}$ (equivalently, its large-$\tau$ expansion contains infinitely many nonzero harmonics $2 e^{-D_0}\sum_{k=1}^\infty (-1)^{k-1} k\, e^{-k\tau}$). This is a contradiction, proving (1).


For the divergent-cutoff statement (2), divide (4.3) by $\cosh D_0$. The constant term tends to zero and the nonnegative coefficients of the exponentials sum to a quantity tending to one. On a subsequence the limit is $A e^\tau+(1-A)e^{-\tau}$ for $0\le A\le1$. Thus $D-D_0$ tends to the logarithm of this expression. Equality after any fixed positive normalization with the desired even function on an open interval would force $A=1/2$ by real analyticity and evenness. The large-time slope would then force normalization one, but $\log\cosh\tau$ has twice the target's second derivative at zero. This proves (2) for fixed normalization.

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


## 5. Theorem 4. Prescribed weights and an inverse construction

The comparison class is fixed by the observable chosen before fitting the target. Proper length gives unit weight. The areal factor of a spherical reduction is proportional to $r^{d-1}$ and a single JT dilaton insertion on the positive side gives $r=\Phi_{\rm dS}/\theta_{\rm dS}$. The finite-time failures below concern these prescriptions with the stated anchors. Allowing a new function of that same scalar changes the answer.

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


### 5.5 Pole-anchored increasing branch

Assume a regular pole-to-turning-point family for which the normalized potential coordinate $u$ starts at zero, increases strictly to one, and has a locally absolutely continuous inverse up to each $u<1$. Take the same branch back to the pole and subtract the zero-time value. By Hamilton–Jacobi ($\frac{d}{d\tau}(-i\mathcal{V}_W) = p$), the increment equals $2\log\cosh(\tau/2)$ for all positive times if and only if $p(\tau) = \tanh(\tau/2)$, i.e. $\tau(p) = 2\operatorname{arctanh}(p)$ for $p \in [0, 1)$. Setting $u(r) \equiv \sqrt{V_{\mathrm{eff}}(r)} = W(r)\sqrt{1 - r^2} \in [0, 1]$ (increasing on $[0, r_a]$) and $f(u) \equiv \frac{dr^*}{du}$ (where $r^* = \operatorname{arctanh} r$), the boundary-time integral becomes the Abel equation
$$\operatorname{arctanh}(p) = \int_0^p \frac{p\,f(u)}{\sqrt{p^2 - u^2}}\,du \iff \frac{\operatorname{arctanh}(\sqrt{x})}{\sqrt{x}} = \int_0^x \frac{g(y)\,dy}{\sqrt{x - y}}, \qquad x = p^2,\;\; y = u^2,\;\; g(y) = \frac{f(\sqrt{y})}{2\sqrt{y}}. \tag{5.18}$$
Applying Abel's inversion formula term by term to $\frac{\operatorname{arctanh}(\sqrt{x})}{\sqrt{x}} = \sum_{n=0}^\infty \frac{x^n}{2n+1}$ gives
$$g(y) = \frac{1}{\pi}\frac{d}{dy}\int_0^y \frac{dx}{\sqrt{y - x}}\sum_{n=0}^\infty \frac{x^n}{2n+1} = \frac{1}{\pi}\sum_{n=0}^\infty \frac{2^{2n}(n!)^2}{(2n+1)!}\,y^{n - 1/2} = \frac{\arcsin(\sqrt{y})}{\pi\,y\sqrt{1 - y}}, \tag{5.19}$$

using the power series of $\arcsin u/\sqrt{1-u^2}$ on compact subintervals of $|u|<1$. The resulting normalized weight on the sampled branch is

$$\frac{dr^*}{du} = f(u) = \frac{2}{\pi}\frac{\arcsin u}{u\sqrt{1 - u^2}}, \qquad r^*(u) = \frac{2}{\pi}\int_0^u \frac{\arcsin s}{s\sqrt{1 - s^2}}\,ds, \qquad W_{\mathrm{Abel}}(r) = \frac{u(r)}{\sqrt{1 - r^2}}, \tag{5.20}$$

with accumulation surface at $r_a^* = \frac{2}{\pi}\int_0^{\pi/2} \frac{\alpha\,d\alpha}{\sin\alpha} = \frac{4G}{\pi}$ ($G \approx 0.915965594177$ is Catalan's constant), i.e. $r_a^{\mathrm{Abel}} = \tanh(4G/\pi) \approx 0.823064231680$.

Applying the Abel integral twice gives $\pi\int_0^x g(y)\,dy$ by the beta integral, proving uniqueness almost everywhere for the inverse derivative, hence uniqueness of the continuous branch with $r^*(0)=0$. Conversely (5.20) is increasing in $r^*$ as a function of $u$ and solves (5.18), so integrating $p=\tanh(\tau/2)$ from zero gives exactly $2\log\cosh(\tau/2)$. In particular $W_{\rm Abel}(\Phi_{\rm dS}/\theta_{\rm dS})$ is an explicit allowed weight if arbitrary functions of the normalized dilaton are admitted. This construction does not select it from an action. No slice in this family visits $r>r_a$. For instance the continuation with constant $W=W(r_a)$ there has decreasing $u$. Changes supported strictly beyond the peak that keep $u<1$ are invisible to this first-turning family. No uniqueness beyond it or dominance over other extrema is claimed.

## 6. Quantitative Finite-Time and Asymptotic Comparison Summary

All observables below are normalized to unit asymptotic slope as $\tau = \Delta t_s = \theta_{\mathrm{dS}}\chi \to +\infty$ ($l_{\mathrm{dS}} = 1$; restore $l_{\mathrm{dS}}$ via $\tau \to \tau/l_{\mathrm{dS}}$, asymptotic slope $1/l_{\mathrm{dS}} = 2\pi T_{\mathrm{GH}}$):

| Observable (normalized to unit asymptotic slope) | Exact formula $\Delta\mathcal{V}_{\mathrm{norm}}(\tau)$ | Small-$\tau$ behavior | Asymptotic form ($\tau \to +\infty$) | Finite-$\tau$ match to DSSYK? | Asymptotic slope match? |
| :--- | :--- | :--- | :--- | :---: | :---: |
| **DSSYK / $\mathcal{I}^\pm$-anchored** (`2510.13986`) | $2\log\cosh(\tau/2)$ | $\frac{1}{4}\tau^2 - \frac{1}{96}\tau^4$ | $\tau - 2\log 2 \approx \tau - 1.386294$ | Reference | Reference ($1$) |
| **Static-pole anchored** ($d=1$ & $d\to 1^+$ MS Sec. II) | $\lvert\tau\rvert$ | $\lvert\tau\rvert$ (linear kink) | $\tau + 0$ (excess $+2\log 2$) | **NO** | **YES** ($1$) |
| **Static-patch segment of $\mathcal{I}^\pm$ slice** | $\lvert\tau\rvert$ | $\lvert\tau\rvert$ (linear kink) | $\tau + 0$ (excess $+2\log 2$) | **NO** | **YES** ($1$) |
| **Horizon anchored, null-ray map** (MS Sec. III, $\tau=0$ ref) | $2\operatorname{arsinh}(e^{\tau/2}) - 2\operatorname{arsinh}(1)$ | $\frac{1}{\sqrt{2}}\tau + \frac{1}{8\sqrt{2}}\tau^2$ | $\tau + 2\log\frac{2}{1+\sqrt{2}} \approx \tau - 0.376453$ | **NO** | **YES** ($1$) |
| **Horizon anchored, bifurcation ref** ($\tau\to -\infty$ ref) | $2\operatorname{arsinh}(e^{\tau/2})$ | $2\operatorname{arsinh}(1) + \frac{1}{\sqrt{2}}\tau$ | $\tau + 2\log 2 \approx \tau + 1.386294$ | **NO** | **YES** ($1$) |
| **Stretched horizon** ($r_0 \in (0,1)$, e.g. $r_0 = \sqrt{3}/2$) | $2\operatorname{arsinh}(\sqrt{1-r_0^2}\sinh(\|\tau\|/2))$ | $\sqrt{1-r_0^2}\|\tau\|$ | $\tau + \log(1 - r_0^2)$ ($-2\log 2$ at $r_0=\frac{\sqrt{3}}{2}$) | **NO** | **YES** ($1$) |
| **JT-dilaton dressed** ($W(r)=r$, $d=2$ MS Sec. II) | $4\int_0^{r_{\min}}\frac{r^2\,dr}{\sqrt{p^2-r^2(1-r^2)}}$ | $\frac{1}{\pi}\tau^2 \approx 0.3183\tau^2$ | $\tau + 2\log(1+\sqrt{2}) - 2\sqrt{2} \approx \tau - 1.065680$ | **NO** | **YES** ($1$) |

| **Abel branch (5.20)** | $2\log\cosh(\tau/2)$ | $\tau^2/4+O(\tau^4)$ | $\tau-2\log 2$ | **YES** | **YES** |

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


The numerical suites check finite samples. Suite 1 compares the reversed linear convention with the forward one at probability level and tabulates a separate nonlinear preparation. A grid of finite values cannot establish its limit. The added fixed-site diagnostic uses finite Jacobi sections. Suites 2–7 test the geometric identities, selected bare geodesics, dimensional continuation and Abel quadrature. Neither the parameter scan nor the comparison table asserts an exclusion for arbitrary weights.

## 8. Sources Used

- V. Mohan and W. Sybesma, *De Sitter Complexity Grows Linearly in the Static Patch*, Phys. Rev. D 113, L121902 (2026), https://arxiv.org/abs/2508.10093
- M. P. Heller, F. Ori, J. Papalini, T. Schuhmann, and M.-T. Wang, *De Sitter holographic complexity from Krylov complexity in DSSYK*, https://arxiv.org/abs/2510.13986
- M. P. Heller, J. Papalini, and T. Schuhmann, *Krylov Spread Complexity as Holographic Complexity beyond Jackiw–Teitelboim Gravity*, Phys. Rev. Lett. 135, 151602 (2025), https://arxiv.org/abs/2412.17785
- A. Blommaert, T. G. Mertens, and J. Papalini, *The dilaton gravity hologram of double-scaled SYK*, https://arxiv.org/abs/2404.03535
- A. Blommaert, A. Levine, T. G. Mertens, J. Papalini, and K. Parmentier, *An entropic puzzle in periodic dilaton gravity and DSSYK*, JHEP 07 (2025) 093, https://arxiv.org/abs/2411.16922
- J. Maldacena, G. J. Turiaci, and Z. Yang, *Two dimensional Nearly de Sitter gravity*, JHEP 01 (2021) 139, https://arxiv.org/abs/1904.01911
- K. Okuyama, *de Sitter JT gravity from double-scaled SYK*, JHEP 08 (2025) 181, https://arxiv.org/abs/2505.08116
