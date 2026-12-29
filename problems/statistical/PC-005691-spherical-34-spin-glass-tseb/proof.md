# Critical Temperature $T_{\mathrm{SEB}}$ of the Weak-to-Strong Ergodicity-Breaking Transition in the Spherical $(3+4)$-Spin Glass

**Problem:** Physics Commons PC-5691 (`PC-005691`)  
**Result:**
$$\frac{T_{\mathrm{SEB}}}{T_{\mathrm{MCT}}} = 1.03645 \pm 0.00025 \qquad \bigl([1.03620,\, 1.03670],\ \ T_{\mathrm{SEB}} = 0.83451 \pm 0.00020\bigr)$$
supported by a direct numerical-evidence bracket $T_{\mathrm{SEB}} / T_{\mathrm{MCT}} \in (1.03620,\, 1.03670)$ at grid size $L = 513$ up to $t \approx 3.2\times 10^7$, energy-rate separatrix $a_E(t)$ in $[1.03625,\, 1.03645]$, all nine consistent scaling and crossing estimators spanning $[1.03621,\, 1.03664]$ (including the $q_0(T)$ power-law fit $1.036642 \pm 0.000024$), and empirical discretization uncertainty $|\delta E_{\mathrm{num}}| \sim 1.3\times 10^{-7}$ (conservative estimate $\sim 2\times 10^{-7}$), $|\delta T_{\mathrm{num}}| < 5\times 10^{-5}\,T_{\mathrm{MCT}}$.

---

## 1. Model Definition and Exact Dynamical Mean-Field Equations

Consider $N$ real spins $\sigma = (\sigma_1, \dots, \sigma_N) \in \mathbb{R}^N$ constrained to the sphere $\|\sigma\|^2 = \sum_{i=1}^N \sigma_i^2 = N$, with centered Gaussian Hamiltonian $\mathcal{H}[\sigma]$ defined by the covariance
$$\overline{\mathcal{H}[\sigma]\,\mathcal{H}[\sigma']} = N\, f\!\left(\frac{\sigma \cdot \sigma'}{N}\right), \qquad f(q) = \frac{1}{2}\bigl(q^3 + q^4\bigr).$$
This normalization satisfies $f(1) = 1$, $f'(1) = 7/2$, $f''(1) = 9$, and coincides identically with Folena, Franz, and Ricci-Tersenghi (PRX 2020, `arXiv:1903.01421`), Citro and Ricci-Tersenghi (PRL 2025, `arXiv:2504.12367`), Lang, Sachdev, and Diehl (PRL 2025, `arXiv:2504.06849`, $\lambda = 1/2$), and Lang, Citro, Leuzzi, and Ricci-Tersenghi (`arXiv:2604.06309`).

The initial configuration $\sigma(0)$ is drawn from the equilibrium Gibbs measure at inverse temperature $\beta_0 = 1/T$, and at $t = 0$ the bath temperature is quenched to $T_f = 0$, evolving under relaxational spherical gradient flow
$$\partial_t \sigma_i(t) = -\mu(t)\sigma_i(t) - \frac{\partial \mathcal{H}}{\partial \sigma_i}\bigl[\sigma(t)\bigr], \qquad \|\sigma(t)\|^2 = N.$$
Taking $N \to \infty$ before $t \to \infty$, the disorder- and initial-condition-averaged two-time correlation $C(t, t') = N^{-1}\sum_i \overline{\langle \sigma_i(t)\sigma_i(t')\rangle}$ and causal response $R(t, t') = N^{-1}\sum_i \partial \overline{\langle \sigma_i(t)\rangle}/\partial h_i(t')$ obey the exact closed Volterra integro-differential Dynamical Mean-Field Equations (DMFE) for $t \ge t' \ge 0$:
$$\begin{aligned}
\partial_t C(t, t') &= -\mu(t) C(t, t') + \int_0^t ds\, f''(C(t, s)) R(t, s) C(s, t') + \int_0^{t'} ds\, f'(C(t, s)) R(t', s) + \beta_0 f'(C(t, 0)) C(t', 0), \\
\partial_t R(t, t') &= -\mu(t) R(t, t') + \int_{t'}^t ds\, f''(C(t, s)) R(t, s) R(s, t'),
\end{aligned}$$
with boundary conditions $C(t, t) = 1$, $R(t, t^+) = 1$, $R(t, t') = 0$ for $t < t'$, Lagrange multiplier
$$\mu(t) = T_f + \int_0^t ds\, \bigl[f''(C(t, s)) C(t, s) + f'(C(t, s))\bigr] R(t, s) + \beta_0 f'(C(t, 0)) C(t, 0),$$
and energy density
$$E(t) = -\int_0^t ds\, f'(C(t, s)) R(t, s) - \beta_0 f(C(t, 0)).$$
At $T_f = 0$, we seek the upper critical initial temperature $T_{\mathrm{SEB}} / T_{\mathrm{MCT}}$ separating the **strong ergodicity-breaking (strong-glass)** phase ($q_0 \equiv \lim_{t\to\infty} C(t, 0) > 0$, $E_\infty(T) < E_{\mathrm{th}}$) from the **weak ergodicity-breaking (weak-glass)** phase ($q_0 = 0$, $E_\infty(T) = E_{\mathrm{th}}$).

---

## 2. Exact Analytical Benchmarks and Non-Perturbative Theorems

### 2.1 Exact Static, Mode-Coupling, Marginality, and State-Following Constants

Setting $T_f = T$ in equilibrium ($C(t,t') = C(t-t')$, $R(\tau) = -\beta\,\partial_\tau C(\tau)$), integrating by parts in the $t' = 0$ DMFE yields the exact equilibrium plateau equation $T^2 = f'(q)(1-q)/q$. Maximizing $g(q) = \frac{1}{2}(3q + 4q^2)(1-q)$ over $q \in (0, 1)$ gives $12q^2 - 2q - 3 = 0$, hence:
$$q_1 = \frac{1 + \sqrt{37}}{12} \approx 0.590230210858185, \qquad T_{\mathrm{MCT}} = \sqrt{\frac{37\sqrt{37} + 55}{432}} = \frac{21}{2\sqrt{37\sqrt{37} - 55}} \approx 0.805165921509226.$$
The equilibrium marginality identity $(1-q_1)^2 f''(q_1) = T_{\mathrm{MCT}}^2$ holds identically. Solving the exact 1RSB zero-complexity equation $q f(q)/[(1-q)f'(q)] + \ln(1-q) + q = 0$ yields the static Kauzmann transition $q_K \approx 0.7326194088$, $T_K \approx 0.7621386529 = 0.9465609913\,T_{\mathrm{MCT}}$.

At $T_f = 0$, marginal stability of the Hessian spectrum (shifted Wigner semicircle touching zero) fixes
$$\mu_{\mathrm{mg}} = 2\sqrt{f''(1)} = 6, \qquad \chi_{\mathrm{mg}} = \frac{1}{\sqrt{f''(1)}} = \frac{1}{3}.$$
The Cugliandolo–Kurchan weak-ergodicity-breaking ($q_0 = 0$) solution has constant aging effective inverse temperature $y_0 = x_{\mathrm{th}}$ and threshold energy $E_{\mathrm{th}}$:
$$y_0 = \frac{\sqrt{f''(1)}}{f'(1)} - \frac{1}{\sqrt{f''(1)}} = \frac{11}{21} \approx 0.5238095238, \qquad E_{\mathrm{th}} = \frac{f(1)-f'(1)}{\sqrt{f''(1)}} - \frac{f(1)\sqrt{f''(1)}}{f'(1)} = -\frac{71}{42} \approx -1.690476190476190,$$
with asymptotic total integrated susceptibility $\chi_{\mathrm{tot}}^{\mathrm{WEB}}(\infty) = \chi_{\mathrm{mg}} + y_0 = 6/7 \approx 0.8571428571$.

For low initial temperatures $T \le T_{\mathrm{SF}}$, the quench arrests without aging in a stable local minimum (replica-symmetric state-following / FM phase) obeying $\beta_0 f'(q_{12})(1-q_{12}^2) = f'(1)\chi q_{12}$ and $\chi^{-1} = f'(1)\chi + \beta_0 f'(q_{12}) q_{12}$. The Hessian gap closes at $\chi = \chi_{\mathrm{mg}} = 1/3$, defining the exact lower critical (state-following spinodal) temperature:
$$q_{12,\mathrm{SF}} = \sqrt{1 - \frac{f'(1)}{f''(1)}} = \sqrt{\frac{11}{18}} \approx 0.7817359600, \qquad T_{\mathrm{SF}} = T_{c_l} = \frac{f'(q_{12,\mathrm{SF}})}{q_{12,\mathrm{SF}}\sqrt{f''(1)}} \approx 0.7982753874 = 0.9914420942\,T_{\mathrm{MCT}},$$
with spinodal energy $E_{\mathrm{SF}} = -\chi_{\mathrm{mg}} f'(1) - \beta_{\mathrm{SF}} f(q_{12,\mathrm{SF}}) \approx -1.6998061914 < E_{\mathrm{th}}$.

### 2.2 Theorem 1 (Exact Non-Perturbative Response–Correlation Identity)

**Theorem 1.** *For any smooth covariance $f(q)$ and any $\beta_0, T_f \ge 0$, every solution of the DMFE satisfies identically for all $t \ge 0$:*
$$R(t, 0) \equiv C(t, 0) - \beta_0 \int_0^t ds\, f'(C(s, 0)) R(t, s).$$

*Proof.* Define the linear Volterra integro-differential operator $(\mathcal{L}_t g)(t) \equiv \partial_t g(t) + \mu(t) g(t) - \int_0^t ds\, f''(C(t, s)) R(t, s) g(s)$. Setting $t' = 0$ in the DMFE gives $(\mathcal{L}_t R(\cdot, 0))(t) = 0$ and $(\mathcal{L}_t C(\cdot, 0))(t) = \beta_0 f'(C(t, 0))$ with identical initial data $R(0, 0) = C(0, 0) = 1$. For every $s \ge 0$, the causal response satisfies $(\mathcal{L}_t R(\cdot, s))(t) = 0$ for $t > s$ with $R(s^+, s) = 1$. Define $h(t) \equiv R(t, 0) + \beta_0 \int_0^t ds\, f'(C(s, 0)) R(t, s)$. Differentiating with respect to $t$ and exchanging the order of integration in the double integral via Fubini's theorem yields
$$(\mathcal{L}_t h)(t) = (\mathcal{L}_t R(\cdot, 0))(t) + \beta_0 f'(C(t, 0)) R(t, t^+) + \beta_0 \int_0^t ds\, f'(C(s, 0)) (\mathcal{L}_t R(\cdot, s))(t) = \beta_0 f'(C(t, 0)) = (\mathcal{L}_t C(\cdot, 0))(t),$$
with $h(0) = 1 = C(0, 0)$. Uniqueness of solutions to linear Volterra integro-differential equations with bounded continuous kernels gives $h(t) \equiv C(t, 0)$ for all $t \ge 0$. $\square$

Theorem 1 provides both an **exact runtime numerical accuracy monitor** $\mathrm{id\_err}(t) \equiv |R(t,0) - C(t,0) + \beta_0 \int_0^t f'(C(s,0)) R(t,s)\,ds|$ and a structural obstruction against weak long-term memory:

### 2.3 Theorem 2 (Exact Failure of Weak Long-Term Memory in the Strong Glass)

**Theorem 2.** *Assume a zero-temperature quench of a mixed spherical spin glass with $f'(q) = O(q^2)$ as $q \to 0^+$ reaches a strong-glass plateau $\lim_{t\to\infty} C(t, 0) = q_{12} > 0$ with bounded total integrated response $\chi_{\mathrm{tot}}(\infty) = \lim_{t\to\infty} \int_0^t R(t,s)\,ds < \infty$. Then*
$$R(\infty, 0) + \beta_0 \lim_{t\to\infty} \int_0^t ds\, \bigl[f'(C(s, 0)) - f'(q_{12})\bigr] R(t, s) = q_{12}\left(1 - \beta_0 \frac{f'(q_{12})}{q_{12}} \chi_{\mathrm{tot}}(\infty)\right).$$
*In particular, for the $(3+4)$-spin glass near $T_{\mathrm{SEB}}$ where $\chi_{\mathrm{tot}}(\infty) \le 6/7$, the right-hand side is strictly positive for every $0 < q_{12} < 0.4171$. Consequently, weak long-term memory ($\lim_{t\to\infty} \int_0^S R(t, s)\,ds = 0$ for all fixed $S > 0$) is mathematically impossible in the strong-glass phase: $R(t, s)$ necessarily retains a permanent finite-time memory tail on $s = O(1)$ as $t \to \infty$, including $R(\infty, 0) > 0$.*

*Proof.* Subtract and add $\beta_0 f'(q_{12})\int_0^t R(t,s)\,ds = \beta_0 f'(q_{12})\chi_{\mathrm{tot}}(t)$ in Theorem 1 and take $t \to \infty$. Since $f'(q)/q = \frac{3}{2}q + 2q^2 \to 0$ as $q \to 0^+$, at $T \approx 1.03645\,T_{\mathrm{MCT}}$ ($\beta_0 \approx 1.1983$) and $\chi_{\mathrm{tot}}(\infty) \le 6/7$, solving $\beta_0 (\frac{3}{2}q + 2q^2)(6/7) = 1$ gives $q_{\mathrm{WLTM}} \approx 0.4171$. For all $0 < q_{12} < 0.4171$, the RHS is strictly positive. Because $f'(C(s,0)) - f'(q_{12}) \to 0$ as $s \to \infty$, if $\sup_{s\in[0,S]} R(t,s) \to 0$ for every fixed $S$, then both terms on the LHS would vanish as $t \to \infty$, a contradiction. $\square$

### 2.4 Theorem 3 (Zero-Temperature Energy Monotonicity & Conditional Energy Criterion)

**Theorem 3.** *For $T_f = 0$, the exact energy density $E(t)$ is monotonically non-increasing for all $t \ge 0$:*
$$\frac{dE(t)}{dt} = -\lim_{N\to\infty}\frac{1}{N}\overline{\langle \|\dot{\sigma}(t)\|^2\rangle} = -\left.\partial_t \partial_{t'} C(t, t')\right|_{t'=t} \le 0.$$
*Hence, if at any finite time $t_* < \infty$ the exact solution satisfies $E(t_*; T) < E_{\mathrm{th}} = -71/42$, then $E_\infty(T) \le E(t_*; T) < E_{\mathrm{th}}$ without any $t \to \infty$ extrapolation.*

*Proof.* Along every realization of the $T_f = 0$ spherical gradient flow $\dot{\sigma}_i = -\mu \sigma_i - \partial_{\sigma_i}\mathcal{H}$, $\frac{d}{dt}(N^{-1}\mathcal{H}[\sigma(t)]) = N^{-1}\sum_i (-\dot{\sigma}_i - \mu\sigma_i)\dot{\sigma}_i = -N^{-1}\|\dot{\sigma}(t)\|^2 \le 0$ since $\sigma\cdot\dot{\sigma} = 0$. Averaging over disorder and initial conditions and taking $N\to\infty$ gives $dE/dt \le 0$. Therefore $E_\infty(T) \le E(t_*; T)$ for every $t_* < \infty$. $\square$

**Important scope note (numerical evidence vs. mathematical proof):** Theorem 3 proves $E_\infty(T) \le E(t_*; T)$ for the *exact* DMFE solution. Translating a numerical observation $E_{\mathrm{num}}(t_*; T) < E_{\mathrm{th}}$ into $T < T_{\mathrm{SEB}}$ provides strong **numerical evidence** (rather than a model-free mathematical proof) for two distinct reasons: (i) concluding $q_0(T) > 0$ from $E_\infty(T) < E_{\mathrm{th}}$ additionally assumes the standard Cugliandolo–Kurchan property that every weak-ergodicity-breaking ($q_0 = 0$) trajectory relaxes asymptotically to $E_{\mathrm{th}} = -71/42$; and (ii) our numerical energy values are verified via empirical step/grid refinement checks (Section 4) rather than a certified interval-arithmetic error bound.

### 2.5 Exact Derivation of the Folena et al. (2020) $\approx 1.13\,T_{\mathrm{MCT}}$ Closure and Why It Overestimates $T_{\mathrm{SEB}}$

In Folena, Franz, and Ricci-Tersenghi (`arXiv:1903.01421`, Sec. VI & App. E), an approximate 1RSB ansatz assumes weak long-term memory, marginality ($\mu = 6$, $\chi = 1/3$), and constant effective inverse temperature $X(C) \equiv y_0 = 11/21$ on $C \in [q_0, 1]$ with zero response below $q_0$. Substituting this into $\mu = \mu_{\mathrm{mg}}$ yields $y_0 f'(q_0) q_0 = \beta_0 f'(q_{12}) q_{12}$, and energy difference
$$E_{\mathrm{th}} - E_\infty = \beta_0 f(q_{12}) - y_0 f(q_0) = \frac{1}{6}\bigl(y_0 q_0^4 - \beta_0 q_{12}^4\bigr) \propto q_{12}^4 \qquad (q_{12} \to 0^+),$$
which explains the approximate scaling ratio $\nu / \beta_q \approx 4$. Imposing the empirical linear closure $q_{12} = q_{12,\mathrm{SF}}\,q_0$ (connecting $(q_{12},\chi_{\mathrm{tot}}) = (0, \chi_{\mathrm{mg}} + y_0)$ linearly to $(q_{12,\mathrm{SF}}, \chi_{\mathrm{mg}})$) and expanding $f'(q)q = \frac{3}{2}q^3 + 2q^4$ as $q_0 \to 0^+$ yields a nontrivial solution $q_0 > 0$ iff
$$T < T_{\mathrm{onset}}^{\mathrm{Folena}} = \frac{q_{12,\mathrm{SF}}^3}{y_0} = \frac{(11/18)^{3/2}}{11/21} = \frac{7\sqrt{22}}{36} \approx 0.9120252866 = 1.1327171981\,T_{\mathrm{MCT}}.$$
This overestimates $T_{\mathrm{SEB}}$ by $+9.3\%$ for two verified structural reasons: (i) Theorem 2 proves weak long-term memory fails throughout the small-$q_{12}$ strong-glass phase, omitting a finite early-time response memory contribution from $\mu(\infty)$; and (ii) our numerical solution (Section 5.4) directly shows that $q_{12}/q_{0,\mathrm{1RSB}}$ stays near $q_{12,\mathrm{SF}} = 0.7817$ only for $T \le 1.025\,T_{\mathrm{MCT}}$, then drops sharply to $0.761$ ($1.034$), $0.733$ ($1.035$), $0.612$ ($1.036$), and $0.565$ ($1.0362$), invalidating the linear $q_0 \to 0$ extrapolation.

---

## 3. Drift-Free Split-Coordinate Implicit Multi-Scale Volterra DMFE Solver

Explicit Runge–Kutta solvers (`arXiv:2504.06849`, `arXiv:2604.06309`) are capped by absolute stability at $\Delta t = O(1/\mu_{\mathrm{mg}})$, requiring $\sim 10^6$ steps to reach $t = 10^6$ and $\sim 10^7$ steps to reach $t = 10^7$. To integrate past $t = 3\times 10^7$ across dozens of temperatures with controlled empirical error bars, we developed a **split-coordinate implicit exact-Jacobian log-time solver** (`dmfe_solver.cpp`) advancing in logarithmic steps $\Delta t = h_{\ln} t$ ($O(\log t)$ total steps; ~600 steps to reach $t = 3.2\times 10^7$).

### 3.1 Coordinate Formulation, Zero-Cancellation Grid, and Hybrid Boundary $\tau$-Stencils

Representing $C(t, \theta t)$ and $R(t, \theta t)$ on the analytically invertible Lambert-$W$ grid $\theta(y) = [\arctan(e^\gamma) - \arctan(e^{-\gamma y})]/[\arctan(e^\gamma) - \arctan(e^{-\gamma})]$, $y_i = (2i-(L-1))/(L-1)$, $\gamma = -W_{-1}(-1/t_{\max,\mathrm{ref}})$, we resolve four numerical requirements:

1. **Zero-cancellation analytic $\theta$ and $1 - \theta$:** Using $\arctan(e^x) + \arctan(e^{-x}) = \pi/2$, we compute $\theta_i = [\arctan(e^{\gamma y_i}) - \arctan(e^{-\gamma})]/\Delta$ for $y_i \le 0$ and $\bar{\theta}_i \equiv 1 - \theta_i = [\arctan(e^{-\gamma y_i}) - \arctan(e^{-\gamma})]/\Delta$ for $y_i \ge 0$, together with direct inverse `om_theta_to_u`($\bar{\theta}$) and cancellation-free $1 - \phi^{(2)}_{jk} = \bar{\theta}_j \bar{\theta}_k$, retaining full IEEE-754 double precision down to $\bar{\theta} \sim 10^{-11}$.
2. **Coordinate splitting at $\theta = 1/2$:** For $j < L/2$ ($\theta_j < 1/2$), we discretize $\partial_t|_{t'}$ directly by A-stable variable-step BDF2; for $j \ge L/2$, we rewrite $\partial_t|_{t'} = \partial_t|_{\tau} + \partial_\tau|_t$ so the fast short-$\tau$ layer is stationary in $\partial_t|_\tau$.
3. **Eliminating $O(t)$ $\mu(t)$ drift via hybrid exact-$\tau$ boundary stencils:** Standard uniform-index ($u$) finite differences at boundary rows $j \in \{L-2, L-3, L-4\}$ incur an $O(\tau_{L-2}(\gamma\Delta y)^2)$ error because $\tau(u)$ is exponential near $u = L-1$, producing a spurious linear drift $\Delta\mu \propto +t/(t_{\max,\mathrm{ref}} L^3)$ that pushes $\mu(t)$ above $6$ at $t > 10^6$. Replacing those three boundary rows with A-stable physical-$\bar{\theta}$ coordinate stencils (4-, 5-, and 6-point, precomputed once on $\bar{\theta}$ and divided by $t$) while keeping the 7th-order A-stable near-central `nc7` (`[-3..+4]`) $u$-stencil in the interior ($j \le L-5$) cuts the response-integral boundary error by $20{,}000\times$ and keeps $\mu(t) < 6.000000$ cleanly through $t = 3.2\times 10^7$.
4. **High-order history & exact $O(L^2)$ analytical Jacobian:** We use a uniform-grid Crank–Nicolson + 4th-order Gregory startup on $[0, 2.5]$ ($\Delta t_0 = 0.005$), 6th-order Gregory quadrature and 6-point Lagrange index interpolation in $\theta$, 4-point cubic Lagrange history interpolation in $t$, an optional tiny 8th-order Kreiss–Oliger filter ($\varepsilon_{\mathrm{KO}} \Delta_u^8$) to damp Nyquist checkerboard modes near the CK time-reparametrization zero mode $\mu_{\mathrm{mg}} - 2f''(1)\chi_{\mathrm{mg}} = 0$, and an exact $O(L^2)$ analytical Jacobian solved via cache-blocked OpenMP LU Chord-Newton to $\|dx\|_\infty < 10^{-11}$.

---

## 4. Validation Benchmarks and Convergence Audits ($T = 1.0377$ and $T = 1.0362$)

All benchmarks below are verified by `verify_all.py`:

1. **Exact $p = 2$ Spherical Model ($f(q) = q^2/2$, $\beta_0 = T_f = 0$) to $t = 10^8$:** Against the exact Bessel solution $C(t,0) = I_1(2t)/\sqrt{\frac{1}{2}t I_1(4t)}$, $\mu(t) = 2 I_0(4t)/I_1(4t) - 1/t$, $E(t) = -\frac{1}{2}\mu(t)$, at $L = 257$, $\varepsilon_{\mathrm{KO}} = 0$, $t = 10^8$: $|\Delta C(10^8,0)| = 3.56\times 10^{-10}$, $|\Delta \mu| = 5.46\times 10^{-8}$, $|\Delta E| = 2.73\times 10^{-8}$, $\mathrm{id\_err} = 1.1\times 10^{-22}$.
2. **Exact Equilibrium FDT ($T_f = T = 1.05\,T_{\mathrm{MCT}}$):** At $t = 5\times 10^3$ ($L = 193$, live in `verify_all.py`), $E_{\mathrm{eq}} = -\beta = -1.18283800$, $\mu_{\mathrm{eq}} = T + \frac{7}{2}\beta = 4.98535733$, and $\chi_{\mathrm{tot}}(\infty) = \beta$ are preserved to $|\Delta E| = 3.8\times 10^{-9}$, $|\Delta \mu| = 3.1\times 10^{-9}$, $|\Delta \chi| = 8.9\times 10^{-8}$, with $\mathrm{id\_err} = 3.6\times 10^{-15}$.
3. **Exact Pure $p = 3$ Spherical Model ($f(q) = q^3/2$, $T_{\mathrm{MCT}} = \sqrt{3/8}$, $E_{\mathrm{th}} = -\sqrt{4/3}$):**
   - At $T = 0.990\,T_{\mathrm{MCT}}$, the solver arrests at the exact analytical FM fixed point $q_{12} = 0.7553367990$, $\mu = 3.4741192939$, $E = -1.15803976463$ with errors $|\Delta q_{12}| = 1.9\times 10^{-8}$, $|\Delta \mu| = 1.9\times 10^{-8}$, $|\Delta E| = 6.2\times 10^{-9}$.
   - At $T = 1.005\,T_{\mathrm{MCT}}$, the solver escapes directly to weak glass ($C(10^6,0) = 0.0903$, $\gamma_{\mathrm{eff}} = 0.3576$, $E > E_{\mathrm{th}}$), confirming zero strong-glass phase ($T_{\mathrm{SEB}} = T_{\mathrm{MCT}}$) in pure $p=3$.
4. **Completely Independent Uniform-Grid Crank–Nicolson Reference (`dmfe_uniform_ref.cpp`):** Zero $\theta$-grid, zero Lambert-$W$ map, zero $\partial_\tau$ FD, zero BDF2, zero LU. At $T = 1.0377\,T_{\mathrm{MCT}}$, $t = 10.0$, Richardson-extrapolating $\Delta t = 0.025 \to 0.0125 \to 0$ gives $C = 0.78656689$, $\mu = 5.90830789$, $E = -1.673705374$, agreeing with `dmfe_solver` ($C = 0.78655918$, $\mu = 5.90829799$, $E = -1.673702270$) to $|\Delta C| = 7.7\times 10^{-6}$, $|\Delta \mu| = 9.9\times 10^{-6}$, $|\Delta E| = 3.1\times 10^{-6}$.
5. **5-Knob Discretization Convergence Audit at $T = 1.0377\,T_{\mathrm{MCT}}$ (Stage 3A, cubic-interpolated at $t = 1.81644\times 10^6$):**

| Configuration | $\Delta C$ (vs $L=513$) | $\Delta E$ (vs $L=513$) | $\gamma_{\mathrm{eff}}(10^6\to 1.8\times 10^6)$ | $\gamma_{\mathrm{eff}}(1.8\times 10^6\to 3.2\times 10^6)$ | $\mathrm{id\_err}$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $L=257,\ h_{\ln}=0.03,\ \Delta t_0=0.005,\ \varepsilon_{\mathrm{KO}}=0$ | `-1.50e-5` | `-8.41e-8` | `0.11709 -> 0.11771` | — | `6.2e-7` |
| $L=385,\ h_{\ln}=0.03,\ \Delta t_0=0.005,\ \varepsilon_{\mathrm{KO}}=0$ | `-1.08e-6` | `-4.44e-9` | `0.11701 -> 0.11774` | `0.12092` | `6.7e-7` |
| $L=385,\ h_{\ln}=0.03,\ \Delta t_0=0.005,\ \varepsilon_{\mathrm{KO}}=0.05$ | `-5.32e-7` | `-1.40e-8` | `0.11701 -> 0.11773` | `0.12088` | `6.7e-7` |
| $L=385,\ h_{\ln}=0.03,\ \Delta t_0=0.0025,\ \varepsilon_{\mathrm{KO}}=0$ | `-5.70e-8` | `-9.43e-9` | `0.11701 -> 0.11774` | `0.12090` | `4.9e-7` |
| $L=385,\ h_{\ln}=0.015,\ \Delta t_0=0.005,\ \varepsilon_{\mathrm{KO}}=0$ | `+3.47e-4` | `-4.14e-8` | `0.11624 -> 0.11661` | `0.11922` | `3.7e-7` |
| $L=513,\ h_{\ln}=0.03,\ \Delta t_0=0.005,\ \varepsilon_{\mathrm{KO}}=0.02$ | `0` (`0.1718238`) | `0` (`-1.69044459`) | `0.11701 -> 0.11773` | `0.12088` | `6.8e-7` |

At $t = 1.822\times 10^7$, $L=385$ ($\varepsilon_{\mathrm{KO}}=0.05$) and $L=513$ ($\varepsilon_{\mathrm{KO}}=0.02$) agree to $|\Delta C| = 1.83\times 10^{-5}$ and $|\Delta E| = 2.27\times 10^{-7}$.

6. **Half-Step Log-Time Refinement Audit at $T = 1.0362\,T_{\mathrm{MCT}}$ (Stage 3B, `data/convergence_T10362.csv`):**
   To directly test the energy-crossing sensitivity to the log-time step $h_{\ln}$ at $T = 1.0362\,T_{\mathrm{MCT}}$, we ran $L = 385$ with half the log-time step ($h_{\ln} = 0.015$, $\Delta t_0 = 0.005$, $\varepsilon_{\mathrm{KO}} = 0.05$ up to $t = 1.010\times 10^7$, cross-checked against $\varepsilon_{\mathrm{KO}} = 0$ to $|\Delta E| = 4.3\times 10^{-9}$ at $t = 1.01\times 10^6$). Comparing via 4-point cubic interpolation in $\ln t$ against archived $L = 513$ and $L = 385$ ($h_{\ln} = 0.030$):

| $t$ | $E(h_{\ln}=0.015) - E_{\mathrm{th}}$ | $\Delta E$ vs $L=513\ (h_{\ln}=0.030)$ | $\Delta E$ vs $L=385\ (h_{\ln}=0.030)$ | $\Delta C$ vs $L=513$ | $\mathrm{id\_err}$ ($h_{\ln}=0.015$) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `1.005e+06` | `+4.600e-06` | `-8.84e-08` | `-7.51e-08` | `+2.38e-04` | `4.11e-07` |
| `1.797e+06` | `+1.996e-06` | `-9.26e-08` | `-7.91e-08` | `+3.26e-04` | `3.92e-07` |
| `3.163e+06` | `+4.567e-07` | `-1.02e-07` | `-8.80e-08` | `+4.34e-04` | `3.75e-07` |
| `5.654e+06` | **`-5.039e-07`** | `-1.20e-07` | `-1.06e-07` | `+5.73e-04` | `3.59e-07` |
| `1.010e+07` | **`-1.068e-06`** | `-1.31e-07` | `-1.16e-07` | `+7.38e-04` | `3.48e-07` |

Key findings from this refinement audit:
- **Updated empirical energy discretization error:** Halving $h_{\ln} = 0.030 \to 0.015$ shifts $E(t; 1.0362)$ by `-8.8e-8` to `-1.31e-7` over $t \in [10^6, 10^7]$ (matching independent step-halving observations of $\sim 10^{-7}$). Because BDF2 has $O(h_{\ln}^2)$ leading truncation error, Richardson scaling ($\frac{4}{3} \times 1.31\times 10^{-7} \approx 1.75\times 10^{-7}$) plus spatial grid uncertainty ($L = 385 \to 513$: $\sim 1.5\times 10^{-8}$ at $10^7$) yields a **revised conservative empirical energy discretization error of $|\delta E_{\mathrm{num}}| \sim 2\times 10^{-7}$** (superseding our earlier underestimate of $5\times 10^{-8}$).
- **Direction of shift strengthens the $E < E_{\mathrm{th}}$ crossing:** Refining $h_{\ln}$ moves $E(t; 1.0362)$ **further below** $E_{\mathrm{th}}$ (from $E_{\mathrm{th}} - 9.37\times 10^{-7}$ to $E_{\mathrm{th}} - 1.068\times 10^{-6}$ at $t = 1.01\times 10^7$), while $\mathrm{id\_err}$ drops nearly by half ($6.43\times 10^{-7} \to 3.48\times 10^{-7}$). At $t = 2.84\times 10^7$ ($L = 513$), $E_{\mathrm{th}} - E = 1.409\times 10^{-6}$ remains $\approx 7\times$ larger than the conservative $2\times 10^{-7}$ empirical error estimate (and $1.068\times 10^{-6}$ at $t = 1.01\times 10^7$ with $h_{\ln} = 0.015$ is $> 5\times$ larger).
- **Equivalent temperature discretization error budget:** Using $\partial C(10^7)/\partial(T/T_{\mathrm{MCT}}) \approx -22.36$ and $\partial E(10^7)/\partial(T/T_{\mathrm{MCT}}) \approx +2.04\times 10^{-2}$ near $T = 1.0362$, the $h_{\ln} = 0.030 \to 0$ Richardson shift corresponds to $\delta T_C \approx +4.4\times 10^{-5}\,T_{\mathrm{MCT}}$ in $C$ and $\delta T_E \approx +8.5\times 10^{-6}\,T_{\mathrm{MCT}}$ in $E$, while $L$, $\Delta t_0$, and $\varepsilon_{\mathrm{KO}}$ each contribute $< 5\times 10^{-6}\,T_{\mathrm{MCT}}$. Thus the **total empirical discretization error budget is $|\delta T_{\mathrm{num}}| < 5\times 10^{-5}\,T_{\mathrm{MCT}}$** (more than $5\times$ smaller than our final uncertainty $\pm 0.00025\,T_{\mathrm{MCT}}$).

---

## 5. Determination of $T_{\mathrm{SEB}} / T_{\mathrm{MCT}}$ via All Diagnostics & Full Estimator Reconciliation

We integrated 28 temperatures across $T/T_{\mathrm{MCT}} \in [1.001, 1.042]$ at $L = 385$ up to $t = 1.8\text{–}3.0\times 10^7$, and 7 temperatures across the tight critical window $T/T_{\mathrm{MCT}} \in \{1.0362, 1.0363, 1.0364, 1.0365, 1.0367, 1.0368, 1.0377\}$ at $L = 513$ up to $t = 2.84\text{–}3.195\times 10^7$ (`data/tight_bracket_L513.csv`).

### 5.1 Diagnostic 1: Direct Numerical-Evidence Bracket & Energy-Rate Separatrix ($L = 513$)

At $L = 513$ ($\mu < 6.0$ and $\mathrm{id\_err} \approx 5\text{–}6\times 10^{-7}$ throughout):

| $T / T_{\mathrm{MCT}}$ | $t_{\max}$ | $C(t_{\max}, 0)$ | $E(t_{\max}) - E_{\mathrm{th}}$ | $\gamma_{\mathrm{eff}}(t)$ (last 5 intervals) | $a_E(t) = -\frac{d\ln(-dE/d\ln t)}{d\ln t}$ (last 5) | Numerical Evidence Diagnosis |
| :---: | :---: | :---: | :---: | :--- | :--- | :--- |
| `1.0362` | `2.838e7` | `0.160971` | **`-1.409e-06`** | `0.07661 -> 0.07071 -> 0.06515 -> 0.05994 -> 0.05548` | `0.879 -> 0.892 -> 0.917 -> 0.939 -> 0.968` | **Strong-glass evidence** ($E < E_{\mathrm{th}}$, confirmed at $h_{\ln}=0.015$) |
| `1.0363` | `3.195e7` | `0.156947` | `+5.307e-07` | `0.07925 -> 0.07392 -> 0.06903 -> 0.06462 -> 0.06050` | `0.856 -> 0.862 -> 0.877 -> 0.886 -> 0.896` | Strong / Separatrix (rising $a_E$) |
| `1.0364` | `3.195e7` | `0.153887` | `+2.437e-06` | `0.08194 -> 0.07722 -> 0.07308 -> 0.06958 -> 0.06652` | `0.834 -> 0.833 -> 0.837 -> 0.835 -> 0.830` | **Separatrix / Weak** ($a_E$ peaks & turns down) |
| `1.0365` | `3.195e7` | `0.150793` | `+4.280e-06` | `0.08468 -> 0.08061 -> 0.07729 -> 0.07482 -> 0.07300` | `0.812 -> 0.804 -> 0.799 -> 0.784 -> 0.766` | Weak-glass trend ($a_E$ plunges) |
| `1.0367` | `3.195e7` | `0.144480` | `+7.763e-06` | `0.09032 -> 0.08769 -> 0.08623 -> 0.08618 -> 0.08773` | `0.769 -> 0.748 -> 0.724 -> 0.688 -> 0.637` | **Weak-glass evidence** ($\gamma_{\mathrm{eff}}$ turns up!) |
| `1.0368` | `3.195e7` | `0.141341` | `+9.416e-06` | `0.09319 -> 0.09133 -> 0.09089 -> 0.09223 -> 0.09538` | `0.749 -> 0.720 -> 0.688 -> 0.641 -> 0.585` | **Weak-glass evidence** ($\gamma_{\mathrm{eff}}$ surges up!) |
| `1.0377` | `1.822e7` | `0.125477` | `+2.261e-05` | `0.11773 -> 0.12088 -> 0.12751 -> 0.13897 -> 0.15737` | `0.634 -> 0.582 -> 0.507 -> 0.417 -> 0.305` | **Weak-glass evidence** (Lang2025 claim!) |

Three sharp numerical-evidence conclusions follow from this table (explicitly presented as numerical evidence, not proven bounds):
1. **Lower numerical evidence ($T_{\mathrm{SEB}} / T_{\mathrm{MCT}} > 1.03620$):** At $T = 1.0362\,T_{\mathrm{MCT}}$, $E(t)$ crosses below $E_{\mathrm{th}} = -71/42$ by $t = 5.75\times 10^6$ ($L = 513, h_{\ln} = 0.030$) and reaches $E_{\mathrm{th}} - 1.409\times 10^{-6}$ at $t = 2.838\times 10^7$ ($\approx 7\times$ larger than the conservative empirical energy discretization estimate $|\delta E_{\mathrm{num}}| \sim 2\times 10^{-7}$), and crosses even further below $E_{\mathrm{th}}$ when the log-time step is halved to $h_{\ln} = 0.015$ ($E_{\mathrm{th}} - 1.068\times 10^{-6}$ at $t = 1.010\times 10^7$). Combined with Theorem 3 ($dE/dt \le 0$) and the standard assumption that every $q_0 = 0$ solution relaxes asymptotically to $E_{\mathrm{th}}$, this provides strong numerical evidence for $T_{\mathrm{SEB}} / T_{\mathrm{MCT}} > 1.03620$.
2. **Upper numerical evidence ($T_{\mathrm{SEB}} / T_{\mathrm{MCT}} < 1.03670$):** Directly at $L = 513$ up to $t = 3.195\times 10^7$, $\gamma_{\mathrm{eff}}(t)$ passes through a clean local minimum and accelerates upward at **both** $T = 1.0367\,T_{\mathrm{MCT}}$ ($t_{\min} = 1.03\times 10^7$, $\gamma_{\min} = 0.08600$, rising to $0.08773$ at $3.195\times 10^7$, $E - E_{\mathrm{th}} = +7.76\times 10^{-6}$) and $T = 1.0368\,T_{\mathrm{MCT}}$ ($t_{\min} = 6.58\times 10^6$, $\gamma_{\min} = 0.09083$, surging to $0.09538$, $E - E_{\mathrm{th}} = +9.42\times 10^{-6}$). While a finite-time upturn of $\gamma_{\mathrm{eff}}(t)$ does not mathematically prove $q_0 = 0$ as $t \to \infty$, it matches the characteristic weak-glass escape seen at all higher temperatures and provides strong numerical evidence for $T_{\mathrm{SEB}} / T_{\mathrm{MCT}} < 1.03670$.
3. **Energy-rate separatrix $a_E(t)$:** In the weak glass, $E(t)$ initially decelerates toward the ghost of the strong-glass branch ($a_E \sim 0.8$) before re-accelerating toward $E_{\mathrm{th}}$ along the slow weak-glass relaxation ($a_E \to 0.4$ at $t = 10^7$). Consequently, $a_E(t)$ peaks and turns downward roughly an order of magnitude earlier than $\gamma_{\mathrm{eff}}(t)$ reverses: at $L = 513$, $a_E(t)$ rises monotonically at $1.0362$ and $1.0363$, peaks and turns down at $1.0364$ ($0.837 \to 0.830$), and plunges cleanly at $1.0365$ ($0.812 \to 0.766$), suggesting a finite-time separatrix near $[1.03625,\, 1.03645]$.

### 5.2 Diagnostic 2: Strong-Side Energy-Gap $E_{\mathrm{th}} - E_\infty(T)$ and Correlation-Plateau $q_0(T)$ Scaling

Fitting $E(t) = E_\infty(T) + A_E t^{-b_E}$ and $C(t, 0) = q_0(T) + A_C t^{-b_C}$ at each strong-side temperature $T \le 1.0362\,T_{\mathrm{MCT}}$ (`scan_L385.csv`, $t \le 3\times 10^7$, plus $L = 513$ at $1.0362, 1.0363$), and then fitting power laws in $(T_{\mathrm{SEB}} - T)$ yields (all printed in `verify_all.py` Stage 5):
- **Plateau energy crossing $E_{\mathrm{plat}}(T) = E_{\mathrm{th}}$ ($L = 513$):** $E_{\mathrm{plat}}(1.0362) - E_{\mathrm{th}} = -1.80\times 10^{-6}$, $E_{\mathrm{plat}}(1.0363) - E_{\mathrm{th}} = +1.43\times 10^{-7}$, interpolating linearly to $T_{\mathrm{SEB}}/T_{\mathrm{MCT}} = 1.036293$ ($1.03629 \pm 0.00005$).
- **Energy gap $E_{\mathrm{th}} - E_\infty(T) = A (T_{\mathrm{SEB}} - T)^\nu$:**
  - $T \in [1.030, 1.0362]$ (9 points): $T_{\mathrm{SEB}}/T_{\mathrm{MCT}} = 1.036341 \pm 0.000012$ ($\nu = 1.250$),
  - $T \in [1.030, 1.0358]$ (7 points): $T_{\mathrm{SEB}}/T_{\mathrm{MCT}} = 1.036511 \pm 0.000040$ ($\nu = 1.392$).
- **Correlation plateau $q_0(T) = A_q (T_{\mathrm{SEB}} - T)^{\beta_q}$:**
  - Pre-asymptotic window $T \in [1.025, 1.0350]$ (6 points, $t \ge 3\times 10^5$): $T_{\mathrm{SEB}}/T_{\mathrm{MCT}} = 1.037727 \pm 0.000299$ ($\beta_q = 0.425$) — directly reproducing Lang et al.'s `1.0377(2)` finite-time bias!
  - Critical window $T \in [1.030, 1.0362]$ (9 points, plateau fit on $t \ge 3\times 10^5$): **$T_{\mathrm{SEB}}/T_{\mathrm{MCT}} = 1.036642 \pm 0.000024$** ($\beta_q = 0.314$).
  - Critical window $T \in [1.030, 1.0362]$ (9 points, plateau fit shifted later to $t \ge 10^6$): **$T_{\mathrm{SEB}}/T_{\mathrm{MCT}} = 1.036565 \pm 0.000024$** ($\beta_q = 0.294$).

Notice why the $q_0(T)$ power-law fit sits systematically higher (`1.03657–1.03664`) than the energy-gap (`1.03634–1.03651`) and weak-side estimators (`1.03621–1.03637`): as $T \to 1.0362$, the relaxation exponent $b_C(T)$ of $C(t, 0) - q_0 \sim t^{-b_C}$ shrinks from $1.12$ ($1.025$) down to $0.213$ ($1.0362$), leaving a $27\%$ extrapolation gap between $C(1.82\times 10^7, 0) = 0.1650$ and the fitted plateau $q_0 \approx 0.1208$ (whereas $E(t)$ relaxes much faster as $t^{-0.87}$). Moving the time-extrapolation window from $t \ge 3\times 10^5$ to $t \ge 10^6$ already lowers the $q_0(T)$ estimate by $-0.000077$ (from `1.036642` to `1.036565`); moreover, any subleading curvature or small discontinuous jump in $q_0(T)$ at $T_{\mathrm{SEB}}$ biases a continuous power-law $q_0 \sim (T_{\mathrm{SEB}} - T)^{\beta_q}$ systematically upward. Because we cannot prove a priori whether $q_0(T)$ vanishes continuously or with a small jump, we **retain** the $q_0(T)$ estimator in our full uncertainty budget rather than excluding it (Section 5.5).

### 5.3 Diagnostic 3: Weak-Side Turnaround Time $t_{\min}(T)$ and Minimum Log-Slope $\gamma_{\min}(T)$

Across all 12 weak-glass temperatures $T/T_{\mathrm{MCT}} \in [1.0367, 1.0420]$ (using clean $L = 513$ runs to $t = 3.195\times 10^7$ at $1.0367, 1.0368$ and $L = 385$ for $1.0370\text{–}1.0420$), parabolic interpolation of the local minimum of $\gamma_{\mathrm{eff}}(t)$ in $\ln t$ yields:

| $T / T_{\mathrm{MCT}}$ | `1.0420` | `1.0400` | `1.0390` | `1.0385` | `1.0380` | `1.0377` | `1.0375` | `1.0374` | `1.0372` | `1.0370` | `1.0368` ($L=513$) | `1.0367` ($L=513$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $t_{\min}(T)$ | $2.15\times 10^4$ | $7.86\times 10^4$ | $1.81\times 10^5$ | $2.91\times 10^5$ | $5.30\times 10^5$ | $7.99\times 10^5$ | $1.12\times 10^6$ | $1.34\times 10^6$ | $2.05\times 10^6$ | $3.41\times 10^6$ | $6.58\times 10^6$ | $1.03\times 10^7$ |
| $\gamma_{\min}(T)$ | `0.1572` | `0.1450` | `0.1358` | `0.1299` | `0.1225` | `0.1170` | `0.1127` | `0.1104` | `0.1051` | `0.0987` | `0.0908` | `0.0860` |

Fitting both the closest combined window $[1.0367, 1.0375]$ (6 points including $L = 513$ at $1.0367, 1.0368$) and the $L = 385$-only window $[1.0370, 1.0380]$ (6 points):
- Minimum log-slope $\gamma_{\min}(T) = A_\gamma (T - T_{\mathrm{SEB}})^b$:
  - $[1.0367, 1.0375]$ ($L = 513 + 385$): $T_{\mathrm{SEB}}/T_{\mathrm{MCT}} = 1.036301 \pm 0.000007$ ($b = 0.246$),
  - $[1.0370, 1.0380]$ ($L = 385$ only): $T_{\mathrm{SEB}}/T_{\mathrm{MCT}} = 1.036374 \pm 0.000009$ ($b = 0.226$).
- Turnaround divergence $t_{\min}(T) = C_t (T - T_{\mathrm{SEB}})^{-\zeta}$:
  - $[1.0367, 1.0375]$ ($L = 513 + 385$): $T_{\mathrm{SEB}}/T_{\mathrm{MCT}} = 1.036251 \pm 0.000024$ ($\zeta = 2.166$),
  - $[1.0370, 1.0380]$ ($L = 385$ only): $T_{\mathrm{SEB}}/T_{\mathrm{MCT}} = 1.036208 \pm 0.000028$ ($\zeta = 2.285$, trending monotonically upward from $1.03572 \to 1.03612 \to 1.03621 \to 1.03625$ as the window shrinks toward $T_{\mathrm{SEB}}^+$).

### 5.4 Diagnostic 4: Strong Long-Term Response Memory & Folena Closure Breakdown

Throughout the strong-glass phase, $R(t, 0)$ converges to a strictly positive permanent limit ($8.48\times 10^{-5}$ at $1.001\,T_{\mathrm{MCT}}$, matching Citro2025 Fig. 1; $4.63\times 10^{-4}$ at $1.030\,T_{\mathrm{MCT}}$; $3.40\times 10^{-4}$ at $1.0362\,T_{\mathrm{MCT}}$), directly confirming Theorem 2. Comparing $q_{12}$ with the 1RSB effective overlap $q_{0,\mathrm{1RSB}} = 1 - (\chi_{\mathrm{tot}} - \chi_{\mathrm{mg}})/y_0$ yields:
- $T = 1.001, 1.010, 1.020, 1.025$: $q_{12}/q_{0,\mathrm{1RSB}} = 0.784, 0.785, 0.784, 0.781$ (close to $q_{12,\mathrm{SF}} = 0.7817$),
- $T = 1.030, 1.034, 1.035, 1.036, 1.0362$: $q_{12}/q_{0,\mathrm{1RSB}} = 0.777, 0.761, 0.733, 0.612, 0.565$ (sharp breakdown of the linear closure).

### 5.5 Complete Estimator Table, Reconciliation, and Revised Final Value

To ensure full transparency, every estimator computed in `verify_all.py` is collected below:

| Estimator / Diagnostic | Fit Window / Resolution | $T_{\mathrm{SEB}} / T_{\mathrm{MCT}}$ | Formal Fit / Window Spread | Exponent / Notes |
| :--- | :--- | :---: | :---: | :--- |
| Direct numerical-evidence bracket | $L = 513$, $t \le 3.195\times 10^7$ | $(1.03620,\, 1.03670)$ | $\pm 0.00025$ | $E(1.0362) < E_{\mathrm{th}}$; $\gamma_{\mathrm{eff}}(1.0367)$ turns up |
| Energy-rate separatrix $a_E(t)$ | $L = 513$, $t \le 3.195\times 10^7$ | $[1.03625,\, 1.03645]$ | $\pm 0.00010$ | $a_E$ rises at $1.0363$, turns down at $1.0364$ |
| Plateau energy crossing $E_{\mathrm{plat}} = E_{\mathrm{th}}$ | $L = 513$ ($1.0362, 1.0363$) | `1.036293` | $\pm 0.00005$ | $-1.80\times 10^{-6} \to +1.43\times 10^{-7}$ |
| Energy gap $E_{\mathrm{th}} - E_\infty(T)$ | $[1.030, 1.0362]$ ($n=9$) | `1.036341` | $\pm 0.000012$ | $\nu = 1.250$ |
| Energy gap $E_{\mathrm{th}} - E_\infty(T)$ | $[1.030, 1.0358]$ ($n=7$) | `1.036511` | $\pm 0.000040$ | $\nu = 1.392$ |
| Correlation plateau $q_0(T)$ ($t \ge 3\times 10^5$) | $[1.030, 1.0362]$ ($n=9$) | **`1.036642`** | $\pm 0.000024$ | $\beta_q = 0.314$ (slow-$t^{-0.21}$ plateau fit) |
| Correlation plateau $q_0(T)$ ($t \ge 10^6$) | $[1.030, 1.0362]$ ($n=9$) | **`1.036565`** | $\pm 0.000024$ | $\beta_q = 0.294$ (shifts down $-7.7\times 10^{-5}$ at later $t$) |
| Turnaround divergence $t_{\min}(T)$ | $[1.0367, 1.0375]$ (incl. $L=513$) | `1.036251` | $\pm 0.000024$ | $\zeta = 2.166$ ($1.036208$ on $L=385$ $[1.0370, 1.0380]$) |
| Minimum log-slope $\gamma_{\min}(T)$ | $[1.0367, 1.0375]$ (incl. $L=513$) | `1.036301` | $\pm 0.000007$ | $b = 0.246$ ($1.036374$ on $L=385$ $[1.0370, 1.0380]$) |

**Reconciliation and final value:** Across all nine scaling/crossing diagnostics, the systematic spread (`1.03621` to `1.03664`) reflects finite-time crossover and extrapolation-ansatz systematics (substantially exceeding both single-window formal fit errors $\sim 1\text{–}4\times 10^{-5}$ and our empirical discretization error $|\delta T_{\mathrm{num}}| < 5\times 10^{-5}\,T_{\mathrm{MCT}}$). Rather than omitting the $q_0(T)$ power-law fit (`1.036642 +/- 0.000024`), we center our headline determination on the full numerical-evidence bracket $[1.03620,\, 1.03670]$, which conservatively encompasses **every single consistent estimator** in the table above:
$$\frac{T_{\mathrm{SEB}}}{T_{\mathrm{MCT}}} = 1.03645 \pm 0.00025 \qquad \bigl(T_{\mathrm{SEB}} = 0.83451 \pm 0.00020\bigr).$$

---

## 6. Resolution of All Three Literature Estimates

1. **Lang, Sachdev, and Diehl (PRL 135, 247101 (2025), `arXiv:2504.06849`) — $1.0377(2)\,T_{\mathrm{MCT}}$:**
   Overestimated by $+0.00125\,T_{\mathrm{MCT}}$, corresponding to a **$3.9\sigma$ combined quadrature tension** ($\sigma_{\mathrm{comb}} = \sqrt{0.00020^2 + 0.00025^2} = 0.000320\,T_{\mathrm{MCT}}$, i.e. $6.25\times$ Lang et al.'s quoted $\pm 0.0002$ error bar), caused by truncating the integration at $t_{\max} = 10^6$. Directly at $T = 1.0377\,T_{\mathrm{MCT}}$, the turnaround time is $t_{\min} = 8.0\times 10^5$ — right at the end of their $t_{\max} = 10^6$ window. Integrating to $t = 1.82\times 10^7$ (cross-checked across $L \in \{257, 385, 513\}$ and $h_{\ln} \in \{0.03, 0.015\}$) shows an unmistakable weak-glass escape: $\gamma_{\mathrm{eff}}(t)$ surges from $0.1170 \;(10^6) \to 0.1574 \;(1.8\times 10^7)$, $E(1.8\times 10^7) = E_{\mathrm{th}} + 2.26\times 10^{-5} > E_{\mathrm{th}}$, and $a_E(t)$ plunges from $0.676 \to 0.305$. Moreover, fitting our own converged $q_0(T)$ on the pre-asymptotic window $T/T_{\mathrm{MCT}} \in [1.025, 1.0350]$ (the range already well-converged by $t = 10^6$) reproduces $T_{\mathrm{SEB}}^{\mathrm{fit}} = 1.03773 \pm 0.00030\,T_{\mathrm{MCT}}$, explaining the exact quantitative origin of their upward bias.
2. **Citro and Ricci-Tersenghi (PRL 135, 247102 (2025), `arXiv:2504.12367`, App. B) — positive intercept $0.0114(18)$ at $T = 1.04\,T_{\mathrm{MCT}}$:**
   Fitting our $T = 1.0400\,T_{\mathrm{MCT}}$ data on their exact window $[10^3, 10^6]$ yields $q_0 = 0.0131 \pm 0.0046$, $B = 0.1569$ (and fixed $B = 0.155$ gives $q_0 = 0.0099$), quantitatively reproducing their Appendix B fit and verifying agreement between both solvers. Extending to $t = 1.77\times 10^7$ shows that this positive intercept is a finite-time pre-turnaround transient: $\gamma_{\mathrm{eff}}(t)$ dips to $0.1450$ at $t_{\min} = 7.9\times 10^4$ (producing upward convexity on $[10^3, 10^6]$), then accelerates monotonically to $0.161 \;(10^6) \to 0.270 \;(10^7) \to 0.324 \;(1.77\times 10^7)$, driving the fitted intercept sharply negative ($-0.153$ on $[10^4, 10^7]$). Citro and Ricci-Tersenghi's caution regarding the $1.0377(2)$ uncertainty from $t_{\max} = 10^6$ data is fully confirmed.
3. **Folena, Franz, and Ricci-Tersenghi (PRX 10, 031045 (2020), `arXiv:1903.01421`) — $\approx 1.13\,T_{\mathrm{MCT}}$ closure:**
   Derived exactly as $T_{\mathrm{onset}}^{\mathrm{Folena}} = 7\sqrt{22}/36 \approx 1.13272\,T_{\mathrm{MCT}}$ and shown to overestimate $T_{\mathrm{SEB}}$ by $+9.3\%$ because of both the exact failure of weak long-term memory (Theorem 2) and the breakdown of the linear closure $q_{12}/q_0 = q_{12,\mathrm{SF}}$ near $T_{\mathrm{SEB}}$.

---

## References (Verified Opened Sources)

1. V. Citro and F. Ricci-Tersenghi, *"Strong ergodicity breaking in aging of mean-field spin glasses"*, Phys. Rev. Lett. **135**, 247102 (2025), https://arxiv.org/abs/2504.12367
2. J. Lang, S. Sachdev, and S. Diehl, *"Numerical renormalization of glassy dynamics"*, Phys. Rev. Lett. **135**, 247101 (2025), https://arxiv.org/abs/2504.06849
3. J. Lang, V. Citro, L. Leuzzi, and F. Ricci-Tersenghi, *"DYNAMITE: A high-performance framework for solving Dynamical Mean-Field Equations"* (2026), https://arxiv.org/abs/2604.06309
4. G. Folena, S. Franz, and F. Ricci-Tersenghi, *"Rethinking mean-field glassy dynamics and its relation with the energy landscape: The surprising case of the spherical mixed $p$-spin model"*, Phys. Rev. X **10**, 031045 (2020), https://arxiv.org/abs/1903.01421
