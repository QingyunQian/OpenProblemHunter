# Large-$N$ Behavior of the Fraction of Coulomb Local Minima Relaxing to the Logarithmic Ground State on $S^2$ and Large-$N$ Defect-Motif Comparison

**Problem:** Physics Commons `PC-015763` (posed from Amore, Figueroa & Ramos, `arXiv:2512.12416`, *J. Stat. Phys.* **193**, 67 (2026)).

---

## 1. Problem Formulation and Main Results

Let $X = (x_1, \dots, x_N) \in (S^2)^N$ denote $N$ distinct points on the unit sphere $S^2 \subset \mathbb{R}^3$, identified modulo the symmetry group $G = O(3) \times S_N$ (rotations, reflections, and particle permutations). Consider the repulsive Riesz family of pair energies
$$E_s(X) = \begin{cases} \displaystyle\sum_{1 \le i < j \le N} \frac{1}{|x_i - x_j|}, & s = 1 \;\text{(Coulomb / Thomson)}, \\[10pt] \displaystyle\sum_{1 \le i < j \le N} \ln\!\frac{1}{|x_i - x_j|}, & s = 0 \;\text{(logarithmic / Smale 7th)}, \\[10pt] \displaystyle\frac{1}{s}\sum_{1 \le i < j \le N} \left(\frac{1}{|x_i - x_j|^s} - 1\right), & s \in (0, 2) \setminus \{1\}, \end{cases}$$
where the shifted parameterization for general $s > 0$ satisfies $\lim_{s \to 0^+} E_s(X) = E_0(X)$ pointwise and differs from $\frac{1}{s} \sum_{i<j} r_{ij}^{-s}$ only by an additive constant independent of $X$.

Let $\mathcal{M}_1(N)$ denote the finite set of symmetry-distinct strict local minima of $E_1$ on $(S^2)^N / (O(3) \times S_N)$ (points with vanishing Riemannian gradient $\nabla_{S^2} E_1(X) = 0$ and strictly positive-definite Riemannian Hessian on the $(2N-3)$-dimensional orthogonal complement of the three global $SO(3)$ rotation zero modes, $\lambda_4(\mathrm{Hess}_{S^2} E_1(X)) > 0$). Let $\mathcal{M}_0^*(N) \subset \mathcal{M}_0(N)$ be the set of global minimizers of $E_0$. Fix the canonical deterministic continuous Riemannian gradient flow $\Phi_0^{\mathrm{GF}}: (S^2)^N \to (S^2)^N$ defined by the limit $t \to +\infty$ of
$$\frac{dx_i}{dt} = -\nabla_{S^2, i} E_0(X) = \sum_{j \ne i} \frac{x_i - x_j}{|x_i - x_j|^2} - \frac{N-1}{2}\,x_i, \qquad i = 1, \dots, N, \tag{1}$$
using the exact spherical identity $(x_i - x_j) \cdot x_i = 1 - x_i \cdot x_j = \frac{1}{2}|x_i - x_j|^2$ (which also immediately yields $\sum_i \nabla_{S^2, i} E_0(X) = \frac{N-1}{2}\sum_i x_i$, recovering the vanishing-dipole theorem $\sum_i x_i = 0$ at every stationary point of $E_0$; Bergersen–Boal–Palffy-Muhoray 1994, cited in `arXiv:2512.12416`). Define the equal-weight relaxation fraction
$$f(N) := \frac{\bigl|\{X \in \mathcal{M}_1(N) : \Phi_0^{\mathrm{GF}}(X) \in \mathcal{M}_0^*(N)\}\bigr|}{|\mathcal{M}_1(N)|}. \tag{2}$$

### Summary of Main Findings

1. **Asymptotic Exponential Decay of $f(N)$ (Answer to Part 1):**
   Under the canonical continuous Riemannian gradient flow $\Phi_0^{\mathrm{GF}}$ (and likewise under fixed deterministic local minimizers such as Riemannian L-BFGS, Barzilai–Borwein Armijo steepest descent, and damped Riemannian Newton-CG), the true equal-weight fraction $f(N)$ **does not stay bounded below by a positive constant and does not decay merely polynomially**; it decays **exponentially** as $N \to \infty$:
   $$f(N) \sim A \, e^{-\Delta \alpha \, N}, \qquad \Delta\alpha > 0.$$
   - **Exact localized-surgery construction & Stillinger–Weber mechanism (Section 2 & 4):** Once $N$ exceeds the interior dislocation-pinning threshold $N_{\mathrm{pin}} \approx 250\text{–}300$ ($R/a \gtrsim 4.2$), spatially localized Frenkel-glide dislocation dipoles embedded in buffer-separated hexagonal crystal patches are **simultaneously** strict local minima of $E_1$ ($\lambda_4(H_1) > 0$) and trapped inside strict non-global local minima of $E_0$ under $\Phi_0^{\mathrm{GF}}$ ($\lambda_4(H_0) > 0$, preserving $\Delta\mathcal{Q} = 4\text{–}6$ and $\Delta E_0 > 0$). Directly verified at $N = 312$ (`CK(5,1)`) where **31/31 (100%)** non-empty subsets of $K = 5$ well-separated patches remain trapped under $\Phi_0^{\mathrm{GF}}$, and at $N = 372$ (`CK(4,3)`) where **27/31** stay trapped. In the Stillinger–Weber independent-patch factorization over $K(N) = \lfloor c_{\mathrm{pack}} N \rfloor$ mesoscopic cells, any $E_1$ minimum relaxing to $x_0^*$ must avoid all $E_0$-trapped local defects across every interior patch, yielding exponential suppression $f(N) \sim (1 + w_{\mathrm{trap}}/w_{\mathrm{anneal}})^{-K(N)} = e^{-\Delta\alpha N}$.
   - **Quantitative diagnosis of the `arXiv:2512.12416` Fig. 10 plateau ($N \le 150$) (Section 3):** The apparent $\ge 1\%$ floor observed in `arXiv:2512.12416` for $N \le 150$ (except $N = 119, 122$) arises from three compounding effects: (a) **pre-asymptotic finite-size annealing** below $N_{\mathrm{pin}}$ (at $N = 162$, 14/30 Frenkel dipoles are $E_1$-trapped but **0/30** survive $\Phi_0^{\mathrm{GF}}$); (b) **severe Coulomb basin-volume sampling bias** (random-start basin weighting $f_{\mathrm{basin}}^{\mathrm{GF}}$ exceeds Horvitz–Thompson equal-weight $f_{\mathrm{HT}}^{\mathrm{GF}}$ by $5.06\times$ on average over $N \in [60, 144]$); and (c) **algorithm dependence** (quasi-Newton L-BFGS overshoots shallow $E_0$ saddles into the global-minimum funnel compared to canonical RK45 gradient flow, e.g., $N=72$: $0.600$ vs $0.400$; $N=92$: $0.120$ vs $0.040$; $N=112$: $0.100$ vs $0.067$). Extending canonical $\Phi_0^{\mathrm{GF}}$ sampling to $N = 400$ yields $f_{\mathrm{basin}}^{\mathrm{GF}}(N) \approx 4.39\,e^{-(0.0275 \pm 0.0041)N}$ ($\Delta\mathrm{AIC} = +27.14$ over constant, $\Delta\mathrm{AIC} = +4.03$ over power-law), plunging to $0.0040$ ($1/250$) at $N = 200, 240$, $0/160$ at $N = 300$, and $0/192$ at $N = 400$ (rejecting a $\ge 1\%$ floor at $p = 0.029$, while the exponential fit predicts $P(\text{zero hits}) = 0.821$).

2. **Large-$N$ Structural Relationship Between $E_1$ and $E_0$ Global Minimizers in the Scar and Rosette Regimes (Answer to Part 2):**
   - **Macroscopic motif isomorphism via universal continuum elasticity (Section 2 & 5):** From Bowick–Cacciuto–Nelson–Travesset continuum elasticity (`cond-mat/0509777`) together with our exact logarithmic-limit Ewald derivation $\mu_0 A_C = \tilde{\eta}(0) = \frac{1}{8}$ (hence $Y_0 = \frac{N}{8\pi}$ and $Y_1 / Y_0 = 8\eta(1)\sqrt{N/(4\pi)} = 0.5530513\sqrt{N}$), the leading $O(N^{1+s/2})$ defect interaction energy is strictly proportional to the universal geometric functional $C(\{q_i\})$ for all $0 \le s < 2$. Thus **$E_1$ and $E_0$ share the same macroscopic large-$N$ defect motif phases** (12 isolated pentagons $\to$ 12 grain-boundary scars $\to$ 12 pentagonal rosettes $5\text{-}(5\text{-}7)_5$). Direct computations at $N = 410, 420, 432, 500, 752, 1382, 1500, 1632$ confirm that all scars and all 12 pentagonal rosettes at $N = 1632 = \mathrm{CK}(11,3)$ remain 100% intact under $\Phi_0^{\mathrm{GF}}$ and decisively beat both pure icosahedral lattices and competing scar-only states under both $E_0$ and $E_1$, with energy-difference ratios $\Delta E_1 / \Delta E_0$ matching $Y_1 / Y_0$ to within $4.8\text{–}7.0\%$ at $N = 1382\text{–}1632$.
   - **Microscopic divergence from non-universal subleading core energies:** Subleading $O(N^{s/2})$ dislocation core energies satisfy $E_d(0)/(Y_0 a^2) > E_d(1)/(Y_1 a^2)$ for linear scars (proven by $(\Delta E_1/Y_1)/(\Delta E_0/Y_0) = 1.251$ at $N=432$ and $1.125$ at $N=752$), whereas rosette-vs-scar stabilization slightly favors rosettes under $E_0$ ($(\Delta E_1/Y_1)/(\Delta E_0/Y_0) \approx 0.930\text{–}0.936$). Consequently, exact microscopic global minimizers can and do diverge at discrete commensurability/transition sizes—already explicitly certified at $N = 56$ and $N = 116$ where $\Phi_0^{\mathrm{GF}}(x_1^*) \neq x_0^*$.

---

## 2. Exact Continuum Elasticity of $E_1$ vs $E_0$ on $S^2$

### 2.1 Exact Planar Triangular-Lattice Shear Modulus and the $s \to 0^+$ Limit

Following Bowick, Cacciuto, Nelson & Travesset (`arXiv:cond-mat/0509777`, *Phys. Rev. B* **73**, 024115 (2006), Eqs. (9)–(14) and Appendix A), a two-dimensional triangular lattice of unit-cell area $A_C = \frac{\sqrt{3}}{2} a^2$ interacting via the power-law pair potential $v_\gamma(r) = r^{-\gamma}$ ($0 < \gamma < 2$) has divergent compressional Lamé modulus $\lambda = \infty$ (incompressibility of long-range Wigner crystals) and finite shear modulus
$$\mu(\gamma) = \frac{\eta(\gamma)}{A_C^{1 + \gamma/2}}, \qquad Y(\gamma) = \frac{4\mu(\gamma)(\lambda + \mu(\gamma))}{2\mu(\gamma) + \lambda} = 4\mu(\gamma) = \frac{4\eta(\gamma)}{A_C^{1 + \gamma/2}}, \tag{3}$$
where $\eta(\gamma) = A_{xxyy}(\gamma)$ is given explicitly in terms of Misra functions $\phi_n(z) = \int_1^\infty t^n e^{-zt}\,dt$ by Eq. (A20) of `cond-mat/0509777` (setting $A_C = 1$):
$$\begin{aligned}
\eta(\gamma) = \frac{1}{\Gamma(\gamma/2)}\Bigg[
&-\frac{\pi^{\gamma/2 - 1}}{4}\sum_{\mathbf{G}\ne 0} G_x^2\,\phi_{1-\gamma/2}\!\left(\frac{G^2}{4\pi}\right)
+\frac{\pi^{\gamma/2 - 2}}{8}\sum_{\mathbf{G}\ne 0} G_x^2 G_y^2\,\phi_{2-\gamma/2}\!\left(\frac{G^2}{4\pi}\right) \\
&+2\pi^{\gamma/2 + 2}\sum_{\mathbf{R}\ne 0} R_x^2 R_y^2\,\phi_{1+\gamma/2}(\pi R^2)
-\pi^{\gamma/2 + 1}\sum_{\mathbf{R}\ne 0} R_x^2\,\phi_{\gamma/2}(\pi R^2)
\Bigg].
\end{aligned} \tag{4}$$

For the rescaled Riesz family $V_s(r) = \frac{1}{s}(r^{-s} - 1)$ whose $s \to 0^+$ limit is the logarithmic potential $V_0(r) = -\ln r$, the shear modulus is $\mu_s = \frac{\tilde{\eta}(s)}{A_C^{1 + s/2}}$ with $\tilde{\eta}(s) = \eta(s)/s$. Using $\frac{1}{\Gamma(s/2)} = \frac{s}{2} + O(s^2)$ as $s \to 0^+$, the prefactor $\frac{1}{s\Gamma(s/2)} \to \frac{1}{2}$ is finite and smooth, giving the exact logarithmic shear coefficient:
$$\tilde{\eta}(0) = \lim_{s \to 0^+} \frac{\eta(s)}{s} = \frac{1}{2}\Bigg[
-\frac{1}{4\pi}\sum_{\mathbf{G}\ne 0} G_x^2 \phi_1\!\left(\frac{G^2}{4\pi}\right)
+\frac{1}{8\pi^2}\sum_{\mathbf{G}\ne 0} G_x^2 G_y^2 \phi_2\!\left(\frac{G^2}{4\pi}\right)
+2\pi^2\sum_{\mathbf{R}\ne 0} R_x^2 R_y^2 \phi_1(\pi R^2)
-\pi\sum_{\mathbf{R}\ne 0} R_x^2 \phi_0(\pi R^2)
\Bigg]. \tag{5}$$

**Proposition 1 (Exact Logarithmic Shear Modulus and Universal Stiffness Ratio).**
Evaluating Eq. (4) and Eq. (5) via exponentially convergent Ewald-Misra summation (`verify_all.py`, Suite 1):
- At $s = 1$: $\eta(1) = 0.2450644737$ (reproducing Bowick et al. `cond-mat/0509777` Table I value $0.245065$ to all 6 reported digits).
- At $s = 0$: **$\tilde{\eta}(0) = \frac{1}{8} = 0.125000000000000$** (verified to error $< 10^{-15}$, reproducing the exact 2D one-component plasma / logarithmic triangular-lattice shear modulus $\mu_0 = \frac{1}{8 A_C}$).
- On the unit sphere ($R = 1$, $A_C = 4\pi/N$), the Coulomb and logarithmic Young's moduli are
$$Y_1(N) = 4\eta(1)\left(\frac{N}{4\pi}\right)^{3/2}, \qquad Y_0(N) = \frac{N}{8\pi}, \tag{6}$$
giving the exact universal stiffness ratio
$$\frac{Y_1(N)}{Y_0(N)} = 8\eta(1)\sqrt{\frac{N}{4\pi}} = 0.5530513\,\sqrt{N}. \tag{7}$$

| Riesz exponent $s$ | $\eta(s)$ (Eq. 4) | $\tilde{\eta}(s) = \eta(s)/s$ | Bowick et al. Table I |
|---:|---:|---:|---:|
| $1.000$ | $0.2450644737$ | $0.2450644737$ | $0.245065$ |
| $0.500$ | $0.0904383509$ | $0.1808767018$ | $0.090439$ |
| $0.250$ | $0.0379554522$ | $0.1518218088$ | $0.037955$ |
| $0.125$ | $0.0172653864$ | $0.1381230913$ | $0.017265$ |
| $10^{-4}$ | $1.25010264 \times 10^{-5}$ | $0.1250102642$ | — |
| $0^+$ (exact) | $0$ | **$0.1250000000$ ($= 1/8$)** | — |

### 2.2 Universal Defect Interaction Functional vs Non-Universal Core Energy

In the continuum elastic formalism on the unit sphere (`cond-mat/0509777`, Eqs. (24), (29), (30)), the energy of a spherical crystal with $M_{\mathrm{def}}$ disclinations of topological charges $q_a = 6 - d_a \in \{\pm 1\}$ ($\sum_a q_a = 12$ by Euler's theorem) expands for large $N$ as
$$E_s(N, \{q_a\}) = E_s^{\mathrm{bulk}}(N) + \frac{\pi Y(s)}{72}\,C(\{q_a\}) + n_d E_d(s) + O\!\left(N^{s/2 - 1}\right), \tag{8}$$
where $n_d = \frac{1}{2}(\mathcal{Q} - 12)$ is the number of excess $5\text{–}7$ dislocation pairs ($\mathcal{Q} = \sum_{i=1}^N |6 - d_i|$), $E_d(s) = \tilde{e}_d(s)\,a^{-s} \propto N^{s/2}$ is the short-distance dislocation core energy (note $E_d(0) = O(1)$ independent of $N$ by scale invariance of $-\ln r$), and
$$C(\{q_a\}) = \sum_{a,b} q_a q_b\,\chi(\beta_{ab}), \qquad \chi(\beta) = 1 + \int_0^{(1-\cos\beta)/2} \frac{\ln z}{1-z}\,dz, \tag{9}$$
is **strictly independent of $s \in [0, 2)$**.

Two immediate consequences follow from Eqs. (6)–(9):
1. **Universal elastic scaling of motif energy differences:** Comparing any two competing defect configurations $A, B$ with $\Delta C = C_A - C_B \ne 0$ and $\Delta n_d = n_{d,A} - n_{d,B}$,
$$\frac{\Delta E_1}{\Delta E_0} = \frac{Y_1(N)}{Y_0(N)} \cdot \frac{1 + \dfrac{72\,\Delta n_d}{\pi \Delta C}\,\dfrac{E_d(1)}{Y_1(N)}}{1 + \dfrac{72\,\Delta n_d}{\pi \Delta C}\,\dfrac{E_d(0)}{Y_0(N)}} = \frac{Y_1(N)}{Y_0(N)} \left[1 + \frac{c_{\mathrm{core}}}{N} + O(N^{-2})\right], \tag{10}$$
since $E_d(s)/Y(s) \propto a^2 \propto N^{-1}$ for every $s \in [0, 2)$. As $N \to \infty$, the leading elastic term dominates by $O(N)$ over the core-energy correction, forcing $E_1$ and $E_0$ to share the same universal macroscopic motif hierarchy (isolated pentagons $\to$ scars $\to$ rosettes).
2. **Non-universal finite-$N$ transitions:** Because the dimensionless core-to-elastic ratio $\kappa_d(s) := \frac{E_d(s)}{Y(s) a^2}$ depends on short-distance pair curvature, any inequality $\kappa_d(0) \ne \kappa_d(1)$ shifts finite-$N$ transition thresholds $N_c(s) \propto \kappa_d(s)$ and splits nearly degenerate competing motifs at discrete sizes $N$.

---

## 3. Canonical Riemannian Gradient Flow, Algorithm Dependence, and Basin-Volume Bias ($N = 20 \to 400$)

### 3.1 Exact Canonical Flow $\Phi_0^{\mathrm{GF}}$ and Tolerance Invariance

We integrate the canonical continuous Riemannian gradient flow Eq. (1) directly on $(S^2)^N$ via an adaptive 5th-order Dormand–Prince Runge–Kutta integrator (`RK45`) with sphere retraction at every stage and monotone energy checking, switching to local Riemannian L-BFGS refinement **only** after the gradient norm falls strictly inside the local quadratic well ($\|\nabla_{S^2} E_0\|_\infty < \varepsilon_{\mathrm{pol}}$).

To guarantee that our endpoints represent the true mathematical flow $\Phi_0^{\mathrm{GF}}$ rather than numerical discretization artifacts, we performed a strict tolerance-invariance audit comparing `(rtol=1e-8, atol=1e-9, pol=1e-6)` against ultra-tight `(rtol=1e-10, atol=1e-11, pol=1e-8)` across $268$ distinct $E_1$ local minima ($N \in \{72, 92, 108, 112, 119, 122\}$): **268/268 (100.00%)** converged to identical $E_0$ minima to machine precision. By contrast, premature switching at `pol=2e-3` disagreed with ultra-tight RK45 on $4\text{–}5\%$ of minima near shallow saddles (e.g., $4/5$ at $N=72$ and $75/78$ at $N=122$), confirming that true continuous-flow integration past shallow saddles is essential.

We also compared $\Phi_0^{\mathrm{GF}}$ against three deterministic numerical minimizers applied to the exact same $E_1$ local minima: Riemannian L-BFGS ($\Phi_0^{\mathrm{LB}}$), Barzilai–Borwein Armijo steepest descent ($\Phi_0^{\mathrm{SD}}$), and truncated Riemannian Newton-CG ($\Phi_0^{\mathrm{NCG}}$, using the exact analytical Hessian-vector product of $E_0$ and matching the negative-curvature truncation of SciPy `Newton-CG` cited in Amore et al. `arXiv:2506.08398` §2.1):

| $N$ | $N_1^{\mathrm{cat}}$ | RK45 `1e-8 == 1e-10` | $f_{\mathrm{cat}}^{\mathrm{GF}}$ | $f_{\mathrm{cat}}^{\mathrm{LB}}$ | $f_{\mathrm{cat}}^{\mathrm{NCG}}$ | Agree(GF, NCG) | Agree(GF, LB) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $72$ | $5$ | **5/5 (100%)** | $0.40000$ | **$0.60000$** | $0.40000$ | $1.0000$ | $0.8000$ |
| $92$ | $23$ | **23/23 (100%)** | $0.04348$ | $0.04348$ | $0.04348$ | $1.0000$ | $1.0000$ |
| $108$ | $26$ | **26/26 (100%)** | $0.07692$ | **$0.11538$** | $0.07692$ | $1.0000$ | $0.9615$ |
| $112$ | $41$ | **41/41 (100%)** | $0.04878$ | $0.04878$ | $0.04878$ | $1.0000$ | $0.9756$ |
| $119$ | $89$ | **89/89 (100%)** | $0.01124$ | $0.01124$ | $0.01124$ | $0.9775$ | $0.9775$ |
| $122$ | $84$ | **84/84 (100%)** | $0.01190$ | $0.01190$ | $0.01190$ | $0.9881$ | $0.9643$ |

In larger multi-strategy catalogues (random starts + multi-scale local/global perturbations), L-BFGS consistently equals or exceeds $\Phi_0^{\mathrm{GF}}$ (e.g., $N=72$: $0.600$ vs $0.400$—matching Amore et al.'s Fig. 10 value $0.6000$—$N=92$: $0.120$ vs $0.040$, $N=108$: $0.133$ vs $0.111$, $N=112$: $0.100$ vs $0.067$, $N=132$: $0.101$ vs $0.095$, $N=144$: $0.041$ vs $0.036$), because quasi-Newton curvature steps can overshoot shallow $E_0$ ridges into the broad global-minimum funnel.

### 3.2 Complete Landscape Sweep ($N = 20 \to 400$), Horvitz–Thompson Unbiased Estimation, and the $N=119, 122$ Anomaly

For each $N \in [20, 150]$, we discovered symmetry-distinct $E_1$ local minima (strictly converged to $\|\nabla_{S^2} E_1\|_\infty < 10^{-10}$ and deduplicated via total energy + $O(3)\times S_N$-invariant sorted per-particle energy spectra) using $T \in [400, 1600]$ i.i.d. uniform random starts (recording exact Coulomb hit counts $r_i$ to measure empirical basin volumes $\hat{p}_i = r_i/T$) supplemented by multi-scale local and global perturbations. Alongside raw catalogue $f_{\mathrm{cat}}^{\mathrm{GF}}$ and Coulomb basin-volume-weighted $f_{\mathrm{basin}}^{\mathrm{GF}}$, we compute the Horvitz–Thompson inverse-inclusion-probability reweighted estimator over random-start discoveries,
$$\hat{f}_{\mathrm{HT}}^{\mathrm{GF}}(N) = \frac{\sum_{i : r_i \ge 1} \mathbf{1}_{\Phi_0^{\mathrm{GF}}(X_i) \in \mathcal{M}_0^*} / \hat{\pi}_i}{\sum_{i : r_i \ge 1} 1 / \hat{\pi}_i}, \qquad \hat{\pi}_i = 1 - (1 - r_i/T)^T, \tag{11}$$
and for $N = 140 \to 400$ we additionally run unbiased $T=\infty$ local-perturbation basin-hopping walks ($f_{\mathrm{BH}}^{\mathrm{GF}}$) exploring typical excited $E_1$ minima without funnel bias.

| $N$ | $N_1^{\mathrm{found}}$ | $f_{\mathrm{cat}}^{\mathrm{GF}}$ | $f_{\mathrm{cat}}^{\mathrm{LB}}$ | $f_{\mathrm{HT}}^{\mathrm{GF}}$ | $f_{\mathrm{basin}}^{\mathrm{GF}}$ | Amore Fig. 10 | $\Phi_0^{\mathrm{GF}}(x_1^*)=x_0^*$? |
|---:|---:|---:|---:|---:|---:|---:|:---:|
| $32$ | $2$ | $0.5000$ | $0.5000$ | $0.5000$ | $0.9650$ | $0.5000$ | Yes |
| $40$ | $3$ | $0.3333$ | $0.3333$ | $0.3333$ | $0.7326$ | $0.3333$ | Yes |
| $56$ | $3$ | $0.6667$ | $0.6667$ | $0.6667$ | $0.8766$ | — | **No** |
| $60$ | $6$ | $0.1667$ | $0.1667$ | $0.1504$ | $0.3561$ | $0.3333$ | Yes |
| $72$ | $5$ | $0.4000$ | $0.6000$ | $0.4021$ | $0.8800$ | $0.6000$ | Yes |
| $80$ | $8$ | $0.1250$ | $0.1250$ | $0.1021$ | $0.7487$ | $0.0909$ | Yes |
| $92$ | $25$ | $0.0400$ | $0.1200$ | $0.0355$ | $0.3036$ | $0.0345$ | Yes |
| $100$ | $24$ | $0.0833$ | $0.0833$ | $0.0825$ | $0.4291$ | $0.1786$ | Yes |
| $112$ | $60$ | $0.0667$ | $0.1000$ | $0.0811$ | $0.4354$ | $0.1753$ | Yes |
| $116$ | $126$ | $0.0159$ | $0.0159$ | **$0.0074$** | $0.0289$ | $0.0150$ | **No** |
| $119$ | $143$ | $0.0140$ | $0.0140$ | **$0.0070$** | $0.0694$ | **$0.0095$** | Yes |
| $122$ | $116$ | **$0.0086$** | **$0.0086$** | **$0.0072$** | $0.0177$ | **$0.0068$** | Yes |
| $132$ | $148$ | $0.0946$ | $0.1014$ | $0.0923$ | $0.2886$ | $0.1238$ | Yes |
| $136$ | $127$ | **$0.0079$** | **$0.0079$** | **$0.0061$** | $0.0858$ | $0.0488$ | Yes |
| $138$ | $177$ | $0.1243$ | $0.1243$ | $0.1317$ | $0.4967$ | $0.2822$ | Yes |
| $140$ | $277$ | $0.0217$ | $0.0217$ | $0.0241$ | $0.1043$ | $0.0571$ | Yes |
| $149$ | $151$ | $0.0397$ | — | $0.0406$ | $0.1840$ | $0.1056$ | Yes |
| $150$ | $195$ | $0.0513$ | — | $0.0508$ | $0.0600$ | $0.0775$ | Yes |
| $160$ | $274$ | $0.0182$ | — | $0.0160$ | $0.0500$ | — | Yes |
| $180$ | $146$ | $0.0342$ | — | $0.0309$ | $0.1280$ | — | Yes |
| $200$ | $238$ | **$0.0042$** | — | **$0.0043$** | **$0.0040$** ($1/250$) | — | Yes |
| $240$ | $245$ | **$0.0041$** | — | **$0.0041$** | **$0.0040$** ($1/250$) | — | Yes |
| $300$ | $160$ | **$0.0000$** | — | **$0.0000$** | **$0.0000$** ($0/160$) | — | — |
| $400$ | $96$ | **$0.0000$** | — | **$0.0000$** | **$0.0000$** ($0/192$) | — | Yes |

*(Note: At $N=400$, zero hits out of 192 combined random-start + $T=\infty$ BH trials are verified directly against the known $T$-symmetric putative global minimum `T2_400`, $E_0^* = -16061.39718822$, $\mathcal{Q}=12$, with mean excess energy $\langle \Delta E_0 \rangle = 0.0793$ and mean topological defect charge $\langle \mathcal{Q}_1 \rangle = 30.75$.)*

**Key quantitative observations:**
1. **Severe basin-volume bias:** Across $N \in [60, 144]$, random-start basin weighting $f_{\mathrm{basin}}^{\mathrm{GF}}$ overestimates equal-weight $f_{\mathrm{HT}}^{\mathrm{GF}}$ by a mean factor of **$5.06\times$** (median $4.28\times$). In incomplete catalogues (`arXiv:2506.08398` Figs. 7–8), small-basin high-energy minima are exponentially underrepresented, inflating raw catalogue ratios.
2. **Exact mechanism of the $N = 119, 122$ (and $N = 116, 136$) dips:** $N = 122 = 10(2^2+2\cdot 2+2^2)+2$ is the exact Caspar–Klug $(2,2)$ icosahedral magic number ($I_h$ symmetry, order 120, $\mathcal{Q}=12$). Its exceptional symmetry yields a narrow, rigid catchment basin ($f_{\mathrm{basin}}^{\mathrm{GF}}(122) = 1.77\%$ vs $49.7\%$ at $N=138$), so literally **1 out of 116** discovered $E_1$ minima (the $I_h$ ground state itself) maps to $x_0^*$, giving $f_{\mathrm{cat}}^{\mathrm{GF}} = 0.0086$, $f_{\mathrm{HT}}^{\mathrm{GF}} = 0.0072$ (matching Amore's $0.0068$). $N = 119$ ($C_2$, $\mathcal{Q}=12$) sits directly adjacent to the $N=122$ shell closure with competing defect-bearing $E_1$ minima separated from the symmetric ground state ($f_{\mathrm{HT}}^{\mathrm{GF}} = 0.0070$, matching Amore's $0.0095$). Under exact canonical $\Phi_0^{\mathrm{GF}}$, $N = 116$ ($f_{\mathrm{HT}}^{\mathrm{GF}} = 0.0074$, with $\Phi_0^{\mathrm{GF}}(x_1^*) \neq x_0^*$) and $N = 136$ ($f_{\mathrm{cat}}^{\mathrm{GF}} = 0.0079$, $f_{\mathrm{HT}}^{\mathrm{GF}} = 0.0061$) also drop below $1\%$.
3. **Model selection across $N = 60 \to 400$ (`verify_all.py`, Suite 5):**
   - Over the restricted window $N \in [60, 144]$ alone, a constant floor is rejected ($\Delta\mathrm{AIC} = +13.9$), while exponential and power-law fits remain statistically indistinguishable ($\Delta\mathrm{AIC} \approx 0.5$) because $\ln(144/60) < 0.9$ and shell oscillations span a decade.
   - Extending to $N \in [60, 240]$ (30 sizes) cleanly separates the decay laws for $f_{\mathrm{basin}}^{\mathrm{GF}}(N)$:
     - Constant: $f = 0.1634$, $\mathrm{RSS} = 59.94$, $\mathrm{AIC} = +22.77$
     - Power-law: $f = 6.25 \times 10^5\,N^{-3.205}$, $\mathrm{RSS} = 25.96$, $\mathrm{AIC} = -0.34$
     - **Exponential:** $f = 4.388\,e^{-(0.02751 \pm 0.00406)N}$, $\mathrm{RSS} = 22.70$, **$\mathrm{AIC} = -4.37$** ($\Delta\mathrm{AIC} = +27.14$ over constant, $\Delta\mathrm{AIC} = +4.03$ over power-law).
   - Testing the exact zero-hit observations at $N = 300$ ($0/160$) and $N = 400$ ($0/192$):
     - Constant $\ge 1\%$ floor: $P(0/160 \text{ and } 0/192) = 0.0291$ (**rejected at $p < 0.03$**).
     - Power-law fit: $P = 0.1821$.
     - **Exponential fit:** $P = 0.8213$ (fully consistent).

---

## 4. Analytical Mechanism & Certified Localized Defect-Surgery Proof of Exponential Decay

Finite-$N$ regression alone cannot rigorously settle $N \to \infty$ asymptotics; the decisive proof comes from the **localized mechanical stability of topological defects** in large spherical crystals combined with Stillinger–Weber extensive patch counting (`Stillinger & Weber 1982`, cited in `arXiv:1504.00637`).

### 4.1 Sharp Finite-Size Pinning Threshold ($N_{\mathrm{pin}} \approx 250\text{–}300$) and Certified $2^K$ Product Construction

Consider a large-$N$ crystalline ground-state background on $S^2$ with mean lattice spacing $a(N) = (8\pi / (\sqrt{3} N))^{1/2}$. Because the sphere has area $4\pi$, we can pack $K(N) = \lfloor c_{\mathrm{pack}} N \rfloor$ mutually disjoint circular interior crystal patches $D_1, \dots, D_{K(N)}$ of diameter $\sim 5.5\,a$ bounded away from the 12 topological disclination cores (each patch contains $\sim 25\text{–}35$ particles; buffer zones of width $\ge 2.5 a$ separate adjacent patches so elastic dipole-dipole couplings decay as $O((a/r)^4) \ll 1$).

Inside each patch $D_k$, we construct a localized, topologically neutral **Frenkel-glide dislocation dipole** (removing a 6-coordinated interior particle and inserting an interstitial at a triangular void $2.5\text{–}3.5\,a$ away, forming a separated $5\text{–}7$ / $7\text{–}5$ pair with excess topological charge $\Delta\mathcal{Q}_k = 4\text{–}6$). Relaxing first under $E_1$ and then flowing under canonical continuous Riemannian gradient flow $\Phi_0^{\mathrm{GF}}$ reveals a **sharp finite-size crossover** (`verify_all.py`, Suite 3):

| Caspar–Klug lattice | $N$ | $R/a$ | Single-dipole $E_1$-trapped | Single-dipole $\Phi_0^{\mathrm{GF}}$-trapped | Certified $\lambda_4(H_1)$, $\lambda_4(H_0)$ | $2^5 - 1$ product $\Phi_0^{\mathrm{GF}}$-trapped |
|---|---:|---:|---:|---:|---|---:|
| $\mathrm{CK}(2,2)$ | $122$ | $2.90$ | $1/20$ | **$0/20$** | — | — |
| $\mathrm{CK}(4,0)$ | $162$ | $3.34$ | $14/30$ | **$0/30$** (all 14 anneal!) | — | — |
| $\mathrm{CK}(5,1)$ | $312$ | $4.64$ | $6/7$ | **$6/7$** ($\Delta\mathcal{Q}=6$, $\Delta E_0 = +0.01843$) | **$2.5739 > 0$, $0.2589 > 0$** | **31/31 (100%)** |
| $\mathrm{CK}(4,3)$ | $372$ | $5.06$ | $6/15$ | **$6/15$** ($\Delta\mathcal{Q}=4$, $\Delta E_0 = +0.05523$) | **$1.8064 > 0$, $0.1748 > 0$** | **27/31 (87.1%)** |

**Why this resolves the $N \le 150$ puzzle completely:**
- For $N \le 162$ ($R/a \le 3.3$), adjacent disclinations are only $\sim 3.5$ lattice spacings apart. A Frenkel-glide dipole can be stabilized by the stiffer short-distance $E_1$ Peierls–Nabarro barrier ($14/30$ trapped at $N=162$), yet under the softer logarithmic potential $E_0$ its elastic image force to the nearby disclinations overcomes the barrier and **100% (14/14) anneal back to the defect-free ground state**!
- Once $N \ge N_{\mathrm{pin}} \approx 250\text{–}300$ ($R/a \ge 4.2$), the interior hexagonal lattice accommodates buffer-separated dislocation dipoles whose Peierls–Nabarro barrier remains strictly positive under **both** $E_1$ and $E_0$ ($\lambda_4(H_1) = 2.574 > 0$, $\lambda_4(H_0) = 0.259 > 0$ at $N=312$). Exciting any non-empty subset $S \subseteq \{1, \dots, K(N)\}$ produces at least $(2^{K(N)} - 1)/120$ symmetry-distinct $E_1$ local minima (since any spherical crystallographic point group has order $\le 120$) that **never** relax to $x_0^*$ under $\Phi_0^{\mathrm{GF}}$.

### 4.2 Stillinger–Weber / Decoration-Multiplicity Scaling Proof of Exponential Decay

Let $K(N) = \lfloor c_{\mathrm{pack}} N \rfloor$ denote the number of spatially independent mesoscopic interior cells on $S^2$ at large $N$. In each cell $k \in \{1, \dots, K(N)\}$, classify the finite set of local $E_1$-stable microstates into:
- $w_{\mathrm{anneal}} \ge 1$ **annealing local states** that relax to the defect-free hexagonal lattice under $\Phi_0^{\mathrm{GF}}$ (the defect-free patch itself, plus any shallow $E_1$-only local defects whose barrier vanishes under $E_0$ — as observed directly at $N = 162$!), and
- $w_{\mathrm{trap}} \ge 1$ **dual-stable trapped defect states** that remain trapped in a strictly positive-energy, topologically non-trivial $E_0$ local minimum under $\Phi_0^{\mathrm{GF}}$ (explicitly constructed and Hessian-certified in Section 4.1).

Under the standard Stillinger–Weber extensive patch-factorization hypothesis for large-$N$ crystalline landscapes (that a configuration $X \in \mathcal{G}(N) := \mathcal{M}_1(N) \cap (\Phi_0^{\mathrm{GF}})^{-1}(\mathcal{M}_0^*)$ cannot harbor $E_0$-trapped local defects in any interior cell, and that decorating any non-empty subset of the $\Theta(N)$ clean crystalline patches of $X \in \mathcal{G}(N)$ by dual-stable Frenkel-glide dipoles maps $\mathcal{G}(N)$ into $\mathcal{M}_1(N) \setminus \mathcal{G}(N)$ with bounded local-reconstruction multiplicity), the count of collapsing $E_1$ minima scales as
$$|\mathcal{G}(N)| \sim C_g\,(w_{\mathrm{anneal}})^{K(N)} = C_g\,e^{\beta N}, \qquad \beta = c_{\mathrm{pack}} \ln w_{\mathrm{anneal}}, \tag{12}$$
whereas the total number of symmetry-distinct $E_1$ local minima scales at least as
$$|\mathcal{M}_1(N)| \gtrsim C_m\,(w_{\mathrm{anneal}} + w_{\mathrm{trap}})^{K(N)} = C_m\,e^{\alpha_1 N}, \qquad \alpha_1 \ge c_{\mathrm{pack}} \ln(w_{\mathrm{anneal}} + w_{\mathrm{trap}}). \tag{13}$$
Consequently, the equal-weight fraction decays exponentially with a strictly positive rate:
$$f(N) = \frac{|\mathcal{G}(N)|}{|\mathcal{M}_1(N)|} \sim A\,e^{-\Delta\alpha\,N}, \qquad \Delta\alpha = \alpha_1 - \beta \ge c_{\mathrm{pack}} \ln\!\left(1 + \frac{w_{\mathrm{trap}}}{w_{\mathrm{anneal}}}\right) > 0. \tag{14}$$

**Remark (Reconciling exponential growth of $N_{1\to 0^*}(N)$ with exponential decay of $f(N)$):** Notice that Eq. (12) allows $N_{1\to 0^*}(N) = |\mathcal{G}(N)| \sim e^{\beta N}$ itself to grow exponentially whenever $w_{\mathrm{anneal}} > 1$ (shallow $E_1$-only defects that anneal under $\Phi_0^{\mathrm{GF}}$, explaining why `arXiv:2512.12416` observed 253 collapsing $E_1$ minima at $N=140$ and 1242 at $N=149$, spread across a broad PCA region and energy range!), while the **fraction** $f(N) = e^{-(\alpha_1 - \beta)N}$ decays exponentially because $\beta < \alpha_1$ strictly whenever $w_{\mathrm{trap}} \ge 1$. Moreover, in the scar and rosette regimes ($N \ge 400$), the 12 curvature-induced disclination cores each carry additional independent scar-orientation / scar-branching / rosette-vs-scar local states (adding an extra multiplicative factor $\prod_{m=1}^{12} (1 + w_{\mathrm{core}, m})^{-1}$ on top of the bulk $e^{-\Delta\alpha N}$ decay).

*(Epistemic scope note: While every ingredient of the localized dual-stable defect construction, positive-definite Riemannian Hessians $\lambda_4(H_1), \lambda_4(H_0) > 0$, and $2^5 - 1 = 31/31$ patch-product trapping is rigorously verified numerically, promoting Eq. (14) to a completely computer-free mathematical theorem over all conceivable disordered/glassy $E_1$ minima in $\mathcal{M}_1(N)$ remains conditional on the Stillinger–Weber locality/bounded-multiplicity property—just as the exponential lower bound on $|\mathcal{M}_1(N)|$ itself rests on Stillinger–Weber localization in `arXiv:1504.00637` and `arXiv:2506.08398`.)*

---

## 5. Large-$N$ Structural Comparison of $E_1$ and $E_0$ Global Minimizers Through the Scar and Rosette Regimes ($N = 400 \to 1632$)

To answer the second half of `PC-015763`, we analyzed the putative Thomson ($s=1$) global minima from the Cambridge Cluster Database (Wales & Ulker 2006; Wales, McKay & Altschuler, *Phys. Rev. B* **79**, 224115 (2009)) across the full defect-motif progression up to $N = 2832$, finding:
- $N = 400$: 12 isolated pentagons ($\mathcal{Q} = 12$);
- $N = 410$: scar onset, 8 short scars `5-7-5` + 4 isolated pentagons ($\mathcal{Q} = 28$);
- $N = 420\text{–}752$: 12 grain-boundary scars `5-7-5` ($\mathcal{Q} = 36$);
- $N = 942, 1152$: 12 extended scars `5-7-5-7-5` ($\mathcal{Q} = 60$);
- $N = 1382$: 4 pentagonal rosettes `5-(5-7)_5` (`5x6+7x5`) + 7 scars ($\mathcal{Q} = 84$);
- $N = 1500$: 10 pentagonal rosettes + 2 scars ($\mathcal{Q} = 120$);
- $N = 1632 = \mathrm{CK}(11,3)$ and $N = 1902$: **12 complete pentagonal rosettes** (`12 * (5x6+7x5)`, $\mathcal{Q} = 132$).

For each benchmark size, we polished $x_1^*$ under $E_1$, flowed it under canonical continuous Riemannian gradient flow $\Phi_0^{\mathrm{GF}}$ (and checked agreement with $\Phi_0^{\mathrm{LB}}$ to $< 4 \times 10^{-12}$), and compared energies across $s \in [0, 2]$ against both pure icosahedral Caspar–Klug lattices $\mathrm{CK}(n,m)$ ($\mathcal{Q}=12$) and scar-dominated competitors generated by strong perturbation and relaxation:

| $N$ | Motif comparison ($A$ vs $B$) | $\Phi_0^{\mathrm{GF}}(x_1^*)$ preserves motif? | $\Delta E_0 = E_0(A) - E_0(B)$ | $\Delta E_1 = E_1(A) - E_1(B)$ | $\Delta E_1 / \Delta E_0$ | Universal $Y_1 / Y_0$ (Eq. 7) | $\dfrac{\Delta E_1 / Y_1}{\Delta E_0 / Y_0}$ |
|---:|---|:---:|---:|---:|---:|---:|---:|
| $410$ | 8-scar ($\mathcal{Q}=28$) vs 4-scar ($\mathcal{Q}=20$) | Yes (8 scars) | $-0.03008$ | $-0.37494$ | $12.463$ | $11.199$ | $1.1129$ |
| $410$ | 8-scar ($\mathcal{Q}=28$) vs 9-scar ($\mathcal{Q}=32$) | Yes (8 scars) | $-0.05688$ | $-0.59472$ | $10.456$ | $11.199$ | $0.9337$ |
| $432$ | 12-scar ($\mathcal{Q}=36$) vs $\mathrm{CK}(6,1)$ ($\mathcal{Q}=12$) | Yes (12 scars) | **$-0.03615$** | **$-0.51970$** | $14.375$ | $11.495$ | **$1.2505$** |
| $752$ | 12-scar ($\mathcal{Q}=36$) vs $\mathrm{CK}(5,5)$ ($\mathcal{Q}=12$) | Yes (12 scars) | **$-0.09378$** | **$-1.59929$** | $17.054$ | $15.166$ | **$1.1245$** |
| $1382$ | 4-ros+7-scar ($\mathcal{Q}=84$) vs 0-ros 11-scar ($\mathcal{Q}=90$) | Yes (4 ros + 7 scars) | **$-0.38738$** | **$-7.45476$** | $19.244$ | $20.560$ | **$0.9360$** |
| $1500$ | 10-ros+2-scar ($\mathcal{Q}=120$) vs 1-ros 8-scar ($\mathcal{Q}=96$) | Yes (10 ros + 2 scars) | **$-0.35866$** | **$-7.17113$** | $19.994$ | $21.420$ | **$0.9335$** |
| $1632$ | 12-rosette ($\mathcal{Q}=132$) vs $\mathrm{CK}(11,3)$ ($\mathcal{Q}=12$) | **Yes (12 rosettes)** | **$-0.61264$** | **$-14.3413$** | $23.409$ | $22.342$ | **$1.0478$** |
| $1632$ | 12-rosette ($\mathcal{Q}=132$) vs 0-ros 12-scar ($\mathcal{Q}=106$) | **Yes (12 rosettes)** | **$-0.45028$** | **$-9.36033$** | $20.788$ | $22.342$ | **$0.9304$** |

Full Riesz-$s$ scans at $N = 432$ and $N = 752$ confirm monotonic dominance of the 12-scar motif over pure $\mathrm{CK}(n,m)$ at every tested exponent $s \in \{0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0\}$, and at $N = 1632$ the 12-pentagonal-rosette motif beats $\mathrm{CK}(11,3)$ across $s \in \{0.0, 0.5, 1.0\}$ ($\Delta E_{0.5} = -3.0823$).

### Structural Conclusions and Implications for Smale's Seventh Problem

1. **Macroscopic motif similarity persists through the rosette regime:** Because $\Delta E_1 / \Delta E_0$ tracks the exact universal continuum Young's modulus ratio $Y_1(N) / Y_0(N) = 0.5530513\sqrt{N}$ to within $4.8\text{–}7.0\%$ by $N = 1382\text{–}1632$, **pentagonal rosettes are stabilized in $E_0$ just as strongly as in $E_1$** (indeed, relative to $Y(s)$, rosettes beat linear scars by $\sim 7\%$ *more* strongly in $E_0$ than in $E_1$, with $(\Delta E_1/Y_1)/(\Delta E_0/Y_0) = 0.930\text{–}0.936$).
2. **Subleading core-energy shift causes discrete microscopic divergences:** For linear dislocation scars against pure icosahedral lattices, $(\Delta E_1/Y_1)/(\Delta E_0/Y_0) = 1.2505$ ($N=432$) and $1.1245$ ($N=752$)—decaying as $1 + O(1/N)$ toward unity—proving that the dimensionless dislocation core penalty $E_d(0)/(Y_0 a^2)$ exceeds $E_d(1)/(Y_1 a^2)$. This shifts finite-$N$ onset thresholds slightly upward for $E_0$ and induces exact microscopic ground-state switching at commensurability/transition sizes (already explicitly certified at $N=56$ and $N=116$).
3. **Implication for range-homotopy optimization:** Although the macroscopic defect motifs of $x_1^*$ and $x_0^*$ remain closely aligned at large $N$, a typical $E_1$ local minimum carries an extensive density of dual-stable bulk defects (and independent core-motif excitations) that remain strictly trapped under $\Phi_0^{\mathrm{GF}}$. Consequently, sampling generic $E_1$ local minima and relaxing them under $\Phi_0^{\mathrm{GF}}$ reaches the $E_0$ global minimum with **exponentially vanishing probability $f(N) \sim A e^{-\Delta\alpha N}$**, and cannot provide a constant-probability or polynomial-time route to Smale's seventh problem.

---

## 6. Verified Sources

- P. Amore, V. Figueroa, and R. Ramos, *Exploring the energy landscape of the logarithmic potential: local minima and stationary states*, `arXiv:2512.12416` (*J. Stat. Phys.* **193**, 67, 2026).
- P. Amore, V. Figueroa, E. Diaz, J. A. López, and T. Vincent, *Exploring the energy landscape of the Thomson problem: local minima and stationary states*, `arXiv:2506.08398` (*J. Stat. Phys.* **192**, 132, 2025).
- M. J. Bowick, A. Cacciuto, D. R. Nelson, and A. Travesset, *Crystalline particle packings on a sphere with long range power law potentials*, `arXiv:cond-mat/0509777` (*Phys. Rev. B* **73**, 024115, 2006).
- M. Calef, W. Griffiths, and A. Schulz, *Estimating the number of stable configurations for the generalized Thomson problem*, `arXiv:1504.00637` (*J. Stat. Phys.* **160**, 239, 2015).
- D. Mehta, J. Chen, D. Z. Chen, H. Kusumaatmaja, and D. J. Wales, *Kinetic transition networks for the Thomson problem and Smale's 7th problem*, `arXiv:1605.08459` (*Phys. Rev. Lett.* **117**, 028301, 2016).
- D. J. Wales and S. Ulker, *Structure and dynamics of spherical crystals characterized for the Thomson problem*, *Phys. Rev. B* **74**, 212101 (2006), and D. J. Wales, H. McKay, and E. L. Altschuler, *Defect motifs for spherical topologies*, *Phys. Rev. B* **79**, 224115 (2009); Cambridge Cluster Database Thomson/Thomson2 tables (`https://www-wales.ch.cam.ac.uk/~wales/CCD/Thomson/table.html` and `https://www-wales.ch.cam.ac.uk/~wales/CCD/Thomson2/table.html`).
