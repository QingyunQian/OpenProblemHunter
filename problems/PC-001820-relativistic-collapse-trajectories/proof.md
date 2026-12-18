# Relativistic Collapse Trajectories for the Gundhi–Diósi–Carlesso Master Equation (PC-001820)

## Executive Summary and Main Verdict

We completely resolve the open question of whether the noise-averaged density-operator dynamics of the Gundhi–Diósi–Carlesso (GDC) relativistic non-Markovian collapse model admits a stochastic unraveling into normalized pure-state trajectories satisfying:
- **(i) Genuine localization (collapse)** of individual realizations;
- **(ii) Born-rule averaging** reproducing the GDC noise-averaged density-operator map $\Phi_{\Sigma_0}^{\Sigma}$;
- **(iii) Foliation independence**, assigning pure states to arbitrary spacelike Cauchy surfaces $\Sigma \succeq \Sigma_0$ without a preferred foliation so that for a fixed noise history the state on a final surface $\Sigma_f$ does not depend on the sequence of intermediate surfaces.

Our resolution establishes a **sharp structural dichotomy** between two mathematically inequivalent meanings of requirement **(ii)**:

1. **Single-Surface Born-Rule Ensembles — YES (Theorem 1, Explicit Construction):**
   If requirement (ii) asks only that on each individual Cauchy surface $\Sigma \succeq \Sigma_0$ the normalized pure states $|\psi_\Sigma[\phi]\rangle$ weighted by the surface-dependent Born-rule ("cooked") probability measure $d\mathbb{P}_\Sigma[\phi] = \|\,|\tilde\psi_\Sigma[\phi]\rangle\,\|^2 d\mathbb{Q}[\phi]$ reproduce $\Phi_{\Sigma_0}^{\Sigma}(\rho_0)$, then **an explicit, manifestly Lorentz-covariant, all-orders, strictly foliation-independent family of localizing pure-state unravelings exists**. We construct the full family $\hat V_{\Sigma_0}^{\Sigma}[\phi; S]$ (extending the non-relativistic Gaussian stochastic Schrödinger classification of Diósi and Ferialdi to arbitrary spacelike Cauchy surfaces in Minkowski spacetime), prove exact Tomonaga–Schwinger integrability $\left[\frac{\delta}{\delta\Sigma(x)},\frac{\delta}{\delta\Sigma(y)}\right]|\tilde\psi_\Sigma[\phi]\rangle = 0$ for all spacelike $(x-y)^2 < 0$, prove exact all-orders equivalence $\mathbb{E}_{\mathbb{P}_\Sigma}[|\psi_\Sigma[\phi]\rangle\langle\psi_\Sigma[\phi]|] = \Phi_{\Sigma_0}^{\Sigma}(|\psi_0\rangle\langle\psi_0|)$ via both left–right cumulants and an exact Hubbard–Stratonovich representation, and prove exponential localization with exact Born probabilities for the maximally collapsing real-noise choice $S = -G$.

2. **Genuine Pure-State Stochastic Trajectories on a Single Consistent Probability Space — NO (Theorems 2–5, Sharp No-Go Theorems):**
   If requirement (ii) demands genuine **trajectories**—i.e., a **single** surface-independent Born-rule probability measure $\mathbb{P}$ on complete noise histories whose marginals reproduce $\Phi_{\Sigma_0}^{\Sigma}(\rho_0)$ across all Cauchy surfaces $\Sigma \succeq \Sigma_0$ simultaneously (projective/Kolmogorov consistency $\mathbb{P}_{\Sigma_2}|_{\mathcal{F}_{\Sigma_1}} = \mathbb{P}_{\Sigma_1}$ for $\Sigma_0 \preceq \Sigma_1 \preceq \Sigma_2$), or equivalently a norm-preserving nonlinear Tomonaga–Schwinger equation driven by a fixed surface-independent measure $\mathbb{Q}$—then **no genuinely collapsing pure-state unraveling exists** for any non-Markovian Lorentz-invariant GDC kernel without an ultraviolet-divergent white-noise $\delta^{(1+d)}(x-y)$ component. Specifically:
   - **Theorem 2 (Exact Collapse–Martingale Dichotomy for Linear Gaussian Unravelings):** For every linear Gaussian unraveling $\hat V_{\Sigma_0}^{\Sigma}[\phi; S]$ (even without assuming Lorentz invariance of $S$), projective consistency $\mathbb{P}_{\Sigma_2}|_{\mathcal{F}_{\Sigma_1}} = \mathbb{P}_{\Sigma_1}$ across Cauchy surfaces holds if and only if the collapse-noise covariance $B = \frac{1}{2}(G - \operatorname{Re}S)$ and cross-covariance $C = \frac{1}{2}\operatorname{Im}S$ are supported strictly on the diagonal $x = y$. Combined with the block-positivity bound $0 \le \hat B(q) \le \mathcal{G}(q)$, every non-Markovian Lorentz-invariant kernel with $\operatorname{ess\,inf}_q \mathcal{G}(q) = 0$ (including GDC's $\mathcal{G}(q^2) = \exp(-(q^2)^2/\beta^4)$ and Pearle's $\theta(-q^2)\exp(a^2 q^2)$) forces $B \equiv 0$, $C \equiv 0$, $S \equiv G$—purely random unitary evolution with zero collapse. Evaluating intermediate states $|\psi_{\Sigma_1}[z]\rangle$ under a later measure $\mathbb{P}_{\Sigma_2}$ fails to reproduce $\Phi_{\Sigma_0}^{\Sigma_1}(\rho_0)$, violating even diagonal Born probabilities.
   - **Theorem 3 (Tomonaga–Schwinger Non-Integrability of Fixed-Measure Girsanov-Shifted Nonlinear Collapse Equations):** Fixing a surface-independent noise measure $\mathbb{Q}$ via a state-dependent Girsanov shift (as in non-Markovian quantum state diffusion and Adler–Bassi's fixed-measure nonlinear equation) necessarily breaks Tomonaga–Schwinger integrability at spacelike separation on entangled states, $\left[\frac{\delta}{\delta\Sigma(y)}, \frac{\delta}{\delta\Sigma(x)}\right]|\psi_\Sigma[w]\rangle \neq 0$, violating condition (iii). Unlike Diósi's anti-Hermitian nonlinear Tomonaga–Schwinger equation, where spacelike expectation values are preserved via commutators, a Hermitian collapse coupling alters spacelike expectation values via anticommutators proportional to $\operatorname{Cov}_{\psi_\Sigma}(\hat Q(x),\hat Q(y))$.
   - **Theorem 4 (Model-Independent Obstruction for All Adapted Martingale-Consistent Kraus Unravelings):** Dropping Gaussianity and Markovianity completely, every adapted linear Kraus unraveling $\{K_\Sigma[\omega]\}$ (including arbitrary non-Gaussian, jump, or flash unravelings) with projectively consistent Born-rule measures satisfies an exact operator-martingale data-processing inequality (valid even for singular/projective Kraus operators via Moore–Penrose pseudoinverses). Across spacelike bubble deformations $\Omega(\Sigma_0,\Sigma_A) = R_1$, $\Omega(\Sigma_0,\Sigma_f) = R_1 \cup R_2$ ($R_1 \perp R_2$), the transition map $\mathcal{E}_{f|A} = \Phi_{R_1\cup R_2} \circ \Phi_{R_1}^{-1}$ is **not even positive** for any $G(x-y) \not\equiv 0$ at spacelike separation; moreover, anti-correlated (or correlated) spacelike Bell superpositions enforce a universal unitarity-forcing bound driving $\mathbb{E}_{\mathbb{Q}}[(\|K_{\Sigma_A}|q_+\rangle\| - \|K_{\Sigma_A}|q_-\rangle\|)^2] \to 0$ whenever the spacelike correlation ratio $|\rho_{12}| \to 1$ (verified for both continuous kernels and GDC's logarithmically light-cone-singular kernel). Independently, a **Universal Light-Cone Recoherence Lemma** shows that for every non-zero Lorentz-invariant spectrum $\mathcal{G}(q^2) \in L^1(\mathbb{R})$, light-cone peaking around $\omega = \pm k_0$ produces strong recoherence $s_{k_0}(2\pi/k_0)/s_{k_0}(\pi/k_0) = O(k_0^{-4}) \to 0$ even on flat constant-time hyperplanes and in a heavy massive Klein–Gordon field ($m \gg k_0 \gg \beta$), blocking permanent collapse in any martingale-consistent Kraus unraveling.
   - **Theorem 5 (Auxiliary-Space Dilations and Paley–Wiener Causal Factorization Obstruction):** Relaxing pure states on the field Hilbert space $\mathcal{H}_S$ to mixed conditional matter states obtained by tracing out uncollapsed future auxiliary degrees of freedom (as in unmodified flash-based CPQM or Wiseman–Gambetta's entangled-detector measurement scheme) yields consistent, foliation-independent trajectories only when $G = g * \tilde g$ admits a causal past-lightcone factorization $\operatorname{supp}(g) \subseteq J^-(0)$, and even then the conditional matter state on $\Sigma$ is strictly **mixed**. Moreover, by the Paley–Wiener logarithmic integrability theorem, GDC's proposed kernel $\mathcal{G}(q^2) = \exp(-(q^2)^2/\beta^4)$ (and Pearle's $\theta(-q^2)e^{a^2 q^2}$) admits **no** causal past-lightcone factorization at all.

| Unraveling Class | (i) Genuine Collapse | (ii-a) Exact Single-Surface Born Average | (ii-b) Consistent Single Measure $\mathbb{P}$ Across Surfaces | (iii) Foliation Independence | Pure States in $\mathcal{H}_S$ |
|---|:---:|:---:|:---:|:---:|:---:|
| Random unitary $\hat U_{\Sigma_0}^\Sigma[\xi]$ ($S = +G$) | **No** | Yes | Yes | Yes | Yes |
| Linear functional $\hat V_{\Sigma_0}^\Sigma[\phi; S]$ ($S \neq G$, cooked $\mathbb{P}_\Sigma$) | **Yes** | **Yes** | **No** (Thm. 2) | **Yes** (Thm. 1) | **Yes** |
| Fixed-measure Girsanov nonlinear TS SDE | **Yes** | Yes (per foliation) | Yes (fixed $\mathbb{Q}$) | **No** (Thm. 3) | Yes |
| Arbitrary adapted martingale-consistent Kraus $\{K_\Sigma[\omega]\}$ | **Blocked** (Thm. 4) | Yes | Yes | Yes | Yes |
| Causal auxiliary-qubit dilation (when $G = g * \tilde g$ exists) | Yes (joint space) | Yes | Yes | Yes | **No** (Mixed, Thm. 5) |

---

## 1. Setup and Exact GDC Density-Operator Dynamics

We work in $(1+d)$-dimensional Minkowski spacetime $\mathbb{M} = \mathbb{R}^{1,d}$ ($d=3$, with $(1+1)$D explicit checks for $d=1$) using natural units $\hbar = c = 1$ and the mostly-minus metric signature $(+,-,\dots,-)$ of Gundhi, Diósi, and Carlesso [1] and Piccione [3], so that $(x-y)^2 = (x^0 - y^0)^2 - |\mathbf{x} - \mathbf{y}|^2 < 0$ denotes spacelike separation.

Let $\Sigma_0 \subset \mathbb{M}$ be an initial spacelike Cauchy surface, and let $\mathcal{C}(\Sigma_0)$ denote the partially ordered set of spacelike Cauchy surfaces $\Sigma \succeq \Sigma_0$ lying nowhere to the past of $\Sigma_0$. For any $\Sigma \in \mathcal{C}(\Sigma_0)$, define the intervening four-volume
$$
\Omega(\Sigma_0, \Sigma) := J^+(\Sigma_0) \cap J^-(\Sigma),
$$
where $J^\pm(\Sigma)$ denote the causal future and causal past of $\Sigma$.

Let $\mathcal{H}_S$ be the Hilbert space of the real scalar quantum field with free Klein–Gordon Hamiltonian $\hat H_0$. Passing to the interaction picture with respect to $\hat H_0$, let $\hat Q(x)$ be a local, Lorentz-scalar, Hermitian field operator (in Ref. [1], $\hat Q(x) = \frac{1}{2}\alpha \hat\varphi^2(x)$, or its UV-regularized/smeared local analogue) satisfying **microcausality**:
$$
[\hat Q(x), \hat Q(y)] = 0 \qquad \text{whenever } (x-y)^2 < 0.
\tag{1.1}
$$
Let $\xi(x)$ be a centered real Gaussian random field on $\mathbb{M}$ with law $\mathbb{Q}$ and real, symmetric, positive-definite, Lorentz-invariant covariance kernel
$$
\mathbb{E}_{\mathbb{Q}}[\xi(x)] = 0, \qquad \mathbb{E}_{\mathbb{Q}}[\xi(x)\xi(y)] = G(x-y) = G(y-x) \in \mathbb{R}, \qquad G(\Lambda z) = G(z),
\tag{1.2}
$$
whose four-dimensional Fourier transform $\mathcal{G}(q) = \int d^{1+d}x\, e^{i q\cdot x} G(x) \ge 0$ is a non-negative Lorentz-invariant tempered measure/function (e.g., GDC's choice $\mathcal{G}(q^2) = \exp(-(q^2)^2/\beta^4)$ [1], or Pearle's $\mathcal{G}(q^2) = \theta(-q^2)\exp(a^2 q^2)$ [11]).

For any coupling constant $\gamma > 0$ and any Cauchy surface $\Sigma \succeq \Sigma_0$, the stochastic unitary Tomonaga–Schwinger evolution operator
$$
\hat U_{\Sigma_0}^{\Sigma}[\xi] := \mathcal{T}\exp\!\left(-i\sqrt{\gamma}\int_{\Omega(\Sigma_0,\Sigma)} d^{1+d}x\, \xi(x)\,\hat Q(x)\right)
\tag{1.3}
$$
is manifestly foliation-independent by Eq. (1.1). Averaging over $\xi \sim \mathbb{Q}$ yields the exact, all-orders **GDC noise-averaged density-operator map** [1, 3, 5]
$$
\rho(\Sigma) = \Phi_{\Sigma_0}^{\Sigma}(\rho_0) := \mathbb{E}_{\mathbb{Q}}\!\left[\hat U_{\Sigma_0}^{\Sigma}[\xi]\,\rho_0\,\hat U_{\Sigma_0}^{\Sigma}[\xi]^\dagger\right]
= \mathcal{T}_{LR}\exp\!\left(-\frac{\gamma}{2}\iint_{\Omega(\Sigma_0,\Sigma)^2} d^{1+d}x\, d^{1+d}y\, G(x-y)\,\mathcal{Q}(x)\mathcal{Q}(y)\right)\rho_0,
\tag{1.4}
$$
where $\mathcal{Q}(x)(\cdot) := [\hat Q(x), \cdot] = (\hat Q_L(x) - \hat Q_R(x))(\cdot)$ in the left–right (LR) superoperator notation ($\hat A_L \rho := \hat A \rho$, $\hat A_R \rho := \rho \hat A$), and $\mathcal{T}_{LR}$ denotes chronological ordering of both left- and right-acting superoperators (so $\mathcal{T}_L$ orders $\hat Q$ chronologically on the left of $\rho_0$, while $\mathcal{T}_R$ orders $\hat Q$ anti-chronologically on the right of $\rho_0$, matching $\hat U^\dagger$). Because $[\hat Q(x), \hat Q(y)] = 0$ at spacelike separation, $[\mathcal{Q}(x), \mathcal{Q}(y)] = 0$ for $(x-y)^2 < 0$, so $\Phi_{\Sigma_0}^{\Sigma}$ is a manifestly Lorentz-covariant, foliation-independent, completely positive, trace-preserving (CPTP) map.

As explicitly noted in the problem statement and established by Piccione [3], GDC's additional prescription of normal-ordering evolved observables ($\hat O(z) \mapsto :\!\hat O(z)\!:$) does not preserve positivity—for a single bosonic mode in a squeezed vacuum state $|r\rangle$ ($r > 0$), $\langle r|\hat X^2|r\rangle = \frac{1}{2}e^{-2r} > 0$ whereas $\langle r|:\!\hat X^2\!:|r\rangle = -\frac{1}{2}(1 - e^{-2r}) < 0$—and therefore cannot arise from averaging pure states. Throughout this proof, the target dynamics is strictly the CPTP noise-averaged map $\Phi_{\Sigma_0}^{\Sigma}$ of Eq. (1.4). All formal continuum expressions below are understood rigorously for bounded/UV-regularized local operators $\hat Q(x)$ (or on discrete causal lattices and finite-volume cutoffs), with all algebraic and causal obstructions independent of UV regularization.

---

## 2. Theorem 1: Explicit Foliation-Independent Single-Surface Collapse Unravelings

### Theorem 1 (Covariant Non-Markovian Linear Unravelings on Arbitrary Cauchy Surfaces)
Let $G(x-y)$ be any real, symmetric, positive-definite, Lorentz-invariant kernel, and let $S(x-y) = S(y-x)$ be any complex, symmetric, Lorentz-invariant kernel satisfying the block-positivity condition
$$
\begin{pmatrix} G & S \\ S^* & G \end{pmatrix} \ge 0.
\tag{2.1}
$$
Let $\phi(x) = u(x) + i v(x)$ be a centered complex Gaussian random field on $\mathbb{M}$ under the raw Gaussian measure $\mathbb{Q}$ with covariances
$$
\mathbb{E}_{\mathbb{Q}}[\phi^*(x)\phi(y)] = G(x-y), \qquad \mathbb{E}_{\mathbb{Q}}[\phi(x)\phi(y)] = S(x-y),
\tag{2.2}
$$
or equivalently real covariances $A := \mathbb{E}_{\mathbb{Q}}[uu] = \frac{1}{2}(G + \operatorname{Re}S) \ge 0$, $B := \mathbb{E}_{\mathbb{Q}}[vv] = \frac{1}{2}(G - \operatorname{Re}S) \ge 0$, and $C := \mathbb{E}_{\mathbb{Q}}[uv] = \frac{1}{2}\operatorname{Im}S$. For any Cauchy surface $\Sigma \succeq \Sigma_0$, define the linear Green/Kraus operator
$$
\hat V_{\Sigma_0}^{\Sigma}[\phi; S] := \mathcal{T}\exp\!\left(-i\sqrt{\gamma}\int_{\Omega(\Sigma_0,\Sigma)} d^{1+d}x\,\phi(x)\,\hat Q(x) - \frac{\gamma}{2}\iint_{\Omega(\Sigma_0,\Sigma)^2} d^{1+d}x\,d^{1+d}y\,[G(x-y) - S(x-y)]\,\hat Q(x)\hat Q(y)\right),
\tag{2.3}
$$
the unnormalized state $|\tilde\psi_\Sigma[\phi]\rangle := \hat V_{\Sigma_0}^{\Sigma}[\phi; S]|\psi_0\rangle$, the normalized pure state $|\psi_\Sigma[\phi]\rangle := |\tilde\psi_\Sigma[\phi]\rangle / \|\,|\tilde\psi_\Sigma[\phi]\rangle\,\|$, and the single-surface Born-rule ("cooked") probability measure
$$
d\mathbb{P}_\Sigma[\phi] := \|\,|\tilde\psi_\Sigma[\phi]\rangle\,\|^2 \, d\mathbb{Q}[\phi].
\tag{2.4}
$$
In particular, setting $S = -G$ (purely imaginary $\phi(x) = i z(x)$, where $z(x)$ is a **real** centered Gaussian field with $\mathbb{E}_{\mathbb{Q}}[z(x)z(y)] = G(x-y)$) gives the maximally localizing real-noise collapse operator
$$
\hat V_{\Sigma_0}^{\Sigma}[z] = \mathcal{T}\exp\!\left(\sqrt{\gamma}\int_{\Omega(\Sigma_0,\Sigma)} d^{1+d}x\,z(x)\,\hat Q(x) - \gamma\iint_{\Omega(\Sigma_0,\Sigma)^2} d^{1+d}x\,d^{1+d}y\,G(x-y)\,\hat Q(x)\hat Q(y)\right).
\tag{2.5}
$$
Then for every admissible kernel $S$:
1. **(Exact Functional Tomonaga–Schwinger Equation and Integrability — Condition (iii)):** Assuming $G - S$ has no equal-time finite-measure singularity on $\Sigma$, $|\tilde\psi_\Sigma[\phi]\rangle$ obeys the functional Tomonaga–Schwinger equation
   $$
   \frac{\delta |\tilde\psi_\Sigma[\phi]\rangle}{\delta \Sigma(x)} = -i\sqrt{\gamma}\,\hat Q(x)\!\left(\phi(x) + \int_{\Omega(\Sigma_0,\Sigma)} d^{1+d}y\,[G(x-y) - S(x-y)]\,\frac{\delta}{\delta\phi(y)}\right)|\tilde\psi_\Sigma[\phi]\rangle \qquad (x \in \Sigma),
   \tag{2.6}
   $$
   which reduces for $S = -G$ ($\phi = i z$) to
   $$
   \frac{\delta |\tilde\psi_\Sigma[z]\rangle}{\delta \Sigma(x)} = \sqrt{\gamma}\,\hat Q(x)\!\left(z(x) - 2\int_{\Omega(\Sigma_0,\Sigma)} d^{1+d}y\,G(x-y)\,\frac{\delta}{\delta z(y)}\right)|\tilde\psi_\Sigma[z]\rangle.
   \tag{2.7}
   $$
   Equation (2.6) satisfies the **exact Tomonaga–Schwinger integrability condition**
   $$
   \left[\frac{\delta}{\delta \Sigma(y)}, \frac{\delta}{\delta \Sigma(x)}\right]|\tilde\psi_\Sigma[\phi]\rangle = 0 \qquad \forall\, x, y \in \Sigma,\;\; (x-y)^2 < 0.
   \tag{2.8}
   $$
   Both $|\tilde\psi_\Sigma[\phi]\rangle$ and the normalized state $|\psi_\Sigma[\phi]\rangle$ depend only on $\Sigma$ and the causal restriction $\phi|_{\Omega(\Sigma_0,\Sigma)}$, are **strictly foliation-independent** for every fixed noise history $\phi$, and transform covariantly under proper orthochronous Poincaré transformations: $\hat U(\Lambda, a)\hat V_{\Sigma_0}^\Sigma[\phi; S]\hat U(\Lambda, a)^\dagger = \hat V_{\Lambda\Sigma_0+a}^{\Lambda\Sigma+a}[\phi'; S]$ with $\phi'(x') = \phi(\Lambda^{-1}(x'-a))$.
2. **(Exact Single-Surface Born-Rule Averaging — Condition (ii) per Surface):** For every $\Sigma \succeq \Sigma_0$ and every pure initial state $|\psi_0\rangle$ ($\rho_0 = |\psi_0\rangle\langle\psi_0|$), $d\mathbb{P}_\Sigma[\phi]$ is a normalized probability measure ($\int d\mathbb{P}_\Sigma = 1$) and reproduces the exact all-orders GDC density-operator dynamics:
   $$
   \mathbb{E}_{\mathbb{P}_\Sigma}\!\left[|\psi_\Sigma[\phi]\rangle\langle\psi_\Sigma[\phi]|\right]
   = \mathbb{E}_{\mathbb{Q}}\!\left[\hat V_{\Sigma_0}^{\Sigma}[\phi; S]\,\rho_0\,\hat V_{\Sigma_0}^{\Sigma}[\phi; S]^\dagger\right]
   = \Phi_{\Sigma_0}^{\Sigma}(\rho_0).
   \tag{2.9}
   $$
3. **(Genuine Localization / Collapse — Condition (i)):** Whenever $B = \frac{1}{2}(G - \operatorname{Re}S) \not\equiv 0$ (maximally at $S = -G$, where $B = G$, in contrast to the random unitary limit $S = +G$ where $B = 0$), individual realizations collapse. Specifically, in the commuting/macroscopic regime ($[\hat Q(x), \hat Q(y)] = 0$ on the relevant subspace) for any two-branch superposition $|\psi_0\rangle = c_1|q_1\rangle + c_2|q_2\rangle$ of common eigenmanifolds $\hat Q(x)|q_a\rangle = q_a(x)|q_a\rangle$ and any diagonal observable $\hat A = \lambda_1|q_1\rangle\langle q_1| + \lambda_2|q_2\rangle\langle q_2|$,
   $$
   \mathbb{E}_{\mathbb{P}_\Sigma}\!\left[\operatorname{Var}_{\psi_\Sigma}(\hat A)\right]
   \le (\lambda_1 - \lambda_2)^2 |c_1||c_2|\,\exp\!\left(-\frac{1}{2}\Delta_{B,12}^2(\Omega(\Sigma_0,\Sigma))\right),
   \tag{2.10}
   $$
   with exact collapse distance squared
   $$
   \Delta_{B,12}^2(\Omega) := \gamma\iint_{\Omega^2} d^{1+d}x\,d^{1+d}y\,(q_2(x) - q_1(x))\,B(x-y)\,(q_2(y) - q_1(y)) \ge 0,
   \tag{2.11}
   $$
   and exact Born-rule branch weights $\mathbb{E}_{\mathbb{P}_\Sigma}[|\langle q_a|\psi_\Sigma[\phi]\rangle|^2] = |c_a|^2$. Whenever $\Delta_{B,12}^2(\Omega) \to \infty$ (e.g., linearly in proper time for macroscopically distinct spatial densities whenever $\hat B(0) > 0$, as for GDC's kernel at $S = -G$ where $\hat B(0) = \mathcal{G}(0) = 1$), individual realizations collapse exponentially to $|q_1\rangle$ or $|q_2\rangle$ with exact Born probabilities $|c_1|^2, |c_2|^2$.

### Proof of Theorem 1

**Step 1 (Hubbard–Stratonovich Representation and Well-Definedness):**
For any real symmetric $S \le G$ (so $G - S = 2 B \ge 0$), let $\eta(x)$ be an independent centered real Gaussian field with covariance $\mathbb{E}_\eta[\eta(x)\eta(y)] = G(x-y) - S(x-y)$. For every fixed $(\phi, \eta)$, the single-integral time-ordered exponential $\mathcal{T}\exp\big(\sqrt{\gamma}\int_{\Omega(\Sigma_0,\Sigma)} (-i\phi(x) + i\eta(x))\hat Q(x)\,d^{1+d}x\big)$ is well-defined and manifestly foliation-independent by microcausality (1.1). Taking the Gaussian expectation over $\eta$ term-by-term inside the Dyson series (using Isserlis'/Wick's theorem on the symmetric $\mathcal{T}$-product, exactly as in Refs. [3, 5]) gives the exact identity
$$
\hat V_{\Sigma_0}^{\Sigma}[\phi; S] = \mathbb{E}_\eta\!\left[\mathcal{T}\exp\!\left(\sqrt{\gamma}\int_{\Omega(\Sigma_0,\Sigma)} d^{1+d}x\,(-i\phi(x) + i\eta(x))\,\hat Q(x)\right)\right].
\tag{2.12}
$$
For general complex symmetric $S$ satisfying Eq. (2.1), Eq. (2.3) is defined directly by its time-ordered Dyson expansion, which is manifestly foliation-independent because every term involves $\mathcal{T}\{\hat Q(x_1)\cdots\hat Q(x_n)\}$ and $[\hat Q(x), \hat Q(y)] = 0$ at spacelike separation.

**Step 2 (Exact Functional Tomonaga–Schwinger Equation and Integrability):**
Denote $\Omega := \Omega(\Sigma_0, \Sigma)$, $A_\Omega[\phi] := -i\sqrt{\gamma}\int_\Omega \phi(u)\hat Q(u)\,d^{1+d}u$, and $B_\Omega := -\frac{\gamma}{2}\iint_{\Omega^2}(G-S)(u-v)\hat Q(u)\hat Q(v)\,d^{1+d}u\,d^{1+d}v$. Because $\hat V_{\Sigma_0}^\Sigma[\phi; S] = \mathcal{T}\exp(A_\Omega[\phi] + B_\Omega)$ is holomorphic in $\phi$ (independent of $\phi^*$) and $\mathcal{T}$ is totally symmetric in its arguments, differentiating the Dyson series with respect to $\phi(y)$ ($y \in \Omega$) yields the exact all-orders identity
$$
\frac{\delta}{\delta \phi(y)}\hat V_{\Sigma_0}^{\Sigma}[\phi; S] = \mathcal{T}\!\left\{(-i\sqrt{\gamma}\,\hat Q(y))\exp(A_\Omega[\phi] + B_\Omega)\right\}.
\tag{2.13}
$$
Now perform an infinitesimal future normal deformation $\Sigma \to \Sigma + \delta\Sigma(x)$ around $x \in \Sigma$ adding an infinitesimal four-volume $\delta\Omega_x$ of measure $\delta^{1+d}x$. Since $G - S$ is symmetric and has no equal-time finite-measure singularity on $\Sigma$, the variation of the exponent is $\delta(A_\Omega + B_\Omega) = \delta^{1+d}x\big(-i\sqrt{\gamma}\phi(x)\hat Q(x) - \gamma\int_\Omega d^{1+d}y\,(G-S)(x-y)\hat Q(x)\hat Q(y)\big) + o(\delta^{1+d}x)$. Because $\Sigma$ is a Cauchy surface and $x \in \Sigma$, every point $u \in \Omega(\Sigma_0, \Sigma)$ lies either in $J^-(x)$ (strictly earlier than $x$) or is spacelike separated from $x$ (where $[\hat Q(x), \hat Q(u)] = 0$). Hence $\hat Q(x)$ pulls all the way to the **left** outside $\mathcal{T}\{\cdots\}$:
$$
\frac{\delta \hat V_{\Sigma_0}^{\Sigma}[\phi; S]}{\delta \Sigma(x)}
= -i\sqrt{\gamma}\,\hat Q(x)\phi(x)\hat V_{\Sigma_0}^{\Sigma}[\phi; S] - \gamma\,\hat Q(x)\int_\Omega d^{1+d}y\,(G-S)(x-y)\,\mathcal{T}\!\left\{\hat Q(y)\exp(A_\Omega + B_\Omega)\right\}.
$$
Substituting Eq. (2.13) (noting $(-i\sqrt{\gamma})\cdot(-i\sqrt{\gamma}) = -\gamma$) gives Eq. (2.6). Setting $S = -G$ and $\phi = i z$ (so $\frac{\delta}{\delta\phi} = -i\frac{\delta}{\delta z}$ and $G - S = 2G$) gives Eq. (2.7).

To verify the integrability commutator (2.8) directly from the differential equation (2.6), let $\hat\Lambda_\Sigma(x) := \phi(x) + \int_\Omega d^{1+d}u\,(G-S)(x-u)\frac{\delta}{\delta\phi(u)}$ and $\hat K_\Sigma(x) := -i\sqrt{\gamma}\,\hat Q(x)\hat\Lambda_\Sigma(x)$. Compare two infinitesimal spacelike-separated future deformations $\delta\Omega_x$ (volume $\epsilon_1$) and $\delta\Omega_y$ (volume $\epsilon_2$) at distinct points $x, y \in \Sigma$ ($(x-y)^2 < 0$):
- Deforming first at $x$ ($\Sigma \to \Sigma_x$) gives $|\tilde\psi_{\Sigma_x}\rangle = |\tilde\psi_\Sigma\rangle + \epsilon_1 \hat K_\Sigma(x)|\tilde\psi_\Sigma\rangle + O(\epsilon_1^2)$, introducing explicit dependence on $\phi(x)$ with derivative $\frac{\delta}{\delta\phi(x)}|\tilde\psi_{\Sigma_x}\rangle = -i\sqrt{\gamma}\,\epsilon_1\hat Q(x)|\tilde\psi_\Sigma\rangle + O(\epsilon_1^2)$.
- Next deforming at $y$ ($\Sigma_x \to \Sigma_{xy}$), the integral domain in $\hat\Lambda_{\Sigma_x}(y)$ is $\Omega \cup \delta\Omega_x$, so the boundary contribution from $u \in \delta\Omega_x$ adds $-\gamma\epsilon_1\epsilon_2 (G-S)(y-x)\hat Q(y)\hat Q(x)|\tilde\psi_\Sigma\rangle$, while the $\Omega$-part gives $\epsilon_1\epsilon_2 \hat K_\Sigma(y)\hat K_\Sigma(x)|\tilde\psi_\Sigma\rangle$ (since $x \notin \Omega$ commutes with $\frac{\delta}{\delta\phi(u)}$ for $u \in \Omega$).
- Subtracting the reverse order ($y$ then $x$) gives
$$
\left[\frac{\delta}{\delta\Sigma(y)}, \frac{\delta}{\delta\Sigma(x)}\right]|\tilde\psi_\Sigma[\phi]\rangle
= \big([\hat K_\Sigma(y), \hat K_\Sigma(x)] - \gamma(G-S)(y-x)[\hat Q(y), \hat Q(x)]\big)|\tilde\psi_\Sigma[\phi]\rangle = 0,
\tag{2.14}
$$
because $(G-S)(y-x) = (G-S)(x-y)$ is symmetric, $[\hat\Lambda_\Sigma(y), \hat\Lambda_\Sigma(x)] = 0$ (since $x, y \notin \Omega$ and $x \neq y$), and $[\hat Q(y), \hat Q(x)] = 0$ by microcausality (1.1). Normalization $|\psi_\Sigma[\phi]\rangle = |\tilde\psi_\Sigma[\phi]\rangle / \|\tilde\psi_\Sigma[\phi]\|$ manifestly preserves foliation independence.

**Step 3 (Exact Reproduction of the GDC Averaged Map):**
In LR superoperator notation, $(\hat V_{\Sigma_0}^\Sigma[\phi; S])^\dagger$ acts from the right with anti-chronological operator order $\overline{\mathcal{T}}$—which equals chronological superoperator order $\mathcal{T}_R$—and complex-conjugated scalar coefficients:
$$
\hat V_{\Sigma_0}^{\Sigma}[\phi; S]\,\rho_0\,\hat V_{\Sigma_0}^{\Sigma}[\phi; S]^\dagger
= \mathcal{T}_{LR}\exp\!\left(\sqrt{\gamma}\int_\Omega (-i\phi\,\hat Q_L + i\phi^*\,\hat Q_R) - \frac{\gamma}{2}\iint_{\Omega^2}\big[(G-S)\hat Q_L\hat Q_L + (G-S^*)\hat Q_R\hat Q_R\big]\right)\rho_0.
$$
Taking $\mathbb{E}_{\mathbb{Q}}[\cdots]$ via Gaussian Wick contractions (Eq. (2.2)) converts the linear-in-$(\phi,\phi^*)$ exponent into
$$
\frac{\gamma}{2}\iint_{\Omega^2} d^{1+d}x\,d^{1+d}y\,\mathcal{T}_{LR}\!\left[-S\,\hat Q_L\hat Q_L - S^*\,\hat Q_R\hat Q_R + G\,\hat Q_L\hat Q_R + G\,\hat Q_R\hat Q_L\right].
$$
Adding the counterterm $-\frac{\gamma}{2}\iint_{\Omega^2}[(G-S)\hat Q_L\hat Q_L + (G-S^*)\hat Q_R\hat Q_R]$ cancels $S$ and $S^*$ identically, leaving
$$
\mathbb{E}_{\mathbb{Q}}\!\left[\hat V_{\Sigma_0}^{\Sigma}[\phi; S]\,\rho_0\,\hat V_{\Sigma_0}^{\Sigma}[\phi; S]^\dagger\right]
= \mathcal{T}_{LR}\exp\!\left(-\frac{\gamma}{2}\iint_{\Omega^2} G(x-y)\,(\hat Q_L(x)-\hat Q_R(x))(\hat Q_L(y)-\hat Q_R(y))\right)\rho_0
= \Phi_{\Sigma_0}^{\Sigma}(\rho_0).
$$
(For real $S \le G$, the same identity follows in three lines from the Hubbard–Stratonovich formula (2.12): setting $\zeta_L = -i\phi + i\eta_1$ and $\zeta_R = +i\phi^* - i\eta_2$ with independent $\eta_1, \eta_2 \sim \mathcal{N}(0, G-S)$, direct computation gives $\mathbb{E}[\zeta_L\zeta_L] = \mathbb{E}[\zeta_R\zeta_R] = -G$ and $\mathbb{E}[\zeta_L\zeta_R] = +G$, identical to the unitary fields $(-i\xi, +i\xi)$.) Taking traces gives $\int d\mathbb{P}_\Sigma[\phi] = \mathbb{E}_{\mathbb{Q}}[\|\tilde\psi_\Sigma[\phi]\|^2] = \operatorname{Tr}\Phi_{\Sigma_0}^{\Sigma}(\rho_0) = 1$, and by definition (2.4),
$$
\mathbb{E}_{\mathbb{P}_\Sigma}\!\left[|\psi_\Sigma[\phi]\rangle\langle\psi_\Sigma[\phi]|\right]
= \int d\mathbb{Q}[\phi]\,\|\tilde\psi_\Sigma[\phi]\|^2\,\frac{|\tilde\psi_\Sigma[\phi]\rangle\langle\tilde\psi_\Sigma[\phi]|}{\|\tilde\psi_\Sigma[\phi]\|^2}
= \Phi_{\Sigma_0}^{\Sigma}(\rho_0).
$$

**Step 4 (Localization and Exact Variance Bound):**
In the commuting regime $\hat Q(x)|q_a\rangle = q_a(x)|q_a\rangle$, writing $\phi = u + i v$ gives
$$
\big|\langle q_a|\hat V_{\Sigma_0}^{\Sigma}[\phi; S]|q_a\rangle\big|^2
= \exp\!\left(2\sqrt{\gamma}\int_\Omega v(x) q_a(x)\,d^{1+d}x - 2\gamma\iint_{\Omega^2} B(x-y) q_a(x) q_a(y)\,d^{1+d}x\,d^{1+d}y\right).
\tag{2.15}
$$
For $|\psi_0\rangle = c_1|q_1\rangle + c_2|q_2\rangle$, let $w_a[\phi] := |c_a|^2|\langle q_a|\hat V|q_a\rangle|^2$, so $\|\tilde\psi_\Sigma[\phi]\|^2 = w_1 + w_2$ and branch probabilities are $p_a = w_a/(w_1 + w_2)$. Since $\operatorname{Var}_{\psi_\Sigma}(\hat A) = (\lambda_1 - \lambda_2)^2 p_1 p_2 \le (\lambda_1 - \lambda_2)^2\sqrt{p_1 p_2}$ and $(w_1 + w_2)\sqrt{p_1 p_2} = \sqrt{w_1 w_2}$,
$$
\mathbb{E}_{\mathbb{P}_\Sigma}\!\left[\operatorname{Var}_{\psi_\Sigma}(\hat A)\right]
\le (\lambda_1 - \lambda_2)^2\,\mathbb{E}_{\mathbb{Q}}\!\left[\sqrt{w_1[\phi]\,w_2[\phi]}\right]
= (\lambda_1 - \lambda_2)^2 |c_1||c_2|\,\mathbb{E}_{\mathbb{Q}}\!\left[e^{\sqrt{\gamma}\langle v, q_1 + q_2\rangle_\Omega - \gamma\langle q_1, B q_1\rangle_\Omega - \gamma\langle q_2, B q_2\rangle_\Omega}\right].
$$
Since $\mathbb{E}_{\mathbb{Q}}[e^{\sqrt{\gamma}\langle v, q_1+q_2\rangle_\Omega}] = \exp\big(\frac{\gamma}{2}\langle q_1 + q_2, B(q_1 + q_2)\rangle_\Omega\big)$, the exponent simplifies identically to $-\frac{\gamma}{2}\langle q_2 - q_1, B(q_2 - q_1)\rangle_\Omega = -\frac{1}{2}\Delta_{B,12}^2(\Omega)$, proving Eq. (2.10). Moreover, $\mathbb{E}_{\mathbb{P}_\Sigma}[p_a] = \mathbb{E}_{\mathbb{Q}}[w_a] = |c_a|^2$ identically. Under the real-collapse choice $S = -G$ ($B = G$), the cooked measure decomposes into the exact Gaussian mixture $d\mathbb{P}_\Sigma[z] = \sum_a |c_a|^2 d\mathbb{Q}_\Sigma^{(a)}[z]$ where $z \sim \mathcal{N}(2\sqrt{\gamma}G*_\Omega q_a, G)$ under $\mathbb{Q}_\Sigma^{(a)}$, yielding log-likelihood ratio $\ln(p_2/p_1) = \ln(|c_2|^2/|c_1|^2) - 2\Delta_{G,12}^2(\Omega) + 2\Delta_{G,12}(\Omega)Z$ ($Z \sim \mathcal{N}(0,1)$) on branch $a=1$, establishing exponential collapse with exact Born probabilities. $\square$

---

## 3. Theorem 2: Exact Collapse–Martingale Dichotomy for Linear Gaussian Unravelings

Theorem 1 establishes that **single-surface** Born-rule unravelings with exact foliation independence do exist. We now prove that for non-Markovian Lorentz-invariant GDC kernels, the family of single-surface Born-rule probability measures $\{\mathbb{P}_\Sigma\}_{\Sigma \succeq \Sigma_0}$ **cannot be patched into a single consistent probability space for stochastic trajectories** unless collapse is completely absent ($S \equiv G$, random unitary evolution).

Let $\mathcal{F}_{\Sigma} := \sigma(\{\phi(x) : x \in \Omega(\Sigma_0, \Sigma)\})$ denote the causal noise $\sigma$-algebra up to Cauchy surface $\Sigma$. For a family of Born-rule probability measures $\{d\mathbb{P}_\Sigma = \|\,|\tilde\psi_\Sigma[\phi]\rangle\,\|^2 d\mathbb{Q}\}_{\Sigma \in \mathcal{C}(\Sigma_0)}$ to define a **single consistent probability measure $\mathbb{P}$** on complete spacetime noise histories (Kolmogorov projective consistency), it is necessary and sufficient that for all Cauchy surfaces $\Sigma_0 \preceq \Sigma_1 \preceq \Sigma_2$ and all initial states $|\psi_0\rangle \in \mathcal{H}_S$,
$$
\mathbb{P}_{\Sigma_2}\big|_{\mathcal{F}_{\Sigma_1}} = \mathbb{P}_{\Sigma_1}
\quad\Longleftrightarrow\quad
\mathbb{E}_{\mathbb{Q}}\!\left[\|\hat V_{\Sigma_0}^{\Sigma_2}[\phi; S]|\psi_0\rangle\|^2 \,\middle|\, \mathcal{F}_{\Sigma_1}\right] = \|\hat V_{\Sigma_0}^{\Sigma_1}[\phi; S]|\psi_0\rangle\|^2 \qquad (\mathbb{Q}\text{-a.s.}).
\tag{3.1}
$$

### Theorem 2 (Failure of Kolmogorov/Martingale Consistency for All Non-Unitary Gaussian Unravelings)
Let $\hat V_{\Sigma_0}^{\Sigma}[\phi; S]$ be any linear Gaussian unraveling (2.3) of the GDC dynamics $\Phi_{\Sigma_0}^{\Sigma}$, with arbitrary (not necessarily Lorentz-invariant or translation-invariant) complex symmetric covariance kernel $S(x, y) = S(y, x)$ satisfying $\begin{pmatrix} G & S \\ S^* & G \end{pmatrix} \ge 0$. Write $B(x,y) := \frac{1}{2}(G(x-y) - \operatorname{Re}S(x,y)) \ge 0$ and $C(x,y) := \frac{1}{2}\operatorname{Im}S(x,y)$.
1. **Exact Necessary and Sufficient Condition:** The Born-rule probability measures $\{\mathbb{P}_\Sigma\}_{\Sigma \in \mathcal{C}(\Sigma_0)}$ satisfy projective (martingale) consistency (3.1) across all ordered pairs of Cauchy surfaces $\Sigma_0 \preceq \Sigma_1 \preceq \Sigma_2$ if and only if
   $$
   B(x, y) = 0 \quad \text{and} \quad C(x, y) = 0 \qquad \forall\, x \neq y \in J^+(\Sigma_0),
   \tag{3.2}
   $$
   i.e., $B$ and $C$ are supported strictly on the spacetime diagonal $\{x = y\}$.
2. **Trivialization for Non-Markovian GDC Kernels:** Suppose the GDC kernel spectrum satisfies $\operatorname{ess\,inf}_{q \in \mathbb{R}^{1,d}} \mathcal{G}(q) = 0$ (which holds for **every** non-Markovian kernel without an ultraviolet-divergent white-noise $\delta^{(1+d)}(x-y)$ component, including GDC's $\mathcal{G}(q^2) = \exp(-(q^2)^2/\beta^4)$ and Pearle's $\theta(-q^2)\exp(a^2 q^2)$). Then condition (3.2) forces
   $$
   B \equiv 0, \qquad C \equiv 0, \qquad S(x,y) \equiv G(x-y),
   \tag{3.3}
   $$
   so the **only** martingale-consistent Gaussian unraveling is the non-collapsing random unitary evolution $\hat U_{\Sigma_0}^{\Sigma}[\xi]$ ($v = \operatorname{Im}\phi \equiv 0$). More generally, if $\lambda_{\max} := \operatorname{ess\,inf}_{q}\mathcal{G}(q) > 0$, any martingale-consistent collapse component is purely Markovian white noise $B(x,y) = \lambda_0 \delta^{(1+d)}(x-y)$ with $0 \le \lambda_0 \le \lambda_{\max}$.
3. **Breakdown of Intermediate-Surface Density-Operator Reproduction:** Whenever $B(x, y) \not\equiv 0$ between $\Omega_1 = \Omega(\Sigma_0, \Sigma_1)$ and $\Delta\Omega = \Omega(\Sigma_1, \Sigma_2)$, weighting the intermediate normalized states $|\psi_{\Sigma_1}[\phi]\rangle$ with the later Born measure $\mathbb{P}_{\Sigma_2}$ fails to reproduce $\Phi_{\Sigma_0}^{\Sigma_1}(\rho_0)$—violating both off-diagonal coherences and diagonal Born-rule probabilities $\operatorname{Tr}(\hat P_a \rho(\Sigma_1))$.

### Proof of Theorem 2

**Step 1 (Explicit Conditional Expectation Across Two Regions):**
Pick any two distinct points $x_1 \neq x_2 \in J^+(\Sigma_0)$. In Minkowski spacetime $\mathbb{R}^{1,d}$, **every** pair of distinct points $x_1 \neq x_2$—whether timelike, null, or spacelike separated—can be strictly separated by a spacelike Cauchy hyperplane $\Sigma_1$ with $x_1 \in \operatorname{int} J^-(\Sigma_1)$ and $x_2 \in \operatorname{int} J^+(\Sigma_1)$ (for purely spacelike $x_2 - x_1 = (0, L, \mathbf{0})$ with $L > 0$, the boosted hyperplane $x^0 = -v x^1 + \frac{1}{2}v L$ with $0 < v < 1$ is spacelike and satisfies $x_1 \prec \Sigma_1 \prec x_2$). Choose small disjoint spacetime neighborhoods $R_1 \subset \Omega(\Sigma_0, \Sigma_1)$ around $x_1$ and $R_2 \subset \Omega(\Sigma_1, \Sigma_2)$ around $x_2$ such that $\Omega(\Sigma_0,\Sigma_1) = R_1$ and $\Omega(\Sigma_0,\Sigma_2) = R_1 \cup R_2$ (a bubble deformation of $\Sigma_0$).

In the commuting/thin-bubble test (with local eigenvalues $q_1, q_2 \in \mathbb{R}$ on $R_1, R_2$), let $u_j = \int_{R_j} u$, $v_j = \int_{R_j} v$, $A_{ij} = \mathbb{E}[u_i u_j]$, $B_{ij} = \mathbb{E}[v_i v_j]$, $C_{ij} = \mathbb{E}[u_i v_j]$. By Eq. (2.15), on an eigenstate $|q_1, q_2\rangle$:
$$
|\hat V_1|^2 = \exp(2 v_1 q_1 - 2 B_{11} q_1^2), \qquad
|\hat V_2|^2 = \exp\!\big(2(v_1 q_1 + v_2 q_2) - 2(B_{11} q_1^2 + 2 B_{12} q_1 q_2 + B_{22} q_2^2)\big).
$$
Let $w_1 := (u_1, v_1)^T$ with covariance $\Sigma_{11} = \begin{pmatrix} A_{11} & C_{11} \\ C_{11} & B_{11} \end{pmatrix}$ and cross-covariance $\Sigma_{v_2, w_1} := (C_{12}, B_{12})$. Conditioned on $w_1$, the Gaussian variable $v_2$ has conditional mean $\mu_{v_2|w_1} = \Sigma_{v_2, w_1}\Sigma_{11}^+ w_1$ and conditional variance $\sigma_{v_2|w_1}^2 = B_{22} - \Sigma_{v_2, w_1}\Sigma_{11}^+\Sigma_{v_2, w_1}^T$ (where $\Sigma_{11}^+$ denotes the Moore–Penrose pseudoinverse, covering singular boundary cases $A_{11}=0$ or $B_{11}=0$). Performing the exact conditional Gaussian integral over $v_2$ yields
$$
\mathbb{E}_{\mathbb{Q}}\!\left[|\hat V_2|^2 \,\middle|\, w_1\right]
= \exp\!\left(2 v_1 q_1 + 2 \mu_{v_2|w_1} q_2 - 2\Big(B_{11} q_1^2 + 2 B_{12} q_1 q_2 + \big(\Sigma_{v_2, w_1}\Sigma_{11}^+\Sigma_{v_2, w_1}^T\big) q_2^2\Big)\right).
\tag{3.4}
$$
For Eq. (3.4) to equal $|\hat V_1|^2 = \exp(2 v_1 q_1 - 2 B_{11} q_1^2)$ almost surely for all $(q_1, q_2)$:
- Matching the linear $q_2$-term forces $\mu_{v_2|w_1} = 0$ a.s., hence $\mathbb{E}[v_2 u_1] = C_{12} = 0$ and $\mathbb{E}[v_2 v_1] = B_{12} = 0$.
- Conversely, if $B(x,y) = 0$ and $C(x,y) = 0$ for all $x \neq y$, then $G - S = 2(B - i C)$ vanishes identically off the diagonal $\{x = y\}$. Consequently, the cross-counterterm between $\Omega_1$ and $\Delta\Omega$ in Eq. (2.3) vanishes identically, yielding the exact operator factorization $\hat V_{\Sigma_0}^{\Sigma_2}[\phi; S] = \hat V_{\Sigma_1}^{\Sigma_2}[\phi|_{\Delta\Omega}; S]\,\hat V_{\Sigma_0}^{\Sigma_1}[\phi|_{\Omega_1}; S]$. Moreover, the collapse field $v|_{\Delta\Omega}$ is independent of $\mathcal{F}_{\Sigma_1}$, and conditioned on any fixed realization of the real phase field $u|_{\Delta\Omega}$ (regardless of its correlation with $u|_{\Omega_1}$), the local Markovian collapse evolution with deterministic Hermitian Hamiltonian density $u(x)\hat Q(x)$ preserves the trace identically: $\mathbb{E}_{v|_{\Delta\Omega}}[\hat V_{\Sigma_1}^{\Sigma_2\dagger}\hat V_{\Sigma_1}^{\Sigma_2} \mid u|_{\Delta\Omega}, \mathcal{F}_{\Sigma_1}] = \hat{\mathbf{1}}$, which implies Eq. (3.1).
Since $x_1 \neq x_2$ were arbitrary distinct points in $J^+(\Sigma_0)$, we obtain Eq. (3.2).

**Step 2 (Bochner–Schwartz Spectral Trivialization):**
Because $B$ is a positive-definite tempered distribution supported on the diagonal $\{x = y\} \subset \mathbb{R}^{1,d}\times\mathbb{R}^{1,d}$, by Schwartz's structure theorem for distributions supported at a point, for any compactly supported smooth function $\chi \in C_c^\infty(\mathbb{R}^{1,d})$ normalized to $\int |\chi(x)|^2 d^{1+d}x = 1$, the localized plane-wave test functions $f_k(x) := \chi(x)e^{-i k\cdot x}$ satisfy
$$
\langle f_k, B f_k \rangle = \sum_{|\alpha| \le M} b_\alpha (i k)^\alpha =: P_\chi(k) \ge 0,
\tag{3.5}
$$
a **non-negative polynomial** in $k \in \mathbb{R}^{1,d}$. On the other hand, block positivity (2.1) implies $A + B = G$ with $A \ge 0, B \ge 0$, so $0 \le \langle f_k, B f_k \rangle \le \langle f_k, G f_k \rangle$ for all $k \in \mathbb{R}^{1,d}$:
$$
0 \le P_\chi(k) \le \int \frac{d^{1+d}q}{(2\pi)^{1+d}}\, |\hat\chi(q - k)|^2\,\mathcal{G}(q).
\tag{3.6}
$$
First, choosing any direction along which $\mathcal{G}(q) \to 0$ (or using $\operatorname{ess\,inf}_q \mathcal{G}(q) = 0$ with $\hat\chi$ concentrated near a sequence $q_n$ where $\mathcal{G}(q_n) \to 0$, and in particular for Lorentz-invariant $\mathcal{G}(q^2) \to 0$ as $|q^2| \to \infty$, taking $k \to \infty$ along all non-null rays where $\mathcal{G}(k^2) \to 0$):
- Every non-constant term of the polynomial $P_\chi(k)$ must vanish (since $\mathcal{G}$ is bounded or tempered, and along $k = \lambda e$ with $e^2 \neq 0$, the right-hand side of (3.6) tends to $0$ as $\lambda \to \infty$).
- The constant term $b_0 = \int c_0(x)|\chi(x)|^2 d^{1+d}x$ is bounded by $\operatorname{ess\,inf}_q \mathcal{G}(q) = 0$, forcing $P_\chi(k) \equiv 0$ for every $\chi \in C_c^\infty$.
Hence $B \equiv 0$. By Cauchy–Schwarz for the joint covariance matrix of $(u, v)$, $|C(f, g)|^2 \le A(f, f) B(g, g) = 0$, so $C \equiv 0$ as well, giving $S = G - 2B + 2i C \equiv G$.

*(Remark: Even if one demanded martingale consistency only across a **single** Lorentz frame's constant-time hyperplanes $x^0 = \text{const}$, Eq. (3.2) would still force $B(x^0 - y^0, \mathbf{x} - \mathbf{y}) = \delta(x^0 - y^0)b(\mathbf{x} - \mathbf{y})$, so $\hat B(\omega, \mathbf{k}) = \hat b(\mathbf{k})$ is independent of $\omega$; taking $\omega \to \infty$ at fixed $\mathbf{k}$ in $0 \le \hat b(\mathbf{k}) \le \mathcal{G}(\omega^2 - |\mathbf{k}|^2) \to 0$ still forces $\hat b(\mathbf{k}) \equiv 0$.)*

**Step 3 (Failure of Intermediate-Surface Averaging Under $\mathbb{P}_{\Sigma_2}$):**
Take $q_1 = q_2 = q \in \{+1, -1\}$ with asymmetric initial state $|\psi_0\rangle = c_+|+\rangle + c_-|-\rangle$ ($|c_+|^2 \neq |c_-|^2$) and $B_{12} \neq 0$, setting $r := 1 + B_{12}/B_{11} \neq 1$. By Eq. (3.4) (with $C=0$), the marginal density of $\mathbb{P}_{\Sigma_2}$ on $v_1$ is
$$
p_2(v_1) = \mathbb{Q}_1(v_1)\left(|c_+|^2 e^{2 r v_1 - 2 B_{11} r^2} + |c_-|^2 e^{-2 r v_1 - 2 B_{11} r^2}\right) \neq p_1(v_1) = \mathbb{Q}_1(v_1)\left(|c_+|^2 e^{2 v_1 - 2 B_{11}} + |c_-|^2 e^{-2 v_1 - 2 B_{11}}\right).
$$
When averaging the intermediate normalized state $|\psi_1(v_1)\rangle\langle\psi_1(v_1)|$ under $p_2(v_1)$, the denominator $M_1(v_1) = |c_+|^2 e^{2 v_1 - 2 B_{11}} + |c_-|^2 e^{-2 v_1 - 2 B_{11}}$ fails to cancel the numerator $p_2(v_1)/\mathbb{Q}_1(v_1)$, yielding both $\mathbb{E}_{\mathbb{P}_{\Sigma_2}}[|\langle +|\psi_1\rangle|^2] \neq |c_+|^2$ and $\mathbb{E}_{\mathbb{P}_{\Sigma_2}}[\langle +|\psi_1\rangle\langle\psi_1|-\rangle] \neq c_+ c_-^* e^{-2 G_{11}}$. $\square$

---

## 4. Theorem 3: Foliation Dependence of Fixed-Measure Girsanov-Shifted Nonlinear Collapse Equations

Can one evade Theorem 2 by keeping a **single, surface-independent** Gaussian probability measure $\mathbb{Q}$ on the driving noise $w(x)$ and absorbing the Born-rule measure change into a **norm-preserving nonlinear Tomonaga–Schwinger equation** via the Girsanov transformation (as done along a single fixed time axis in non-Markovian QSD [9] and Adler–Bassi [8])? We prove that this necessarily destroys condition **(iii)** (foliation independence for a fixed noise history).

### Theorem 3 (Tomonaga–Schwinger Non-Integrability of Fixed-Measure Nonlinear Collapse)
1. **Markovian Limit Obstruction ($O(\gamma^{3/2})$):** Consider the norm-preserving, Girsanov-shifted Stratonovich Tomonaga–Schwinger collapse equation with fixed Gaussian noise $w(x)$ (Ghirardi–Grassi–Pearle [13], Bassi–Ghirardi [10], Adler–Bassi [8]):
   $$
   \frac{\delta |\psi_\Sigma[w]\rangle}{\delta \Sigma(x)} = \left[\sqrt{\gamma}\,(\hat Q(x) - \langle\hat Q(x)\rangle_\Sigma)\big(w(x) + 2\sqrt{\gamma}\,\langle\hat Q(x)\rangle_\Sigma\big) - \gamma\,(\hat Q(x)^2 - \langle\hat Q(x)^2\rangle_\Sigma)\right]|\psi_\Sigma[w]\rangle,
   \tag{4.1}
   $$
   where $\langle \hat O \rangle_\Sigma := \langle\psi_\Sigma|\hat O|\psi_\Sigma\rangle$. For any two spacelike separated points $x, y \in \Sigma$ ($(x-y)^2 < 0$, where $[\hat Q(x), \hat Q(y)] = 0$), the Tomonaga–Schwinger integrability commutator is **strictly non-vanishing on entangled states**:
   $$
   \left[\frac{\delta}{\delta\Sigma(y)}, \frac{\delta}{\delta\Sigma(x)}\right]|\psi_\Sigma[w]\rangle
   = 4\gamma^{3/2}\,\operatorname{Cov}_{\psi_\Sigma}(\hat Q(x), \hat Q(y))\Big[w(y)\big(\hat Q(x) - \langle\hat Q(x)\rangle_\Sigma\big) - w(x)\big(\hat Q(y) - \langle\hat Q(y)\rangle_\Sigma\big)\Big]|\psi_\Sigma[w]\rangle + O(\gamma^2),
   \tag{4.2}
   $$
   where $\operatorname{Cov}_{\psi_\Sigma}(\hat Q(x), \hat Q(y)) := \langle\hat Q(x)\hat Q(y)\rangle_\Sigma - \langle\hat Q(x)\rangle_\Sigma\langle\hat Q(y)\rangle_\Sigma$.
2. **Non-Markovian GDC Obstruction ($O(\gamma)$):** In the non-Markovian fixed-measure Girsanov equation (Adler–Bassi [8] and Diósi–Gisin–Strunz [9] generalized to Cauchy surfaces), the shifted noise acquires the non-local causal-past drift $\tilde z_\Sigma(x) = w(x) + 2\sqrt{\gamma}\int_{\Omega(\Sigma_0,\Sigma)} d^{1+d}u\, G(x-u)\langle\hat Q(u)\rangle_\Sigma$. Varying $\Sigma$ across two spacelike points $x, y$ with $G(x-y) \neq 0$ breaks foliation independence **already at order $O(\gamma)$** (even at $w \equiv 0$) because crossing $x$ before $y$ adds $2\gamma G(y-x)\langle\hat Q(x)\rangle(\hat Q(y)-\langle\hat Q(y)\rangle)$ to the $y$-step while crossing $y$ before $x$ adds $2\gamma G(x-y)\langle\hat Q(y)\rangle(\hat Q(x)-\langle\hat Q(x)\rangle)$ to the $x$-step.

### Proof of Theorem 3

Decompose the right-hand side of Eq. (4.1) as $\frac{\delta|\psi_\Sigma\rangle}{\delta\Sigma(x)} = (\hat L_x + \hat G_x)|\psi_\Sigma\rangle$, where
$$
\hat L_x := \sqrt{\gamma}(\hat Q_x - \langle\hat Q_x\rangle)w_x - \gamma(\hat Q_x^2 - \langle\hat Q_x^2\rangle),
\qquad
\hat G_x := 2\gamma\langle\hat Q_x\rangle(\hat Q_x - \langle\hat Q_x\rangle).
$$
Notice that $\hat L_x|\psi_\Sigma\rangle$ is the exact derivative of the normalized solution $|\tilde\psi_\Sigma[w]\rangle/\|\tilde\psi_\Sigma[w]\|$ of the unshifted linear equation $\frac{\delta|\tilde\psi_\Sigma\rangle}{\delta\Sigma(x)} = (\sqrt{\gamma}\hat Q_x w_x - \gamma \hat Q_x^2)|\tilde\psi_\Sigma\rangle$, whose integrability commutator vanishes identically to all orders in $\gamma$ by Theorem 1 (because $[\hat Q_x, \hat Q_y] = 0$).

Now compute the change of $\langle\hat Q_x\rangle_\Sigma$ under $\frac{\delta}{\delta\Sigma(y)}$ for spacelike $(x-y)^2 < 0$. Because $\hat L_y$ and $\hat G_y$ are **Hermitian** (in sharp contrast to Diósi's anti-Hermitian nonlinear Tomonaga–Schwinger generator $-i\hat{\mathcal{H}}(y, \langle\hat Q_y\rangle)$ [4], where $\frac{\delta\langle\hat Q_x\rangle}{\delta\Sigma(y)} = -i\langle[\hat{\mathcal{H}}_y, \hat Q_x]\rangle = 0$), the variation enters via an **anticommutator**:
$$
\frac{\delta \langle\hat Q_x\rangle}{\delta\Sigma(y)}\Big|_{\hat L_y} = \langle\{\hat L_y, \hat Q_x\}\rangle = 2\sqrt{\gamma}\,w_y\,\operatorname{Cov}(\hat Q_x, \hat Q_y) + O(\gamma),
\qquad
\frac{\delta \langle\hat Q_x\rangle}{\delta\Sigma(y)}\Big|_{\hat G_y} = \langle\{\hat G_y, \hat Q_x\}\rangle = 4\gamma\,\langle\hat Q_y\rangle\,\operatorname{Cov}(\hat Q_x, \hat Q_y).
$$
Since $[\hat Q_x, \hat Q_y] = 0$, the operators $\hat G_x$ and $\hat L_y$ commute at fixed $|\psi_\Sigma\rangle$. Expanding $\left[\frac{\delta}{\delta\Sigma(y)}, \frac{\delta}{\delta\Sigma(x)}\right]|\psi_\Sigma\rangle$ to order $\gamma^{3/2}$ leaves only the cross-variations between $\hat L$ and $\hat G$:
- From $\frac{\delta \hat G_x}{\delta\Sigma(y)}|_{w_y}$: $2\gamma(\hat Q_x - 2\langle\hat Q_x\rangle)\cdot\big(2\sqrt{\gamma}w_y\operatorname{Cov}(\hat Q_x, \hat Q_y)\big) = 4\gamma^{3/2} w_y\operatorname{Cov}(\hat Q_x,\hat Q_y)(\hat Q_x - 2\langle\hat Q_x\rangle)$.
- From $-\frac{\delta \hat L_y}{\delta\Sigma(x)}|_{\hat G_x}$: $-\big(-\sqrt{\gamma}w_y \cdot 4\gamma\langle\hat Q_x\rangle\operatorname{Cov}(\hat Q_x,\hat Q_y)\big) = +4\gamma^{3/2} w_y\operatorname{Cov}(\hat Q_x,\hat Q_y)\langle\hat Q_x\rangle$.
Summing these two terms gives $4\gamma^{3/2} w_y\operatorname{Cov}(\hat Q_x,\hat Q_y)(\hat Q_x - \langle\hat Q_x\rangle)$, and antisymmetrizing under $x \leftrightarrow y$ yields Eq. (4.2) exactly. On the Bell state $|\Phi^+\rangle = \frac{1}{\sqrt{2}}(|00\rangle + |11\rangle)$ with $\hat Q_x = \sigma_z^{(1)}$, $\hat Q_y = \sigma_z^{(2)}$, $\operatorname{Cov} = 1$ and Eq. (4.2) evaluates to $4\gamma^{3/2}(w_y - w_x)\frac{|00\rangle - |11\rangle}{\sqrt{2}} \neq 0$.

For part 2 (non-Markovian $G(x-y) \neq 0$), along Path 1 ($x$ crossed before $y$) the deterministic $O(\gamma)$ drift vector field on a step across $x$ then $y$ is $2\gamma G_{xx}\langle\hat Q_x\rangle(\hat Q_x - \langle\hat Q_x\rangle)$ followed by $2\gamma(G_{yy}\langle\hat Q_y\rangle + G_{xy}\langle\hat Q_x\rangle)(\hat Q_y - \langle\hat Q_y\rangle)$, whereas along Path 2 ($y$ before $x$) the $G_{xy}$ term acts on $\hat Q_x - \langle\hat Q_x\rangle$ instead of $\hat Q_y - \langle\hat Q_y\rangle$. For any generic state with linearly independent $(\hat Q_x - \langle\hat Q_x\rangle)|\psi\rangle$ and $(\hat Q_y - \langle\hat Q_y\rangle)|\psi\rangle$, the two final states differ already at $O(\gamma)$ even when $w \equiv 0$. $\square$

---

## 5. Theorem 4: Model-Independent No-Go Bounds for All Adapted Martingale-Consistent Kraus Unravelings

We now drop **all** assumptions of Gaussianity, diffusions, or Markovianity and consider the most general possible causally adapted linear Kraus unraveling $\{K_\Sigma[\omega]\}_{\Sigma \in \mathcal{C}(\Sigma_0)}$ (allowing arbitrary non-Gaussian noise, Poisson jumps, discrete flashes, and full causal history dependence) on the scalar-field Hilbert space $\mathcal{H}_S$:
- A state-independent raw probability space $(\mathcal{Z}, \mathcal{F}, \mathbb{Q})$ with a causal filtration $\{\mathcal{F}_\Sigma\}_{\Sigma \in \mathcal{C}(\Sigma_0)}$ ($\Sigma_1 \preceq \Sigma_2 \implies \mathcal{F}_{\Sigma_1} \subseteq \mathcal{F}_{\Sigma_2}$).
- For every $\Sigma \in \mathcal{C}(\Sigma_0)$, an $\mathcal{F}_\Sigma$-measurable family of bounded linear Kraus operators $K_\Sigma[\omega] : \mathcal{H}_S \to \mathcal{H}_S$ (independent of $|\psi_0\rangle$, as required by Born-rule probability linearity and Gisin's no-signaling theorem; see Refs. [2, 8, 12]), defining normalized pure states $|\psi_\Sigma[\omega]\rangle = K_\Sigma[\omega]|\psi_0\rangle / \|K_\Sigma[\omega]|\psi_0\rangle\|$ and Born-rule weights $d\mathbb{P}_\Sigma[\omega] = \|K_\Sigma[\omega]|\psi_0\rangle\|^2 d\mathbb{Q}[\omega]$, reproducing $\mathbb{E}_{\mathbb{Q}}[K_\Sigma[\omega]\rho_0 K_\Sigma[\omega]^\dagger] = \Phi_{\Sigma_0}^{\Sigma}(\rho_0)$ for all $\rho_0$.
- **Projective (Kolmogorov) consistency across Cauchy surfaces** for all initial states $|\psi_0\rangle \in \mathcal{H}_S$: by the polarization identity, $\mathbb{E}_{\mathbb{Q}}[\|K_{\Sigma_2}[\omega]|\psi_0\rangle\|^2 \mid \mathcal{F}_{\Sigma_1}] = \|K_{\Sigma_1}[\omega]|\psi_0\rangle\|^2$ for all $|\psi_0\rangle$ is equivalent to the **operator-martingale condition**
  $$
  \mathbb{E}_{\mathbb{Q}}\!\left[K_{\Sigma_2}[\omega]^\dagger K_{\Sigma_2}[\omega] \,\middle|\, \mathcal{F}_{\Sigma_1}\right] = K_{\Sigma_1}[\omega]^\dagger K_{\Sigma_1}[\omega] \qquad (\mathbb{Q}\text{-a.s.}, \;\; \forall\, \Sigma_0 \preceq \Sigma_1 \preceq \Sigma_2).
  \tag{5.1}
  $$

### Theorem 4 (Model-Independent Obstruction for Arbitrary Adapted Martingale-Consistent Kraus Unravelings)
Let $\Phi_{\Sigma_0}^{\Sigma}$ be the GDC dynamics (1.4) with microcausal local Hermitian operator $\hat Q(x)$ and non-Markovian Lorentz-invariant kernel $G(x-y)$.

1. **(Universal Operator-Martingale Data-Processing Inequality):** For **every** adapted martingale-consistent Kraus unraveling $\{K_\Sigma[\omega]\}$ (including rank-deficient, projective, or singular Kraus operators), all $\Sigma_0 \preceq \Sigma_1 \preceq \Sigma_2$, and any two initial density operators $\rho_0^{(1)}, \rho_0^{(2)}$,
   $$
   \left\|\Phi_{\Sigma_0}^{\Sigma_2}(\rho_0^{(1)}) - \Phi_{\Sigma_0}^{\Sigma_2}(\rho_0^{(2)})\right\|_1
   \;\le\;
   \mathbb{E}_{\mathbb{Q}}\!\left[\left\|K_{\Sigma_1}[\omega]\,(\rho_0^{(1)} - \rho_0^{(2)})\,K_{\Sigma_1}[\omega]^\dagger\right\|_1\right],
   \tag{5.2}
   $$
   where $\|\cdot\|_1$ denotes the trace norm.

2. **(Spacelike Bubble Non-Positivity and Unitarity-Forcing Theorem):** Consider bubble Cauchy surfaces $\Sigma_0 \preceq \Sigma_A \preceq \Sigma_f$ with $\Omega(\Sigma_0, \Sigma_A) = R_1$ and $\Omega(\Sigma_0, \Sigma_f) = R_1 \cup R_2$, where $R_1, R_2$ are bounded, strictly spacelike-separated regions ($R_1 \perp R_2$).
   - **(a) Failure of P-Divisibility:** Whenever $G(x-y) \not\equiv 0$ on $R_1 \times R_2$, the formal intermediate propagator $\mathcal{E}_{f|A} := \Phi_{\Sigma_0}^{\Sigma_f} \circ (\Phi_{\Sigma_0}^{\Sigma_A})^{-1}$ is **not even positive** (hence no Markovian or state-autonomous unraveling can exist), even for non-commuting $\hat H_0 \neq 0$ at leading order $O(\gamma)$ on product/split states of $\mathcal{A}(R_1) \vee \mathcal{A}(R_2)$ [14].
   - **(b) Unitarity-Forcing Collapse Bound:** In the local thin-bubble / quasi-static regime on $R_1 \perp R_2$ with smeared covariances $G_{ij} := \iint_{R_i \times R_j} G(x-y)\,d^{1+d}x\,d^{1+d}y$ and correlation ratio $\rho_{12} := G_{12}/\sqrt{G_{11}G_{22}}$, testing an anti-correlated (if $G_{12} > 0$) or correlated (if $G_{12} < 0$) Bell superposition of local branch eigenstates with eigenvalue separation $\delta = q_+ - q_-$ yields, for **every** adapted martingale-consistent Kraus unraveling,
     $$
     \mathbb{E}_{\mathbb{Q}}\!\left[\big(\|K_{\Sigma_A}|q_+\rangle\| - \|K_{\Sigma_A}|q_-\rangle\|\big)^2\right]
     \;\le\;
     2\left(1 - \exp\!\left(-\frac{\gamma\delta^2}{2}\big(G_{11} + G_{22} - 2|G_{12}|\big)\right)\right).
     \tag{5.3}
     $$
     When $G_{11} = G_{22}$ and $|\rho_{12}| \to 1$ at fixed local decoherence $\Lambda_1 := \frac{\gamma\delta^2}{2}G_{11} \gg 1$—which holds both for every continuous kernel with $G(0) > 0$ and for GDC's logarithmically light-cone-singular $(1+1)$D kernel $G(u) = \frac{\beta^2}{2}G_{0,3}^{2,0}(\frac{\beta^4 u^2}{256}\mid 0, 0, \frac{1}{2}) = \frac{\beta^2}{2\sqrt{\pi}}(-2\ln(\beta^2|u|) + 6\ln 2 - 3\gamma_E) + O(u^2\ln|u|)$ as $u = x^2 - t^2 \to 0$—the right-hand side $2(1 - e^{-2\Lambda_1(1-|\rho_{12}|)}) \to 0$, forcing $\|K_{\Sigma_A}|q_+\rangle\| = \|K_{\Sigma_A}|q_-\rangle\|$ (zero collapse) even though $\Phi_{\Sigma_0}^{\Sigma_A}$ has decohered the branches by $e^{-\Lambda_1} \ll 1$.

3. **(Universal Lorentz-Invariant Light-Cone Recoherence Lemma — Even on Flat Constant-Time Hyperplanes):** Let $\mathcal{G}(q^2) \ge 0$ be **any** non-zero, Lorentz-invariant noise spectrum satisfying $\int_{-\infty}^{\infty} \mathcal{G}(u)\,du < \infty$ with tail decay $|u|^{-1-\epsilon}$ as $u \to -\infty$ (in any spacetime dimension $1+d$, including GDC's $\exp(-(q^2)^2/\beta^4)$ and Pearle's $\theta(-q^2)\exp(a^2 q^2)$). Then the single-wavenumber decoherence functional on flat constant-time hyperplanes $[0, T]$,
   $$
   s_{k_0}(T) := \int_{-\infty}^{\infty} \frac{d\omega}{2\pi}\,\mathcal{G}(\omega^2 - k_0^2)\,\frac{4\sin^2(\omega T / 2)}{\omega^2},
   \tag{5.4}
   $$
   satisfies universal strong recoherence between $T_1 = \pi/k_0$ and $T_2 = 2\pi/k_0$:
   $$
   s_{k_0}\!\left(\frac{\pi}{k_0}\right) \sim \frac{2}{\pi k_0^3}\int_{-\infty}^{\infty} \mathcal{G}(u)\,du,
   \qquad
   \frac{s_{k_0}(2\pi/k_0)}{s_{k_0}(\pi/k_0)} \longrightarrow 0 \quad (k_0 \to \infty),
   \tag{5.5}
   $$
   with exact $O(k_0^{-4})$ scaling $\frac{\pi^2}{4 k_0^4}\frac{\int u^2 \mathcal{G}(u)\,du}{\int \mathcal{G}(u)\,du}$ whenever $\int u^2 \mathcal{G}(u)\,du < \infty$ (specifically $\frac{\pi^2}{8}\beta^4 k_0^{-4}$ for GDC and $\frac{\pi^2}{2}a^{-4}k_0^{-4}$ for Pearle). In a heavy massive scalar field ($m \gg k_0 \gg \beta$), the free kinetic frequency $\Delta\omega = \sqrt{m^2+k_0^2} - m \approx k_0^2/(2m) \ll k_0$ leaves a spatially modulated superposition quasi-static over $[0, 2\pi/k_0]$. By Eq. (5.2), for any amplitude giving strong decoherence $\Lambda(T_1) \gg 1$ and recoherence $\Lambda(T_2) \ll 1$, **every** martingale-consistent adapted Kraus unraveling obeys
   $$
   \sqrt{\mathbb{E}_{\mathbb{P}_{T_1}}\!\left[\operatorname{Var}_{\psi_{T_1}}(\hat\Pi_+ - \hat\Pi_-)\right]}
   \;\ge\; \mathbb{E}_{\mathbb{P}_{T_1}}\!\left[2\sqrt{p_+ p_-}\right]
   \;\ge\; e^{-\Lambda(T_2)} \approx 1,
   \tag{5.6}
   $$
   ruling out permanent collapse at $T_1$ even within a single Lorentz frame.

### Proof of Theorem 4

**Proof of Part 1 (Operator-Martingale Data-Processing Bound without Invertibility):**
Fix $\Sigma_0 \preceq \Sigma_1 \preceq \Sigma_2$. For any vector $|v\rangle \in \ker(K_{\Sigma_1}[\omega])$, the martingale identity (5.1) gives $\mathbb{E}_{\mathbb{Q}}[\|K_{\Sigma_2}[\omega]|v\rangle\|^2 \mid \mathcal{F}_{\Sigma_1}] = \|K_{\Sigma_1}[\omega]|v\rangle\|^2 = 0$, hence $K_{\Sigma_2}[\omega]|v\rangle = 0$ $\mathbb{Q}$-a.s. Thus $\ker(K_{\Sigma_1}[\omega]) \subseteq \ker(K_{\Sigma_2}[\omega])$ $\mathbb{Q}$-a.s. Letting $K_{\Sigma_1}^+$ be the Moore–Penrose pseudoinverse of $K_{\Sigma_1}$ (on finite-dimensional or closed-range approximations; on general separable $\mathcal{H}_S$ one defines the conditional operator $L[\omega]$ on $\operatorname{Ran}(K_{\Sigma_1})$ by $L[\omega](K_{\Sigma_1}[\omega]|v\rangle) := K_{\Sigma_2}[\omega]|v\rangle$ and $0$ on $\operatorname{Ran}(K_{\Sigma_1})^\perp$, which is well-defined and extends continuously to $\overline{\operatorname{Ran}(K_{\Sigma_1})}$ with conditional square expectation bounded by $\hat{\mathbf{1}}$ via Eq. (5.1)), we obtain the exact factorization
$$
K_{\Sigma_2}[\omega] = L_{\Sigma_2|\Sigma_1}[\omega]\,K_{\Sigma_1}[\omega],
\qquad
\mathbb{E}_{\mathbb{Q}}\!\left[L_{\Sigma_2|\Sigma_1}[\omega]^\dagger L_{\Sigma_2|\Sigma_1}[\omega] \,\middle|\, \mathcal{F}_{\Sigma_1}\right] = Q_{\Sigma_1}[\omega] \le \hat{\mathbf{1}},
\tag{5.7}
$$
where $Q_{\Sigma_1}$ is the orthogonal projector onto $\overline{\operatorname{Ran}(K_{\Sigma_1})}$. For each $\omega_1 \in \mathcal{F}_{\Sigma_1}$, the conditional superoperator $\mathcal{E}_{\Sigma_2|\Sigma_1}[\omega_1](\sigma) := \mathbb{E}_{\mathbb{Q}}[L_{\Sigma_2|\Sigma_1}[\omega]\,\sigma\,L_{\Sigma_2|\Sigma_1}[\omega]^\dagger \mid \mathcal{F}_{\Sigma_1}]$ is completely positive and trace-non-increasing ($\operatorname{Tr}\mathcal{E}(\sigma) = \operatorname{Tr}(Q_{\Sigma_1}\sigma) \le \operatorname{Tr}\sigma$ for $\sigma \ge 0$). Every positive trace-non-increasing map is a trace-norm contraction on Hermitian trace-class operators (splitting $X = X_+ - X_-$ into positive and negative parts gives $\|\mathcal{E}(X)\|_1 \le \operatorname{Tr}\mathcal{E}(X_+) + \operatorname{Tr}\mathcal{E}(X_-) \le \operatorname{Tr}X_+ + \operatorname{Tr}X_- = \|X\|_1$). Since
$$
\Phi_{\Sigma_0}^{\Sigma_2}(X) = \mathbb{E}_{\mathbb{Q}}\!\left[\mathcal{E}_{\Sigma_2|\Sigma_1}[\omega_1]\!\left(K_{\Sigma_1}[\omega_1]\,X\,K_{\Sigma_1}[\omega_1]^\dagger\right)\right],
$$
applying convexity of $\|\cdot\|_1$ and trace-norm contractivity of $\mathcal{E}_{\Sigma_2|\Sigma_1}[\omega_1]$ to $X = \rho_0^{(1)} - \rho_0^{(2)}$ immediately yields Eq. (5.2).

**Proof of Part 2(a) (Spacelike Bubble Non-Positivity):**
Expanding Eq. (1.4) on $\Omega(\Sigma_0,\Sigma_A) = R_1$ and $\Omega(\Sigma_0,\Sigma_f) = R_1 \cup R_2$ ($R_1 \perp R_2$, where $[\mathcal{Q}(x), \mathcal{Q}(y)] = 0$ for $x \in R_1, y \in R_2$) gives $\mathcal{E}_{f|A} = \Phi_{R_1 \cup R_2}\circ\Phi_{R_1}^{-1} = \mathrm{id} + \gamma\mathcal{L}_{f|A} + O(\gamma^2)$, with
$$
\mathcal{L}_{f|A}(\rho) = -\frac{1}{2}\iint_{R_2^2} G(y-y')\,\mathcal{T}[\mathcal{Q}(y)\mathcal{Q}(y')](\rho) - \int_{R_1}\!d^{1+d}x\int_{R_2}\!d^{1+d}y\,G(x-y)\,[\hat Q(x), [\hat Q(y), \rho]].
$$
For any orthogonal pair of states $|\psi\rangle \perp |\chi\rangle$, $\langle\chi|(-[X, [Y, |\psi\rangle\langle\psi|]])|\chi\rangle = 2\operatorname{Re}(\langle\chi|X|\psi\rangle\langle\psi|Y|\chi\rangle)$, so setting $a_1(x) := \langle\chi|\hat Q(x)|\psi\rangle$ ($x \in R_1$) and $a_2(y) := \langle\chi|\hat Q(y)|\psi\rangle$ ($y \in R_2$) yields
$$
\langle\chi|\mathcal{L}_{f|A}(|\psi\rangle\langle\psi|)|\chi\rangle = \langle a_2, G_{22} a_2\rangle + 2\operatorname{Re}\langle a_1, G_{12} a_2\rangle.
\tag{5.8}
$$
For the free massive Klein–Gordon field, the split property [14] guarantees product states across $\mathcal{A}(R_1) \vee \mathcal{A}(R_2)$ for strictly spacelike-separated bounded regions $R_1 \perp R_2$: taking $|\psi\rangle = |u_1\rangle\otimes|u_2\rangle$ and $|\chi\rangle = c_1|v_1\rangle\otimes|u_2\rangle + c_2|u_1\rangle\otimes|v_2\rangle$ ($v_1 \perp u_1$, $v_2 \perp u_2$) makes $a_1 = c_1^* q_1$ and $a_2 = c_2^* q_2$ independently scalable. Choosing $|c_2| = \epsilon \ll 1$, $|c_1| = \sqrt{1 - \epsilon^2}$, and aligning the phase of $c_1^* c_2$ opposite to $\langle q_1, G_{12} q_2\rangle \neq 0$ gives $\langle\chi|\mathcal{L}_{f|A}(|\psi\rangle\langle\psi|)|\chi\rangle = \epsilon^2\langle q_2, G_{22} q_2\rangle - 2\epsilon\sqrt{1-\epsilon^2}|\langle q_1, G_{12} q_2\rangle| < 0$ for all sufficiently small $\epsilon > 0$, proving $\mathcal{E}_{f|A}$ is not even positive. (In the exact non-perturbative commuting 2-qubit model, $\mathcal{E}_{f|A}(|++\rangle\langle++|) = \frac{1}{4}M_{f|A}$ with $M_{f|A} = \begin{pmatrix} 1 & a & 1 & a r^{-1} \\ a & 1 & a r & 1 \\ 1 & a r & 1 & a \\ a r^{-1} & 1 & a & 1 \end{pmatrix}$, $a = e^{-2 G_{22}}$, $r = e^{4 G_{12}}$: for $u = (1,0,-1,0)^T$, $u^T M_{f|A} u = 0$ while $(M_{f|A} u)_2 = a(1-r) \neq 0$, proving a strictly negative eigenvalue for every $G_{12} \neq 0$.)

**Proof of Part 2(b) (Unitarity-Forcing Collapse Bound):**
Suppose $G_{12} > 0$ (if $G_{12} < 0$, replace $|q_+, q_-\rangle, |q_-, q_+\rangle$ by $|q_+, q_+\rangle, |q_-, q_-\rangle$). Take the two orthogonal Bell states $|\Psi^\pm\rangle = \frac{1}{\sqrt{2}}(|q_+, q_-\rangle \pm |q_-, q_+\rangle)$ on $\Sigma_0$, so $\rho_0^{(1)} - \rho_0^{(2)} = |q_+, q_-\rangle\langle q_-, q_+| + |q_-, q_+\rangle\langle q_+, q_-|$.
- On $\Sigma_f$, $\Phi_{\Sigma_0}^{\Sigma_f}(\rho_0^{(1)} - \rho_0^{(2)}) = \exp\big(-\frac{\gamma\delta^2}{2}(G_{11} + G_{22} - 2|G_{12}|)\big)(|q_+, q_-\rangle\langle q_-, q_+| + \text{h.c.})$, whose trace norm is $2\exp\big(-\frac{\gamma\delta^2}{2}(G_{11} + G_{22} - 2|G_{12}|)\big)$.
- On $\Sigma_A$, since $\Phi_{\Sigma_0}^{\Sigma_A} = \Phi_{R_1} \otimes \mathrm{id}_{R_2}$, by the Choi–Kraus range characterization every Kraus operator satisfies $K_{\Sigma_A}[\omega] = K_{R_1}[\omega] \otimes \hat{\mathbf{1}}_{R_2}$ $\mathbb{Q}$-a.s., so $\|K_{\Sigma_A}|q_\pm, q_\mp\rangle\| = \|K_{R_1}|q_\pm\rangle\|$. By the triangle inequality for the trace norm,
  $$
  \left\|K_{\Sigma_A}(\rho_0^{(1)} - \rho_0^{(2)})K_{\Sigma_A}^\dagger\right\|_1
  = \left\|| \phi_+ \rangle\langle \phi_- | + |\phi_-\rangle\langle\phi_+|\right\|_1
  \le 2\,\|K_{R_1}|q_+\rangle\|\,\|K_{R_1}|q_-\rangle\|.
  $$
- Substituting into Eq. (5.2) and using $\mathbb{E}_{\mathbb{Q}}[\|K_{R_1}|q_\pm\rangle\|^2] = \operatorname{Tr}\Phi_{R_1}(|q_\pm\rangle\langle q_\pm|) = 1$ gives
  $$
  \mathbb{E}_{\mathbb{Q}}\!\left[\big(\|K_{R_1}|q_+\rangle\| - \|K_{R_1}|q_-\rangle\|\big)^2\right]
  = 2 - 2\,\mathbb{E}_{\mathbb{Q}}\!\left[\|K_{R_1}|q_+\rangle\|\,\|K_{R_1}|q_-\rangle\|\right]
  \le 2\left(1 - e^{-\frac{\gamma\delta^2}{2}(G_{11}+G_{22}-2|G_{12}|)}\right),
  $$
  which is Eq. (5.3). For GDC's $(1+1)$D Meijer-$G$ kernel in Ref. [1], the Mellin–Barnes residue at $s = 0$ of $\frac{1}{2}\frac{\Gamma(s)^2}{\Gamma(\frac{1}{2}-s)}(\frac{\beta^4 u^2}{256})^{-s}$ gives the exact small-$u$ asymptotics $G(u) = \frac{\beta^2}{2\sqrt{\pi}}(-2\ln(\beta^2|u|) + 6\ln 2 - 3\gamma_E) + O(u^2\ln|u|)$; thus for two strictly spacelike-separated boxes of scale $\epsilon \to 0^+$, $G_{11} \sim C\ln(1/\epsilon^2) + c_1$ and $G_{12} \sim C\ln(1/\epsilon^2) + c_2$, yielding $\rho_{12}(\epsilon) = 1 - O(1/\ln(1/\epsilon)) \to 1$.

**Proof of Part 3 (Universal Light-Cone Recoherence Lemma):**
Since $\mathcal{G}(\omega^2 - k_0^2)$ is even in $\omega$, changing variables to $u = \omega^2 - k_0^2$ ($\omega = \sqrt{k_0^2 + u} > 0$, $d\omega = \frac{du}{2\sqrt{k_0^2+u}}$) transforms Eq. (5.4) into
$$
s_{k_0}(T) = \frac{2}{\pi}\int_{-k_0^2}^{\infty} du\,\mathcal{G}(u)\,\frac{\sin^2\!\left(\frac{1}{2}T\sqrt{k_0^2 + u}\right)}{(k_0^2 + u)^{3/2}}.
\tag{5.9}
$$
- At $T_1 = \pi/k_0$, $\frac{1}{2}T_1\sqrt{k_0^2 + u} = \frac{\pi}{2}\sqrt{1 + u/k_0^2} \to \frac{\pi}{2}$ pointwise as $k_0 \to \infty$, so $\sin^2(\cdot) \to 1$. Splitting at $u = -k_0^2/2$ and applying dominated convergence (using $|u|^{-1-\epsilon}$ decay as $u \to -\infty$ to bound the tail $\int_{-k_0^2}^{-k_0^2/2} \mathcal{G}(u)\frac{\sin^2(T_1\sqrt{k_0^2+u}/2)}{(k_0^2+u)^{3/2}}du \le \frac{T_1^2}{4}\int_{-k_0^2}^{-k_0^2/2}\frac{\mathcal{G}(u)}{\sqrt{k_0^2+u}}du = O(k_0^{-3-2\epsilon}) = o(k_0^{-3})$) gives $k_0^3 s_{k_0}(\pi/k_0) \to \frac{2}{\pi}\int_{-\infty}^\infty \mathcal{G}(u)\,du > 0$.
- At $T_2 = 2\pi/k_0$, $\frac{1}{2}T_2\sqrt{k_0^2 + u} = \pi\sqrt{1 + u/k_0^2} = \pi + \frac{\pi u}{2 k_0^2} + O(u^2/k_0^4)$, so $\sin^2(\cdot) = \frac{\pi^2 u^2}{4 k_0^4} + O(u^3/k_0^6) \to 0$ pointwise. By dominated convergence, $k_0^3 s_{k_0}(2\pi/k_0) \to 0$, and when $\int u^2 \mathcal{G}(u)\,du < \infty$, $k_0^7 s_{k_0}(2\pi/k_0) \to \frac{\pi}{2}\int_{-\infty}^\infty u^2\mathcal{G}(u)\,du$, yielding Eq. (5.5).
- Finally, applying Eq. (5.2) to $\rho_0^{(1)} = |x_+\rangle\langle x_+|$ and $\rho_0^{(2)} = |x_-\rangle\langle x_-|$ ($|x_\pm\rangle = \frac{1}{\sqrt{2}}(|q_+\rangle \pm |q_-\rangle)$) yields $2 e^{-\Lambda(T_2)} \le 2\,\mathbb{E}_{\mathbb{Q}}[\|K_{T_1}|q_+\rangle\|\,\|K_{T_1}|q_-\rangle\|]$. Writing the conditional branch probabilities $p_\pm(\omega) = \frac{\|K_{T_1}|q_\pm\rangle\|^2}{\|K_{T_1}|q_+\rangle\|^2 + \|K_{T_1}|q_-\rangle\|^2}$ and Born weight $d\mathbb{P}_{T_1}[\omega] = \frac{1}{2}(\|K_{T_1}|q_+\rangle\|^2 + \|K_{T_1}|q_-\rangle\|^2)\,d\mathbb{Q}[\omega]$, we have $\mathbb{E}_{\mathbb{P}_{T_1}}[2\sqrt{p_+ p_-}] = \mathbb{E}_{\mathbb{Q}}[\|K_{T_1}|q_+\rangle\|\,\|K_{T_1}|q_-\rangle\|] \ge e^{-\Lambda(T_2)}$. By Jensen's inequality, $\sqrt{\mathbb{E}_{\mathbb{P}_{T_1}}[4 p_+ p_-]} \ge \mathbb{E}_{\mathbb{P}_{T_1}}[2\sqrt{p_+ p_-}] \ge e^{-\Lambda(T_2)}$, establishing Eq. (5.6). $\square$

---

## 6. Theorem 5: Auxiliary-Space Dilations and Paley–Wiener Causal Factorization Obstruction

Finally, we connect our results to auxiliary-degree-of-freedom constructions such as Bedingham's mediating field [15], Diósi's retarded-observable detector scheme [7], Wiseman–Gambetta's entangled-detector analysis [6], and Piccione's unmodified flash-based CPQM model (before Dynamical Vacuum Subtraction) [3].

### Theorem 5 (Mixedness of Causal Dilations and Paley–Wiener Obstruction for GDC's Kernel)
1. **(Inevitability of Mixed Conditional States on $\mathcal{H}_S$ in Causal Auxiliary Dilations):** Suppose a non-Markovian kernel $G(x-y) = \int d^{1+d}r\, g(x-r) g(y-r)$ is realized as the autocorrelation of a real Lorentz-invariant causal smearing function $g$ supported strictly in the past light cone ($\operatorname{supp}(g) \subseteq J^-(0)$), via a coupling $\hat{\mathcal{H}}(x) = \sqrt{\lambda}\int d^{1+d}r\, g(x-r)\,\hat Q(x)\otimes\hat X(r)$ to auxiliary spacetime-localized detectors (CP-qubits in the PSL limit of Ref. [3]) that collapse only when $\Sigma$ sweeps past $r$. Then the joint matter–detector state is pure, foliation-independent, and Born-consistent, and reproduces the exact GDC reduced map $\Phi_{\Sigma_0}^{\Sigma}$ on $\mathcal{H}_S$; however, on any intermediate Cauchy surface $\Sigma$ where detectors $r \in J^+(\Sigma)$ have past lightcones intersecting $\Omega(\Sigma_0, \Sigma)$, matter is entangled with those uncollapsed future detectors, so the reduced conditional state of the scalar field alone on $\mathcal{H}_S$ is **strictly mixed** ($\operatorname{Tr}(\rho_S(\Sigma)^2) < 1$), in direct relativistic generalization of Wiseman and Gambetta [6].
2. **(Paley–Wiener Causal Factorization Obstruction for GDC's Kernel):** No non-zero square-integrable function $g$ supported in the past light cone $J^-(0)$ (nor in the future light cone $J^+(0)$) can satisfy $G(x-y) = \int d^{1+d}r\, g(x-r) g(y-r)$ for GDC's proposed kernel $\mathcal{G}(q^2) = \exp(-(q^2)^2/\beta^4)$ [1] or Pearle's tachyonic kernel $\mathcal{G}(q^2) = \theta(-q^2)\exp(a^2 q^2)$ [11].

### Proof of Theorem 5

Part 1 follows directly from the interaction Hamiltonian $\hat{\mathcal{H}}(x)$: for any detector at $r \in J^+(\Sigma)$ with $J^-(r) \cap \Omega(\Sigma_0,\Sigma) \neq \emptyset$, the unitary evolution $\hat U_{\Sigma_0}^{\Sigma}$ applies a non-trivial entangling interaction between $\hat Q$ on $\Omega(\Sigma_0, \Sigma)$ and $\hat X(r)$, while the Aharonov–Albert collapse rule only measures detectors in $J^-(\Sigma)$. Tracing out the unmeasured future detectors $r \in J^+(\Sigma)$ yields a mixed reduced density operator on $\mathcal{H}_S$ whenever the initial state is not an eigenstate of the integrated past coupling.

For Part 2, suppose $g \in L^2(\mathbb{R}^{1,d})$ satisfies $\operatorname{supp}(g) \subseteq J^-(0) = \{z : z^0 \le -|\mathbf{z}|\}$ and $|\hat g(\omega, \mathbf{k})|^2 = \mathcal{G}(\omega^2 - |\mathbf{k}|^2)$. For almost every fixed spatial wavevector $\mathbf{k} \in \mathbb{R}^d$, define the one-dimensional function $h_{\mathbf{k}}(t) := \int d^d\mathbf{x}\, e^{-i\mathbf{k}\cdot\mathbf{x}} g(t, \mathbf{x})$. Because $g(t, \mathbf{x}) = 0$ for all $t > 0$, $h_{\mathbf{k}} \in L^2(\mathbb{R})$ vanishes identically on $(0, +\infty)$, and its 1D Fourier transform satisfies $|\hat h_{\mathbf{k}}(\omega)| = \sqrt{\mathcal{G}(\omega^2 - |\mathbf{k}|^2)}$. By the Paley–Wiener–Szegő logarithmic integrability theorem (Paley and Wiener [16], Theorem XII), any non-zero $h_{\mathbf{k}} \in L^2((-\infty, 0])$ must satisfy
$$
\int_{-\infty}^{\infty} \frac{\left|\ln |\hat h_{\mathbf{k}}(\omega)|\right|}{1 + \omega^2}\,d\omega \;<\; \infty.
\tag{6.1}
$$
For GDC's kernel $\mathcal{G}(q^2) = \exp(-(q^2)^2/\beta^4)$, we have $|\ln|\hat h_{\mathbf{k}}(\omega)|| = \frac{(\omega^2 - |\mathbf{k}|^2)^2}{2\beta^4}$, so the integral (6.1) diverges cubically ($\int_0^W \frac{\omega^4}{1+\omega^2}\,d\omega = \frac{W^3}{3} - W + \arctan W \to +\infty$ as $W \to \infty$). For Pearle's kernel $\mathcal{G}(q^2) = \theta(-q^2)\exp(a^2 q^2)$, $|\hat h_{\mathbf{k}}(\omega)| = 0$ on the open interval $|\omega| > |\mathbf{k}|$, giving $\ln|\hat h_{\mathbf{k}}(\omega)| = -\infty$ on a set of positive measure and again violating (6.1). Thus no causal past-lightcone (or future-lightcone, by $t \mapsto -t$) factorization $G = g * \tilde g$ exists. $\square$

---

## 7. Independent Symbolic and Numerical Verification Summary

All five theorems and their lemmas are independently verified in the deterministic script `verify_all.py` (executed with `python3 -W error -B verify_all.py`, full verbatim output in `verification_output.txt`), with all 9 test suites passing with zero errors and zero warnings:

- **Suite 1 (Symbolic Algebra):** Exact `SymPy` proof of the LR cumulant + counterterm cancellation for arbitrary complex $S$, Hubbard–Stratonovich covariance equivalence, and exact $O(\gamma^{3/2})$ Tomonaga–Schwinger commutator (4.2) of the fixed-measure Girsanov-shifted collapse equation.
- **Suite 2 (Non-Commuting $(1+1)$D Causal-Diamond Lattice QFT):** Exact microcausality ($[\hat Q_1, \hat Q_2] = 0$) with non-commuting timelike evolution ($\|[\hat Q_3, \hat Q_1]\| = 1.1844$); exact foliation independence of $\hat V[z]$ and $|\psi[z]\rangle$ across Path 1 ($\Sigma_0 \to \Sigma_A \to \Sigma_{AB} \to \Sigma_f$) vs Path 2 ($\Sigma_0 \to \Sigma_B \to \Sigma_{AB} \to \Sigma_f$) to $1.1 \times 10^{-16}$ (cross-checked via direct Hubbard–Stratonovich Gauss–Hermite quadrature to $1.55 \times 10^{-15}$); exact reproduction of $\Phi_{\Sigma_0}^{\Sigma}(\rho_0)$ across all four Cauchy surfaces to $\le 1.3 \times 10^{-15}$ and across $S \in \{-G, 0, +\frac{1}{2}G, (0.2+0.4i)G, +G\}$ to $\le 1.5 \times 10^{-14}$.
- **Suite 3 (Genuine Collapse):** Exponential variance collapse obeying Eq. (2.10) with exact Born probabilities $|c_1|^2 = 0.30$ in the commuting limit, and $52.5\times$ variance reduction ($\mathbb{E}_{\mathbb{P}}[\operatorname{Var}(\hat Q_3)] = 0.0185$ vs unitary $0.9722$) in the non-commuting $\hat H_0 \neq 0$ causal diamond.
- **Suite 4 (Theorem 2):** Exact analytical vs numerical verification of Eq. (3.4) to $10^{-12}$, non-zero martingale defect $\|\mathbb{E}[M_2|\mathcal{F}_1]-M_1\|_{L^2}$ and wrong intermediate Born probabilities under $\mathbb{P}_2$ for all $S \neq G$ whenever $G_{12} \neq 0$, vanishing to $10^{-16}$ only when $S = +G$ or $G_{12} = 0$.
- **Suite 5 (Theorem 3):** Path 1 vs Path 2 integration comparing Diósi's anti-Hermitian nonlinear TS ($4.6 \times 10^{-18}$) and normalized cooked linear collapse ($6.7 \times 10^{-16}$) against fixed-measure Girsanov collapse (Markovian $O(\gamma^{3/2})$ mismatch matching Eq. (4.2), and non-Markovian $O(\gamma)$ mismatch of $1.38 \times 10^{-2}$ even at $w \equiv 0$).
- **Suite 6 (Theorem 4(a)–(b)):** Strictly negative eigenvalues of $\mathcal{E}_{f|A}(|++\rangle\langle++|)$ down to $G_{12} = 10^{-4}$ and negative $O(\gamma)$ quadratic form (5.8); verification of the Moore–Penrose operator-martingale bound (5.2) on singular rank-1/rank-3 Kraus operators; monotonic growth of GDC's $(1+1)$D spacelike correlation $\rho_{12} \in [0.353, 0.887]$ as box scale decreases from $0.5$ to $10^{-8}$.
- **Suite 7 (Theorem 4(c)):** Meijer-G small-$u$ asymptotics verified to $< 10^{-11}$ at $u = 10^{-5}$ and sign reversal $G(8) = -0.1451 < 0$; universal $O(k_0^{-4})$ recoherence ratio verified to 6 digits at $k_0 = 32$ ($1.176551 \times 10^{-6}$ vs asymptotic $1.176549 \times 10^{-6}$), enforcing $\mathbb{E}_{\mathbb{P}}[\operatorname{Var}(T_1)] \ge 0.999882$ when $\mathrm{coh}(T_1) = 1.93 \times 10^{-22}$; heavy Klein–Gordon ($m=5000, k_0=16$) recoherence ratio $1.88 \times 10^{-5}$.
- **Suite 8 (Theorem 5):** Causal auxiliary-qubit dilation yielding strictly mixed conditional matter purity $0.7427 < 1$ on $\Sigma_1$, and exact cubic divergence of the Paley–Wiener integral (6.1) for GDC's kernel.
- **Suite 9 (Normal-Ordering Non-Positivity):** Explicit squeezed-vacuum check $\langle r|\hat X^2|r\rangle = 0.1009 > 0$, $\langle r|:\!\hat X^2\!:|r\rangle = -0.3991 < 0$ at $r = 0.8$.

---

## Verified References

1. A. Gundhi, L. Diósi, and M. Carlesso, *Toward relativistic generalization of collapse models*, Phys. Rev. A **114**, 012203 (2026), DOI: `10.1103/g7xn-bwfs`, arXiv:2507.06954.
2. R. Muciño, E. Okon, D. Sudarsky, and M. Wiedemann, *Demystifying Relativistic Quantum Collapse*, arXiv:2608.26474 (2026).
3. N. Piccione, *A Flash-Based Relativistic Collapse Model for Quantum Fields*, arXiv:2610.10980 (2026).
4. L. Diósi, *Comment on "Relativistic covariance and nonlinear quantum mechanics: Tomonaga-Schwinger analysis"*, arXiv:2602.06845 (2026).
5. L. Diósi and L. Ferialdi, *General Non-Markovian Structure of Gaussian Master and Stochastic Schrödinger Equations*, Phys. Rev. Lett. **113**, 200403 (2014), DOI: `10.1103/PhysRevLett.113.200403`, arXiv:1408.1273.
6. H. M. Wiseman and J. M. Gambetta, *Pure-State Quantum Trajectories for General Non-Markovian Systems Do Not Exist*, Phys. Rev. Lett. **101**, 140401 (2008), DOI: `10.1103/PhysRevLett.101.140401`, arXiv:0806.3101.
7. L. Diósi, *Non-Markovian Continuous Quantum Measurement of Retarded Observables*, Phys. Rev. Lett. **100**, 080401 (2008), DOI: `10.1103/PhysRevLett.100.080401`; Erratum, Phys. Rev. Lett. **101**, 149902 (2008), DOI: `10.1103/PhysRevLett.101.149902`, arXiv:0710.5489.
8. S. L. Adler and A. Bassi, *Collapse models with non-white noises*, J. Phys. A: Math. Theor. **40**, 15083–15098 (2007), DOI: `10.1088/1751-8113/40/50/012`, arXiv:0708.3624.
9. L. Diósi, N. Gisin, and W. T. Strunz, *Non-Markovian quantum state diffusion*, Phys. Rev. A **58**, 1699–1712 (1998), DOI: `10.1103/PhysRevA.58.1699`, arXiv:quant-ph/9803062.
10. A. Bassi and G. C. Ghirardi, *Dynamical reduction models*, Phys. Rep. **379**, 257–426 (2003), DOI: `10.1016/S0370-1573(03)00103-0`, arXiv:quant-ph/0302164.
11. P. Pearle, *Relativistic collapse model with tachyonic features*, Phys. Rev. A **59**, 80–101 (1999), DOI: `10.1103/PhysRevA.59.80`; P. Pearle, *How Stands Collapse II*, in *Quantum Reality, Relativistic Causality, and Closing the Epistemic Circle* (Springer, 2009), pp. 257–292, DOI: `10.1007/978-1-4020-9107-0_14`.
12. L. Diósi, *Relativistic theory for continuous measurement of quantum fields*, Phys. Rev. A **42**, 5086–5092 (1990), DOI: `10.1103/PhysRevA.42.5086`; W. C. Myrvold, *Relativistic Markovian dynamical collapse theories must employ nonstandard degrees of freedom*, Phys. Rev. A **96**, 062116 (2017), DOI: `10.1103/PhysRevA.96.062116`.
13. G. C. Ghirardi, R. Grassi, and P. Pearle, *Relativistic dynamical reduction models: General framework and examples*, Found. Phys. **20**, 1271–1316 (1990), DOI: `10.1007/BF01883487`.
14. D. Buchholz, *Product states for local algebras*, Commun. Math. Phys. **36**, 287–304 (1974), DOI: `10.1007/BF01646201`.
15. D. J. Bedingham, *Relativistic State Reduction Dynamics*, Found. Phys. **41**, 686–704 (2011), DOI: `10.1007/s10701-010-9510-7`.
16. R. E. A. C. Paley and N. Wiener, *Fourier Transforms in the Complex Domain*, AMS Colloquium Publications Vol. 19 (American Mathematical Society, New York, 1934), Theorem XII.
