# Topological Correspondence Between Exact Liouvillian Dynamics and Effective Non-Hermitian Hamiltonians (PC-002240)

## 1. Problem Formulation and Summary of Results

### 1.1 Lattice Setup, Interpolating Liouvillian, and Twisted-Boundary Invariants

Let $\Lambda$ be a finite $d$-dimensional lattice of linear size $L$ (volume $|\Lambda| \sim L^d$) with local Hilbert space $\mathcal{H}_\Lambda = \bigotimes_{x\in\Lambda}\mathcal{H}_x$ (or fermionic Fock space $\mathcal{F}(\Lambda)$). We consider a Markovian open quantum system specified in units $\hbar = 1$ by a local Hermitian Hamiltonian $H = H^\dagger = \sum_X h_X$ and a family of local jump operators $\{J_a\}_{a\in\mathcal{A}}$ (each supported on a bounded-diameter subset of $\Lambda$ with uniformly bounded $\|J_a\|_\infty \le J_{\max}$ and uniformly bounded local coordination). Define the positive semidefinite dissipation operator and no-jump effective non-Hermitian Hamiltonian
$$
\Gamma := \sum_{a\in\mathcal{A}} J_a^\dagger J_a \ge 0, \qquad H_{\mathrm{eff}} := H - \frac{i}{2}\Gamma,
$$
and the interpolating one-parameter family of superoperators on $\mathcal{B}(\mathcal{H}_\Lambda)$ for $s \in [0, 1]$:
$$
\mathcal{L}_s(\rho) := \mathcal{L}_0(\rho) + s\,\mathcal{J}(\rho), \qquad \mathcal{L}_0(\rho) := -i\bigl(H_{\mathrm{eff}}\rho - \rho H_{\mathrm{eff}}^\dagger\bigr), \qquad \mathcal{J}(\rho) := \sum_{a\in\mathcal{A}} J_a \rho J_a^\dagger.
$$
At $s = 0$, $\mathcal{L}_0$ is the pure no-jump (postselected) generator; at $s = 1$, $\mathcal{L}_1$ is the physical trace-preserving Gorini–Kossakowski–Sudarshan–Lindblad (GKSL) generator. Under the Choi–Jamiołkowski vectorization $|\rho\rangle\!\rangle \in \mathcal{H}_K \otimes \mathcal{H}_B$ (equipped with the Hilbert–Schmidt inner product $\langle\!\langle A|B\rangle\!\rangle = \mathrm{Tr}(A^\dagger B)$ and Frobenius norm $\|A\|_2 = \sqrt{\mathrm{Tr}(A^\dagger A)}$; we also use the trace norm $\|A\|_1 = \mathrm{Tr}\sqrt{A^\dagger A}$ and spectral norm $\|A\|_\infty$),
$$
\mathcal{L}_0 \cong -i\,H_{\mathrm{eff}}\otimes I + i\,I\otimes H_{\mathrm{eff}}^*, \qquad \mathcal{J} \cong \sum_{a\in\mathcal{A}} J_a \otimes J_a^*.
$$

To define bulk twisted-boundary topological invariants on a $d$-torus $\mathbb{T}^d = [0, 2\pi)^d$ (taking $d=2$ for Chern numbers and $d=1$ for point-gap winding numbers), let $Q = \sum_{x\in\Lambda} q_x$ be a $U(1)$ charge with integer eigenvalues and place boundary cuts across the bonds connecting $x_\mu = L_\mu - 1$ to $x_\mu = 0$ ($\mu = 1, \dots, d$). Imposing boundary twist $\boldsymbol{\theta}_K \in \mathbb{T}^d$ on the Ket space and $\boldsymbol{\theta}_B \in \mathbb{T}^d$ on the Bra space replaces any operator acting on site $L_\mu$ across the cut by its Peierls-twisted counterpart ($c_{L_\mu} \mapsto e^{i\theta_\mu} c_0$, $c_{L_\mu}^\dagger \mapsto e^{-i\theta_\mu} c_0^\dagger$). For every $(\boldsymbol{\theta}_K, \boldsymbol{\theta}_B) \in \mathbb{T}^d \times \mathbb{T}^d$:
- $H(\boldsymbol{\theta})^\dagger = H(\boldsymbol{\theta})$ remains Hermitian and strictly $2\pi$-periodic in each $\theta_\mu$;
- every local jump operator $J_a(\boldsymbol{\theta})$ (even if charged, $[Q, J_a] = \Delta q_a J_a$ with $\Delta q_a \ne 0$) is smooth and strictly $2\pi$-periodic;
- $H_{\mathrm{eff}}(\boldsymbol{\theta}) = H(\boldsymbol{\theta}) - \frac{i}{2}\sum_a J_a(\boldsymbol{\theta})^\dagger J_a(\boldsymbol{\theta})$, and
$$
\mathcal{L}_s(\boldsymbol{\theta}_K, \boldsymbol{\theta}_B) := -i\,H_{\mathrm{eff}}(\boldsymbol{\theta}_K)\otimes I + i\,I\otimes H_{\mathrm{eff}}(\boldsymbol{\theta}_B)^* + s\sum_{a\in\mathcal{A}} J_a(\boldsymbol{\theta}_K)\otimes J_a(\boldsymbol{\theta}_B)^*.
$$
Setting $(\boldsymbol{\theta}_K, \boldsymbol{\theta}_B) = (\boldsymbol{\theta}, \mathbf{0})$ implements the **Ket-only boundary twist** (the half-twist entering the pseudo-spin Chern number of Yoshida et al., `arXiv:2005.12635`), avoiding the exact cancellation $C_{KK} + C_{BB} = 0$ that occurs at $s = 0$ when twisting both factors identically. For an isolated spectral sector $\Sigma_s(\boldsymbol{\theta}) \subset \sigma(\mathcal{L}_s(\boldsymbol{\theta}))$ enclosed by a simple positively oriented contour $\Gamma(s, \boldsymbol{\theta}) \subset \mathbb{C} \setminus \sigma(\mathcal{L}_s(\boldsymbol{\theta}))$, the non-Hermitian **Riesz spectral projector** is
$$
\mathcal{P}_s(\boldsymbol{\theta}) := \frac{1}{2\pi i}\oint_{\Gamma(s,\boldsymbol{\theta})} \bigl(z - \mathcal{L}_s(\boldsymbol{\theta})\bigr)^{-1}\,dz, \qquad \mathcal{P}_s(\boldsymbol{\theta})^2 = \mathcal{P}_s(\boldsymbol{\theta}),
$$
and its $2\mathrm{D}$ bulk Chern number is
$$
C(\mathcal{P}_s) := \frac{1}{2\pi i}\int_{\mathbb{T}^2} \mathrm{Tr}\!\left(\mathcal{P}_s(\boldsymbol{\theta})\bigl[\partial_{\theta_x}\mathcal{P}_s(\boldsymbol{\theta}),\,\partial_{\theta_y}\mathcal{P}_s(\boldsymbol{\theta})\bigr]\right) d\theta_x\,d\theta_y.
$$

### 1.2 Executive Summary of Main Results (`partial result`)

Theorems A1–A4 below provide **sufficient conditions** (not a complete necessary-and-sufficient classification for arbitrary many-body Liouvillians). In particular, Theorem A2 **assumes** (rather than proves) a uniform-in-$L$ gap $\Delta_0$ and uniformly bounded eigenvector condition number $K_0$, and applies only to sectors with $O(1)$ excitations ($N_K, N_B = O(1)$); the general extensive-filling many-body question remains open. In Part B, the loss/gain-driven skin-effect reversal between postselected ($s=0$) and Lindbladian ($s=1$) dynamics was already established in `arXiv:2507.07187`; Mechanism B4 extends that Lindbladian Hatano–Nelson phenomenon to continuous $s \in [0, 1]$ interpolation with on-site loss $\gamma_0$ and an exact critical threshold $s_c$.

| Result | Scope & Jump Structure | Main Rigorous Statement |
| :--- | :--- | :--- |
| **Lemma 1** | Arbitrary interacting $(H, J_a)$, arbitrary twists | $\|e^{t\mathcal{L}_s(\boldsymbol{\theta}_K,\boldsymbol{\theta}_B)}\|_{1\to 1} \le e^{-\frac{1-s}{2}(\gamma_K+\gamma_B)t} \le 1$; $\mathrm{Re}\,\sigma(\mathcal{L}_s) \le -\frac{1-s}{2}(\gamma_K+\gamma_B) \le 0$ for all $s \in [0,1]$. |
| **Lemma 2** | Arbitrary smooth non-Hermitian Riesz projector $\mathcal{P}_s(\boldsymbol{\theta})$ | $C(\mathcal{P}_s) = C(P_{\mathrm{orth}}) \in \mathbb{Z}$ and $\partial_s C(\mathcal{P}_s)=0$ along any gap-preserving homotopy, **even through internal exceptional points / Jordan blocks**; at $s=0$, $C(\mathcal{P}_0)=r_B C(P_{H_{\mathrm{eff}}})$. |
| **Prop. A0** | Strictly block-triangular / graded $\mathcal{J}$ (baseline) | $\sigma(\mathcal{L}_s)=\sigma(\mathcal{L}_0)$ identically; eigenvectors deform via Sylvester similarity; thermodynamic-limit caveat on multi-block spectral overlap. |
| **Theorem A1** | **Non-triangular**, arbitrary interacting $H$, strong symmetry $Q$ | Sufficient condition on coherence block $\mathcal{B}_{q, q_*}$ with dark/scalar-DFS sector $\mathcal{H}_{q_*}$ ($J_a|_{\mathcal{H}_{q_*}}=c_a I$): spectral gap and $C(\mathcal{P}_s)$ survive identically for all $s\in[0,1]$ and all $L$ (even at extensive $q \propto L^d$). |
| **Theorem A2** | **Non-triangular**, interacting, strong-$U(1)$ (+ optional loss), **$N_K, N_B = O(1)$** | On $O(1)$-excitation sectors $\mathcal{B}_{N_K,N_B}$, $\|\mathcal{J}|_{\mathcal{B}_{N_K,N_B}}\|_{2\to 2} \le \sqrt{\kappa_1\kappa_2 N_K N_B}$ is $L$-independent; **assuming** uniform-in-$L$ $\Delta_0$ and condition number $K_0$, $\frac{2K_0^2}{\Delta_0}\sqrt{\kappa_1\kappa_2 N_K N_B}<1$ ensures gap & Chern survival. |
| **Theorem A3** | **Non-triangular** simultaneous loss+gain, quadratic, extensive $L\to\infty$ | Sufficient condition via exact $2r\times 2r$ third-quantized Bloch generator $W_s(\mathbf{k})$ interpolating $h_{\mathrm{eff}}$ ($s=0$) to $\mathcal{H}^{\mathrm{eff}}$ ($s=1$); uniform-in-$L$ coherence-gap and strong-dissipation imbalance survival theorems. |
| **Theorem A4** | **Non-triangular**, interacting frustration-free dark manifold $\mathcal{D}$ | Sufficient pumping inequality $\Gamma_\perp - \tilde{\Gamma}_\perp \ge \Delta_1 Q_{\mathcal{D}}$ yields $\mathrm{Re}\,\sigma(\mathcal{L}_s^\perp)\le -\frac{1}{2}\min(\Delta_\Gamma,\Delta_1)$ uniformly in $(s,\boldsymbol{\theta},L)$ even with strong normal/Hermitian jumps inside $\mathcal{D}^\perp$. |
| **Mechanism B1** | **Non-triangular** 2D chiral loss + on-site gain (+ Hubbard $U$) | Exact bulk Chern reversal $C(\mathcal{P}_0)=+1 \to C(\mathcal{P}_1)=-1$ at closed-form critical $s_c = 1/\sqrt{3} \in (0,1)$ via simultaneous Dirac gap closures at $(0,\pi),(\pi,0)$; robust to Hubbard interaction $U$. |
| **Mechanism B2** | **Non-triangular** 2D QWZ + sublattice-imbalanced loss & gain | Line-gap type transmutation ($C_{\mathrm{im}}(0)=-1 \to C_{\mathrm{re}}(1)=0$) through an extended intermediate Liouvillian exceptional-ring phase $s \in [s_{c1}, s_{c2}] \approx [0.6983, 0.8330]$ (exact closed form). |
| **Mechanism B3** | **Non-triangular**, interacting 1D Quantum ASEP + Hubbard $V$ | $H_{\mathrm{eff}}^{\mathrm{PBC}}$ is exactly inversion-symmetric ($W(H_{\mathrm{eff}})=0$, zero skin effect at $s=0$), while $\mathcal{L}_1$ creates point-gap winding $|W|=1$, PBC–OBC spectral collapse, and many-body right-edge skin localization with Pauli-exclusion domain wall. |
| **Mechanism B4** | **Non-triangular** 1D extended Hatano–Nelson with on-site loss | Builds on the postselected ($s=0$) vs. Lindbladian ($s=1$) skin-effect reversal of `arXiv:2507.07187`, adding continuous $s \in [0, 1]$ interpolation with on-site loss $\gamma_0$ and exact point-gap closing $s_c=\sqrt{3/5}$ (reversal) and $s_c=1$ (suppression). |
| **Mechanism B5** | Tightness & extensive-volume failure | (i) Pure self-adjoint dephasing ($J_a=J_a^\dagger$) closes the gap to $\mathcal{D}\otimes\mathcal{D}^*$ right at $s=1$ via unital steady state $I-P_{\mathcal{D}}$; (ii) Extensive $O(\gamma L)$ spectral flow from $\mathrm{Re}\,\sigma(\mathcal{L}_0)\le -\gamma L$ to $0\in\sigma(\mathcal{L}_1)$ breaks naive small-$\gamma$ perturbation theory as $L\to\infty$. |

---

## 2. Universal Preliminary Lemmas

### Lemma 1 (Universal Trace-Norm Contractivity of Twisted Interpolating Liouvillians)

*Let $H(\boldsymbol{\theta}_K), H(\boldsymbol{\theta}_B)$ be Hermitian and $\{J_a(\boldsymbol{\theta}_K)\}, \{J_a(\boldsymbol{\theta}_B)\}$ be arbitrary bounded jump operators with $\Gamma(\boldsymbol{\theta}) := \sum_a J_a(\boldsymbol{\theta})^\dagger J_a(\boldsymbol{\theta}) \ge \gamma(\boldsymbol{\theta})\,I$ ($\gamma(\boldsymbol{\theta}) \ge 0$). Then for every $s \in [0, 1]$, every $(\boldsymbol{\theta}_K, \boldsymbol{\theta}_B) \in \mathbb{T}^d \times \mathbb{T}^d$, and every $t \ge 0$,*
$$
\bigl\|e^{t\mathcal{L}_s(\boldsymbol{\theta}_K,\boldsymbol{\theta}_B)}\bigr\|_{1\to 1} \le \exp\!\left(-\frac{1-s}{2}\bigl(\gamma(\boldsymbol{\theta}_K)+\gamma(\boldsymbol{\theta}_B)\bigr)t\right) \le 1.
$$
*Consequently, every eigenvalue $\lambda \in \sigma(\mathcal{L}_s(\boldsymbol{\theta}_K, \boldsymbol{\theta}_B))$ satisfies*
$$
\mathrm{Re}\,\lambda \le -\frac{1-s}{2}\bigl(\gamma(\boldsymbol{\theta}_K) + \gamma(\boldsymbol{\theta}_B)\bigr) \le 0,
$$
*and for all $\mathrm{Re}\,z > -\frac{1-s}{2}(\gamma(\boldsymbol{\theta}_K)+\gamma(\boldsymbol{\theta}_B))$, the trace-norm resolvent obeys the dimension-independent bound*
$$
\bigl\|\bigl(z - \mathcal{L}_s(\boldsymbol{\theta}_K,\boldsymbol{\theta}_B)\bigr)^{-1}\bigr\|_{1\to 1} \le \frac{1}{\mathrm{Re}\,z + \frac{1-s}{2}(\gamma(\boldsymbol{\theta}_K)+\gamma(\boldsymbol{\theta}_B))}.
$$

**Proof.** Although $\mathcal{L}_s(\boldsymbol{\theta}_K, \boldsymbol{\theta}_B)$ is neither Hermitian-preserving nor completely positive when $\boldsymbol{\theta}_K \ne \boldsymbol{\theta}_B$, for infinitesimal $dt > 0$ define
$$
A_0 := I - i\,dt\,H_{\mathrm{eff}}(\boldsymbol{\theta}_K), \quad B_0 := I - i\,dt\,H_{\mathrm{eff}}(\boldsymbol{\theta}_B), \quad A_a := \sqrt{s\,dt}\,J_a(\boldsymbol{\theta}_K), \quad B_a := \sqrt{s\,dt}\,J_a(\boldsymbol{\theta}_B),
$$
and the finite-step map $\Phi_{dt}(\rho) := \sum_{\alpha=0}^{|\mathcal{A}|} A_\alpha \rho B_\alpha^\dagger = \rho + dt\,\mathcal{L}_s(\boldsymbol{\theta}_K, \boldsymbol{\theta}_B)(\rho) + O(dt^2)$. Since $H(\boldsymbol{\theta}_K)^\dagger = H(\boldsymbol{\theta}_K)$,
$$
\sum_{\alpha=0}^{|\mathcal{A}|} A_\alpha^\dagger A_\alpha = I - dt\,\Gamma(\boldsymbol{\theta}_K) + s\,dt\,\Gamma(\boldsymbol{\theta}_K) + O(dt^2) = I - (1-s)\,dt\,\Gamma(\boldsymbol{\theta}_K) + O(dt^2) \le \bigl(1 - (1-s)\gamma(\boldsymbol{\theta}_K)\,dt + C\,dt^2\bigr)I,
$$
and analogously $\sum_\alpha B_\alpha^\dagger B_\alpha \le (1 - (1-s)\gamma(\boldsymbol{\theta}_B)\,dt + C\,dt^2)I$. Take any operator $\rho \in \mathcal{B}(\mathcal{H}_\Lambda)$ with singular value decomposition $\rho = \sum_k \sigma_k |u_k\rangle\langle v_k|$ ($\sigma_k > 0$, $\|u_k\|_2 = \|v_k\|_2 = 1$, $\|\rho\|_1 = \sum_k \sigma_k$). Because each rank-$1$ operator $(A_\alpha |u_k\rangle)(\langle v_k| B_\alpha^\dagger)$ has trace norm $\|A_\alpha |u_k\rangle\|_2 \|B_\alpha |v_k\rangle\|_2$, the triangle inequality in $\|\cdot\|_1$ and Cauchy–Schwarz over $\alpha$ yield
$$
\begin{aligned}
\|\Phi_{dt}(\rho)\|_1 &\le \sum_k \sigma_k \sum_{\alpha} \|A_\alpha |u_k\rangle\|_2 \|B_\alpha |v_k\rangle\|_2 \\
&\le \sum_k \sigma_k \left(\sum_\alpha \|A_\alpha |u_k\rangle\|_2^2\right)^{1/2}\left(\sum_\alpha \|B_\alpha |v_k\rangle\|_2^2\right)^{1/2} \\
&\le \left(1 - \frac{1-s}{2}\bigl(\gamma(\boldsymbol{\theta}_K)+\gamma(\boldsymbol{\theta}_B)\bigr)dt + O(dt^2)\right)\|\rho\|_1.
\end{aligned}
$$
Applying the Euler exponential limit $e^{t\mathcal{L}_s} = \lim_{n\to\infty}(\Phi_{t/n})^n$ yields the trace-norm contraction bound. If $\mathcal{L}_s(X) = \lambda X$ ($X\ne 0$), then $e^{t\,\mathrm{Re}\,\lambda}\|X\|_1 = \|e^{t\mathcal{L}_s}(X)\|_1 \le e^{-\frac{1-s}{2}(\gamma_K+\gamma_B)t}\|X\|_1$ for all $t \ge 0$, proving the spectral half-plane bound. Finally, the Laplace transform $(z - \mathcal{L}_s)^{-1} = \int_0^\infty e^{-zt} e^{t\mathcal{L}_s}\,dt$ yields the stated resolvent bound. $\square$

### Lemma 2 (Exact Quantization and $s$-Homotopy Invariance of Non-Hermitian Riesz-Projector Chern Numbers Across Internal Exceptional Points)

*Let $\mathcal{P}_s(\boldsymbol{\theta})$ be a smooth family of idempotent operators ($\mathcal{P}_s(\boldsymbol{\theta})^2 = \mathcal{P}_s(\boldsymbol{\theta})$, not necessarily Hermitian) parameterized by $(s, \boldsymbol{\theta}) \in [0, 1] \times \mathbb{T}^2$. Then:*
1. *($s$-Homotopy invariance without diagonalizability):*
   $$
   \frac{\partial}{\partial s}\,\mathrm{Tr}\!\left(\mathcal{P}_s\bigl[\partial_{\theta_x}\mathcal{P}_s,\,\partial_{\theta_y}\mathcal{P}_s\bigr]\right) = \partial_{\theta_x}\,\mathrm{Tr}\!\left(\mathcal{P}_s\bigl[\partial_s\mathcal{P}_s,\,\partial_{\theta_y}\mathcal{P}_s\bigr]\right) - \partial_{\theta_y}\,\mathrm{Tr}\!\left(\mathcal{P}_s\bigl[\partial_s\mathcal{P}_s,\,\partial_{\theta_x}\mathcal{P}_s\bigr]\right),
   $$
   *so $C(\mathcal{P}_s)$ is strictly independent of $s \in [0, 1]$.*
2. *(Exact integer quantization via smooth idempotent orthogonalization): Define the strictly positive definite operator $W(\boldsymbol{\theta}) := \mathcal{P}^\dagger \mathcal{P} + (I-\mathcal{P}^\dagger)(I-\mathcal{P}) \ge \frac{1}{2}I$ and*
   $$
   P_{\mathrm{orth}}(\boldsymbol{\theta}) := \mathcal{P}(\boldsymbol{\theta})\,W(\boldsymbol{\theta})^{-1}\,\mathcal{P}(\boldsymbol{\theta})^\dagger.
   $$
   *Then $P_{\mathrm{orth}}$ is a smooth Hermitian orthogonal projector onto $\mathrm{Ran}\,\mathcal{P}(\boldsymbol{\theta})$, the linear path $\mathcal{P}_t := (1-t)\mathcal{P} + t P_{\mathrm{orth}}$ satisfies $\mathcal{P}_t^2 = \mathcal{P}_t$ for all $t \in [0, 1]$, and*
   $$
   C(\mathcal{P}) = C(P_{\mathrm{orth}}) \in \mathbb{Z}.
   $$
3. *(Reduction at $s=0$): Under the Ket-only twist $(\boldsymbol{\theta}, \mathbf{0})$, if $\Sigma_0(\boldsymbol{\theta})$ corresponds to the product Riesz projector $\mathcal{P}_0(\boldsymbol{\theta}) = P_{H_{\mathrm{eff}}}(\boldsymbol{\theta}) \otimes Q_B$ with $\mathrm{Tr}(Q_B) = r_B$, then*
   $$
   C(\mathcal{P}_0) = r_B\,C(P_{H_{\mathrm{eff}}}).
   $$

**Proof.**
(1) Differentiating $\mathcal{P}^2 = \mathcal{P}$ shows that every derivative $X \in \{\dot{\mathcal{P}}, \partial_x\mathcal{P}, \partial_y\mathcal{P}\}$ satisfies $\mathcal{P} X + X\mathcal{P} = X$, so $\mathcal{P} X \mathcal{P} = 0$ and $(I-\mathcal{P})X(I-\mathcal{P}) = 0$. Each $X$ is strictly off-diagonal in the $\mathrm{Ran}\,\mathcal{P} \oplus \ker\mathcal{P}$ decomposition; hence any product of three such derivatives $XYZ$ is strictly off-diagonal and has $\mathrm{Tr}(XYZ) = 0$. Therefore
$$
\begin{aligned}
\partial_s\,\mathrm{Tr}\!\left(\mathcal{P}[\partial_x\mathcal{P},\partial_y\mathcal{P}]\right)
&= \underbrace{\mathrm{Tr}\!\left(\dot{\mathcal{P}}[\partial_x\mathcal{P},\partial_y\mathcal{P}]\right)}_{=\,0}
+ \mathrm{Tr}\!\left(\mathcal{P}[\partial_x\dot{\mathcal{P}},\partial_y\mathcal{P}]\right)
+ \mathrm{Tr}\!\left(\mathcal{P}[\partial_x\mathcal{P},\partial_y\dot{\mathcal{P}}]\right),
\end{aligned}
$$
while expanding $\partial_x\mathrm{Tr}(\mathcal{P}[\dot{\mathcal{P}},\partial_y\mathcal{P}]) - \partial_y\mathrm{Tr}(\mathcal{P}[\dot{\mathcal{P}},\partial_x\mathcal{P}])$ eliminates both the $\mathrm{Tr}((\partial_x\mathcal{P})[\dot{\mathcal{P}},\partial_y\mathcal{P}]) = 0$ terms and the symmetric $\partial_x\partial_y\mathcal{P}$ terms, matching the right-hand side identically. Integrating over the boundaryless torus $\mathbb{T}^2$ gives $\frac{d}{ds}C(\mathcal{P}_s) = 0$.

(2) For any vector $v$, $\langle v|W|v\rangle = \|\mathcal{P}v\|_2^2 + \|(I-\mathcal{P})v\|_2^2 \ge \frac{1}{2}\|\mathcal{P}v + (I-\mathcal{P})v\|_2^2 = \frac{1}{2}\|v\|_2^2$, so $W \ge \frac{1}{2}I$ is smoothly invertible. Using $\mathcal{P}^2 = \mathcal{P}$ gives $W\mathcal{P} = \mathcal{P}^\dagger\mathcal{P}$. Hence $P_{\mathrm{orth}}^\dagger = P_{\mathrm{orth}}$,
$$
P_{\mathrm{orth}}\mathcal{P} = \mathcal{P} W^{-1}(\mathcal{P}^\dagger\mathcal{P}) = \mathcal{P} W^{-1}(W\mathcal{P}) = \mathcal{P}^2 = \mathcal{P}, \qquad \mathcal{P} P_{\mathrm{orth}} = \mathcal{P}^2 W^{-1}\mathcal{P}^\dagger = P_{\mathrm{orth}},
$$
and $P_{\mathrm{orth}}^2 = (P_{\mathrm{orth}}\mathcal{P})W^{-1}\mathcal{P}^\dagger = P_{\mathrm{orth}}$. Thus for every $t \in [0, 1]$,
$$
\mathcal{P}_t^2 = (1-t)^2\mathcal{P} + t(1-t)(\mathcal{P} P_{\mathrm{orth}} + P_{\mathrm{orth}}\mathcal{P}) + t^2 P_{\mathrm{orth}} = (1-t)\mathcal{P} + t P_{\mathrm{orth}} = \mathcal{P}_t.
$$
Applying part (1) to the smooth idempotent homotopy $t \mapsto \mathcal{P}_t$ gives $C(\mathcal{P}) = C(P_{\mathrm{orth}})$, which is the standard first Chern number of the Hermitian vector bundle $\mathrm{Ran}\,P_{\mathrm{orth}} \to \mathbb{T}^2$ and therefore an exact integer.

(3) For $\mathcal{P}_0(\boldsymbol{\theta}) = P_{H_{\mathrm{eff}}}(\boldsymbol{\theta}) \otimes Q_B$ with $\partial_\mu Q_B = 0$ and $Q_B^3 = Q_B$, we have $\mathrm{Tr}(\mathcal{P}_0[\partial_x\mathcal{P}_0, \partial_y\mathcal{P}_0]) = \mathrm{Tr}(P_{H_{\mathrm{eff}}}[\partial_x P_{H_{\mathrm{eff}}}, \partial_y P_{H_{\mathrm{eff}}}])\cdot\mathrm{Tr}(Q_B)$, yielding $C(\mathcal{P}_0) = r_B C(P_{H_{\mathrm{eff}}})$. $\square$

*Remark.* Unlike biorthogonal eigenvector formulations (`arXiv:2005.12635`), Lemma 2 never assumes that $\mathcal{L}_s(\boldsymbol{\theta})$ is diagonalizable inside $\Sigma_s(\boldsymbol{\theta})$: internal band crossings and Liouvillian exceptional points (Jordan blocks) inside the contour $\Gamma(s, \boldsymbol{\theta})$ leave $\mathcal{P}_s(\boldsymbol{\theta})$ analytic and $C(\mathcal{P}_s) \in \mathbb{Z}$ strictly invariant.

---

## 3. Part A: Uniform-in-System-Size Survival Conditions Beyond Block-Triangular Jumps

### 3.1 Extensive Scaling Obstruction and the Block-Triangular Baseline

In a local lattice system of volume $|\Lambda| \sim L^d$ with local jump rates $\sim \gamma$, both $\|\Gamma\|_\infty$ and $\|\mathcal{J}\|$ grow **extensively** as $O(\gamma |\Lambda|)$. Naive global perturbation theory ($\sup_{z\in\Gamma}\|(z-\mathcal{L}_0)^{-1}\|\,\|\mathcal{J}\| < 1$) therefore demands $\gamma \ll \Delta_0 / |\Lambda| \to 0$ as $L\to\infty$ and fails in the thermodynamic limit.

Before extending beyond block-triangular jumps, we record the baseline mechanism (`arXiv:2005.12635`):

**Proposition A0 (Graded / Strictly Block-Triangular Jumps and Multi-Sector Overlap Caveat).** *Suppose there exists a discrete bounded-below grading $N$ on $\mathcal{B}(\mathcal{H}_\Lambda)$ (such as total particle number $N_K + N_B$ for pure loss or pure gain) such that $\mathcal{L}_0(\boldsymbol{\theta})$ preserves $N$ and $\mathcal{J}(\boldsymbol{\theta})$ strictly shifts $N \mapsto N - k$ ($k > 0$). Then $\det(z - \mathcal{L}_s(\boldsymbol{\theta})) = \det(z - \mathcal{L}_0(\boldsymbol{\theta}))$ identically for all $(s, \boldsymbol{\theta}, L)$.*
- *Eigenvector deformation:* Even though $\sigma(\mathcal{L}_s) = \sigma(\mathcal{L}_0)$ is $s$-independent, $\mathcal{P}_s(\boldsymbol{\theta})$ deforms smoothly with $s$ via the exact finite Neumann series $\mathcal{P}_s(\boldsymbol{\theta}) = \frac{1}{2\pi i}\oint_{\Gamma(\boldsymbol{\theta})} (z - \mathcal{L}_0)^{-1}\sum_{m=0}^{M_{\max}}\bigl[s\mathcal{J}(z - \mathcal{L}_0)^{-1}\bigr]^m dz$ (which terminates because $\mathcal{J}$ is strictly block-triangular of finite nilpotency index $\le M_{\max}$ on any finite-grading cutoff) whenever $\Sigma_0(\boldsymbol{\theta})$ is disjoint from the spectra of all other $N$-blocks.
- *Thermodynamic-limit caveat:* If $\Sigma_0(\boldsymbol{\theta})$ lies in block $N = N_0$, survival of its spectral isolation as $L \to \infty$ requires a uniform-in-$L$ gap $\Delta_0 > 0$ separating $\Sigma_0(\boldsymbol{\theta})$ from the **union** $\bigcup_{N' \neq N_0} \sigma(\mathcal{L}_0(\boldsymbol{\theta})|_{N'})$ of all coupled lower/higher blocks; otherwise an eigenvalue of another $N'$-block can coincide with $\Sigma_0$ as $L \to \infty$, inducing a defective Jordan block (EP) and destroying the isolation of $\Sigma_0$.

We now establish **four rigorous, uniform-in-$L$ survival theorems** strictly beyond block-triangular jump terms.

---

### 3.2 Theorem A1: Strong-Symmetry Dark / Scalar-DFS Coherence-Sector Decoupling

**Theorem A1 (Exact Uniform-in-$L$ Survival in Strong-Symmetry Coherence Sectors).** *Let $H(\boldsymbol{\theta})$ be an arbitrary local interacting Hermitian Hamiltonian and $\{J_a(\boldsymbol{\theta})\}$ be arbitrary local (possibly completely non-block-triangular) jump operators possessing an orthogonal strong-symmetry decomposition $\mathcal{H}_\Lambda = \bigoplus_q \mathcal{H}_q$ with orthogonal projectors $\{P_q\}$ (i.e., $[H(\boldsymbol{\theta}), P_q] = [J_a(\boldsymbol{\theta}), P_q] = 0$ for all $a, q, \boldsymbol{\theta}$, so both $J_a(\boldsymbol{\theta})$ and $J_a(\boldsymbol{\theta})^\dagger$ preserve every $\mathcal{H}_q$), whence $\mathcal{L}_s(\boldsymbol{\theta})$ preserves every block $\mathcal{B}_{q_K, q_B} = \mathrm{Hom}(\mathcal{H}_{q_B}, \mathcal{H}_{q_K})$. Suppose there exists a symmetry sector $\mathcal{H}_{q_*}$ on which every jump operator acts as a scalar multiple of the identity:*
$$
J_a(0)\big|_{\mathcal{H}_{q_*}} = c_a\,I_{\mathcal{H}_{q_*}} \qquad (\forall a \in \mathcal{A}).
$$
*Consider any sector $\mathcal{H}_q$ (including macroscopic / extensive filling $q \propto L^d$) on which the linear combination $\sum_a c_a^* J_a(\boldsymbol{\theta})|_{\mathcal{H}_q} = \mu_q I_{\mathcal{H}_q}$ is scalar (automatically true with $\mu_q = 0$ whenever $c_a = 0$, i.e., $\mathcal{H}_{q_*}$ is a dark sector such as the vacuum $|0\rangle$ or a fully polarized ferromagnetic state). Then on the exact invariant off-diagonal block $\mathcal{B}_{q, q_*}$:*
$$
\mathcal{L}_s(\boldsymbol{\theta}, \mathbf{0})\big|_{\mathcal{B}_{q, q_*}} = \mathcal{L}_0(\boldsymbol{\theta}, \mathbf{0})\big|_{\mathcal{B}_{q, q_*}} + s\,\mu_q\,I_{\mathcal{B}_{q, q_*}} \qquad \forall s \in [0, 1], \; \forall \boldsymbol{\theta} \in \mathbb{T}^2.
$$
*Consequently, every spectral sector $\Sigma_0(\boldsymbol{\theta}) \subset \sigma(\mathcal{L}_0(\boldsymbol{\theta}, \mathbf{0})|_{\mathcal{B}_{q, q_*}})$ isolated at $s=0$ remains isolated with identically unchanged gap, unchanged Riesz projector $\mathcal{P}_s(\boldsymbol{\theta}) = \mathcal{P}_0(\boldsymbol{\theta})$, and identical Chern number $C(\mathcal{P}_1) = C(\mathcal{P}_0) = r_B C(P_{H_{\mathrm{eff}}|_{\mathcal{H}_q}})$ uniformly for all $L \to \infty$.*

**Proof.** By orthogonal strong symmetry (`arXiv:1203.0943`), $[J_a(0), P_q] = 0$ for all $q$ implies $[J_a(0)^\dagger, P_{q_*}] = 0$, so $J_a(0)|_{\mathcal{H}_{q_*}} = c_a I_{\mathcal{H}_{q_*}}$ yields $J_a(0)^\dagger|_{\mathcal{H}_{q_*}} = c_a^* I_{\mathcal{H}_{q_*}}$, and $\mathcal{B}_{q, q_*}$ is strictly $\mathcal{L}_s(\boldsymbol{\theta}, \mathbf{0})$-invariant for all $s \in [0, 1]$ and $\boldsymbol{\theta} \in \mathbb{T}^2$. For any $\rho \in \mathcal{B}_{q, q_*}$ (mapping $\mathcal{H}_{q_*} \to \mathcal{H}_q$),
$$
\mathcal{J}(\boldsymbol{\theta}, \mathbf{0})(\rho) = \sum_{a\in\mathcal{A}} J_a(\boldsymbol{\theta})\,\rho\,J_a(0)^\dagger = \left(\sum_{a\in\mathcal{A}} c_a^*\,J_a(\boldsymbol{\theta})\right)\rho = \mu_q\,\rho.
$$
Adding $s\mu_q I$ shifts the spectrum rigidly by $s\mu_q$ without altering spectral gaps or Riesz projectors. $\square$

*Physical significance.* Two canonical non-block-triangular interacting examples illustrate Theorem A1:
1. **Asymmetric / bidirectional incoherent hopping + Hubbard interactions:** $J_{xy} = \sqrt{\gamma_{xy}} c_x^\dagger c_y$ preserves particle number $N$ strongly and annihilates the vacuum $q_* = 0$ ($c_a = 0$). On $\mathcal{B}_{N, N}$, $\mathcal{J}$ is non-block-triangular with extensive norm $O(L^d)$ and drastically modifies the spectrum (indeed driving the interacting Liouvillian skin effect of Mechanism B3!). Yet on $\mathcal{B}_{N, 0}$ (even at extensive filling $N = \nu L^2$), $\mathcal{L}_s|_{\mathcal{B}_{N,0}} = \mathcal{L}_0|_{\mathcal{B}_{N,0}}$ identically for all $s \in [0, 1]$.
2. **Local dephasing $J_x = \sqrt{\gamma}(n_x - \frac{1}{2})$:** On $q_* = 0$, $c_x = -\frac{\sqrt{\gamma}}{2}$, so $\sum_x c_x^* J_x|_{\mathcal{H}_N} = -\frac{\gamma}{2}(N - \frac{|\Lambda|}{2}) I_{\mathcal{H}_N}$. Despite extensive norm $O(\gamma|\Lambda|)$ and strong imaginary Hubbard coupling in $\mathcal{B}_{N,N}$ (`arXiv:2005.12635`), on $\mathcal{B}_{N,0}$ the extensive shift acts as a pure scalar, leaving both the gap and Chern number exact for all $s \in [0, 1]$ and all $L$.

---

### 3.3 Theorem A2: Uniform-in-$L$ Kato–Feshbach Stability for Interacting Bounded-Excitation Sectors

We now consider genuinely perturbed **non-dark sectors** $\mathcal{B}_{N_K, N_B}$ (both $N_K, N_B \ge 1$) where $\mathcal{J}$ is **strictly non-block-triangular** and moves the eigenvalues nontrivially along $s \in [0, 1]$, yet the lattice size $L \to \infty$. Importantly, Theorem A2 is a **sufficient condition** restricted to bounded-excitation sectors ($N_K, N_B = O(1)$) and **assumes** (rather than proves) a uniform-in-$L$ spectral gap $\Delta_0 > 0$ and uniformly bounded eigenvector condition numbers $K_0$; establishing survival vs. breakdown for general interacting many-body systems at extensive filling ($N \propto |\Lambda|$) remains open.

**Theorem A2 (Uniform-in-$L$ Superoperator Bound and Kato–Feshbach Survival).** *Consider an interacting lattice system with particle-number (or excitation-number) operator $N = \sum_{x\in\Lambda} n_x$ ($n_x \ge 0$), strong-$U(1)$ symmetry $[H(\boldsymbol{\theta}), N] = [J_a(\boldsymbol{\theta}), N] = 0$, and local non-block-triangular jumps $\{J_a(\boldsymbol{\theta})\}$ satisfying the local vacuum-annihilation operator bounds*
$$
\sum_{a\in\mathcal{A}} J_a(\boldsymbol{\theta})^\dagger J_a(\boldsymbol{\theta}) \le \kappa_1\,N, \qquad \sum_{a\in\mathcal{A}} J_a(\boldsymbol{\theta}) J_a(\boldsymbol{\theta})^\dagger \le \kappa_2\,N \qquad (\forall \boldsymbol{\theta} \in \mathbb{T}^2),
$$
*with constants $\kappa_1, \kappa_2 > 0$ independent of $L$. Then:*
1. *(Uniform-in-$L$ superoperator norm bounds): On every sector $\mathcal{B}_{N_K, N_B}$ with $N_K, N_B = O(1)$,*
   $$
   \bigl\|\mathcal{J}(\boldsymbol{\theta}, \mathbf{0})\big|_{\mathcal{B}_{N_K, N_B}}\bigr\|_{2\to 2} \le \sqrt{\kappa_1 \kappa_2\,N_K N_B}, \qquad \bigl\|\mathcal{J}(\boldsymbol{\theta}, \mathbf{0})\big|_{\mathcal{B}_{N_K, N_B}}\bigr\|_{1\to 1} \le \kappa_1 \sqrt{N_K N_B},
   $$
   *completely independent of lattice volume $|\Lambda| = L^d$.*
2. *(Exact Kato–Neumann survival criterion): Let $\Sigma_0(\boldsymbol{\theta}) \subset \sigma(\mathcal{L}_0(\boldsymbol{\theta}, \mathbf{0})|_{\mathcal{B}_{N_K, N_B}})$ be enclosed by a contour $\Gamma(\boldsymbol{\theta})$. If*
   $$
   \eta_{\mathrm{Kato}} := \sup_{\boldsymbol{\theta}\in\mathbb{T}^2} \sup_{z\in\Gamma(\boldsymbol{\theta})} \bigl\|\bigl(z - \mathcal{L}_0(\boldsymbol{\theta},\mathbf{0})\bigr)^{-1}\mathcal{J}(\boldsymbol{\theta},\mathbf{0})\big|_{\mathcal{B}_{N_K,N_B}}\bigr\|_{2\to 2} < 1,
   $$
   *then $\Gamma(\boldsymbol{\theta}) \cap \sigma(\mathcal{L}_s(\boldsymbol{\theta}, \mathbf{0})|_{\mathcal{B}_{N_K, N_B}}) = \emptyset$ for all $s \in [0, 1]$ and $\boldsymbol{\theta} \in \mathbb{T}^2$, so the spectral isolation and Riesz-projector Chern number $C(\mathcal{P}_1) = C(\mathcal{P}_0) = r_B C(P_{H_{\mathrm{eff}}})$ survive to $s = 1$.*
3. *(Explicit uniform-in-$L$ sufficient condition): If $H_{\mathrm{eff}}(\boldsymbol{\theta})|_{\mathcal{H}_{N_K}}$ and $H_{\mathrm{eff}}(\mathbf{0})|_{\mathcal{H}_{N_B}}$ are diagonalizable by similarities with uniformly bounded condition numbers $\le K_0$ (with $K_0 = 1$ whenever $H_{\mathrm{eff}}$ is normal), and $\Sigma_0(\boldsymbol{\theta})$ is separated from $\sigma(\mathcal{L}_0(\boldsymbol{\theta},\mathbf{0})|_{\mathcal{B}_{N_K,N_B}}) \setminus \Sigma_0(\boldsymbol{\theta})$ by a uniform-in-$L$ gap $\Delta_0 > 0$, then $\eta_{\mathrm{Kato}} < 1$ holds uniformly for all $L \to \infty$ whenever*
   $$
   \frac{2\,K_0^2}{\Delta_0}\,\sqrt{\kappa_1\kappa_2\,N_K N_B} < 1.
   $$
4. *(Hybrid loss + non-triangular corollary): If one additionally includes arbitrary weak-$U(1)$ particle-lowering jumps $\{L_b\}$ ($\Delta N_b < 0$, e.g., $1$- or $2$-body loss) while keeping no gain, then $\mathcal{L}_s$ is block-upper-triangular in $N_K + N_B$ with non-block-triangular diagonal blocks $\mathcal{L}_0^{(N_K,N_B)} + s\,\mathcal{J}_{\mathrm{diag}}^{(N_K,N_B)}$. Thus the spectrum of $\mathcal{L}_s$ is the union of the spectra of the diagonal blocks, and the same uniform-in-$L$ criterion (3) on $\mathcal{B}_{N_K,N_B}$ (together with separation of $\Sigma_s$ from lower $(N_K-k, N_B-k)$ blocks) guarantees uniform-in-$L$ survival of both isolation and $C(\mathcal{P}_s)$.*

**Proof.**
(1) For any $X, Y \in \mathcal{B}_{N_K, N_B}$, applying Cauchy–Schwarz first to the Hilbert–Schmidt trace and then to the sum over $a \in \mathcal{A}$ gives
$$
\begin{aligned}
\bigl|\langle\!\langle Y | \mathcal{J}(\boldsymbol{\theta}, \mathbf{0})(X)\rangle\!\rangle\bigr|
&= \left|\sum_{a\in\mathcal{A}} \mathrm{Tr}\!\left((J_a(\boldsymbol{\theta})^\dagger Y)^\dagger (X J_a(\mathbf{0})^\dagger)\right)\right| \\
&\le \left(\sum_a \|J_a(\boldsymbol{\theta})^\dagger Y\|_2^2\right)^{1/2} \left(\sum_a \|X J_a(\mathbf{0})^\dagger\|_2^2\right)^{1/2} \\
&= \left(\mathrm{Tr}\Bigl(Y^\dagger \sum_a J_a(\boldsymbol{\theta})J_a(\boldsymbol{\theta})^\dagger Y\Bigr)\right)^{1/2}
   \left(\mathrm{Tr}\Bigl(X \sum_a J_a(\mathbf{0})^\dagger J_a(\mathbf{0}) X^\dagger\Bigr)\right)^{1/2} \\
&\le \sqrt{\kappa_2 N_K}\,\|Y\|_2 \cdot \sqrt{\kappa_1 N_B}\,\|X\|_2 = \sqrt{\kappa_1\kappa_2 N_K N_B}\,\|Y\|_2 \|X\|_2.
\end{aligned}
$$
For the trace norm, write the SVD $X = \sum_k \sigma_k |u_k\rangle\langle v_k|$ with $|u_k\rangle \in \mathcal{H}_{N_K}$, $|v_k\rangle \in \mathcal{H}_{N_B}$:
$$
\|\mathcal{J}(\boldsymbol{\theta},\mathbf{0})(X)\|_1 \le \sum_k \sigma_k \left(\sum_a \|J_a(\boldsymbol{\theta})|u_k\rangle\|_2^2\right)^{1/2}\left(\sum_a \|J_a(\mathbf{0})|v_k\rangle\|_2^2\right)^{1/2} \le \kappa_1\sqrt{N_K N_B}\,\|X\|_1.
$$
(2) For any $s \in [0, 1]$ and $z \in \Gamma(\boldsymbol{\theta})$, $z - \mathcal{L}_s = (z - \mathcal{L}_0)\bigl[I - s(z - \mathcal{L}_0)^{-1}\mathcal{J}\bigr]$. When $\eta_{\mathrm{Kato}} < 1$, the Neumann series $\sum_{n=0}^\infty s^n [(z - \mathcal{L}_0)^{-1}\mathcal{J}]^n$ converges uniformly in $(s, \boldsymbol{\theta})$, so $(z - \mathcal{L}_s)^{-1}$ exists and varies smoothly on $[0, 1] \times \mathbb{T}^2$. Lemma 2 immediately gives $C(\mathcal{P}_1) = C(\mathcal{P}_0)$.
(3) On $\mathcal{B}_{N_K, N_B}$, if $H_{\mathrm{eff}}(\boldsymbol{\theta}) = S_K D_K S_K^{-1}$ and $H_{\mathrm{eff}}(\mathbf{0})^* = S_B D_B S_B^{-1}$ with $\|S_{K,B}\|_\infty \|S_{K,B}^{-1}\|_\infty \le K_0$, then $\mathcal{L}_0 = (S_K \otimes S_B) D_0 (S_K^{-1} \otimes S_B^{-1})$ with diagonal $D_0$ and Hilbert–Schmidt condition number $\le K_0^2$. Defining $\Gamma(\boldsymbol{\theta}) := \partial\{z \in \mathbb{C} : \mathrm{dist}(z, \Sigma_0(\boldsymbol{\theta})) < \Delta_0 / 2\}$ (a finite disjoint union of positively oriented piecewise-smooth curves — a single simple contour whenever this $\Delta_0/2$-neighborhood is connected, e.g., for any line gap), the triangle inequality gives $\mathrm{dist}(z, \sigma(\mathcal{L}_0|_{\mathcal{B}_{N_K,N_B}})) \ge \Delta_0 / 2$ along $\Gamma(\boldsymbol{\theta})$, so $\|(z - \mathcal{L}_0)^{-1}\|_{2\to 2} \le 2 K_0^2 / \Delta_0$ and $\eta_{\mathrm{Kato}} \le \frac{2K_0^2}{\Delta_0}\sqrt{\kappa_1\kappa_2 N_K N_B} < 1$.
(4) Follows immediately because $\det(z - \mathcal{L}_s) = \prod_{(N_K, N_B)} \det(z - \mathcal{L}_0^{(N_K,N_B)} - s\mathcal{J}_{\mathrm{diag}}^{(N_K,N_B)})$. $\square$

*Sharpness via Feshbach–Schur reduction.* Even when $\eta_{\mathrm{Kato}} \ge 1$ globally on $\mathcal{B}_{N_K,N_B}$, projecting onto $\mathcal{P}_0(\boldsymbol{\theta})$ and $\mathcal{Q}_0(\boldsymbol{\theta}) = I - \mathcal{P}_0(\boldsymbol{\theta})$ shows that $z \in \Gamma(\boldsymbol{\theta})$ stays in the resolvent set of $\mathcal{L}_s$ whenever $\|s\,\mathcal{Q}_0\mathcal{J}\mathcal{Q}_0 (z - \mathcal{Q}_0\mathcal{L}_0\mathcal{Q}_0)^{-1}\| < 1$ and the Schur complement $z\mathcal{P}_0 - \mathcal{L}_{\mathrm{eff}}(z; s)$ associated with the effective Feshbach–Schur operator
$$
\mathcal{L}_{\mathrm{eff}}(z; s) := \mathcal{P}_0 \mathcal{L}_s \mathcal{P}_0 + s^2 \mathcal{P}_0 \mathcal{J} \mathcal{Q}_0 \bigl(z - \mathcal{Q}_0 \mathcal{L}_s \mathcal{Q}_0\bigr)^{-1} \mathcal{Q}_0 \mathcal{J} \mathcal{P}_0
$$
remains invertible on $\mathrm{Ran}\,\mathcal{P}_0$ along $\Gamma(\boldsymbol{\theta})$.

*Explicit Interacting Verification (Check 4).* On a $2\mathrm{D}$ Harper–Hofstadter lattice with flux $\phi = 1/3$ per plaquette, nearest-neighbor Hubbard repulsion $V = 0.25$, local dephasing $J_x^{(d)} = \sqrt{\gamma_d}\,n_x$ ($\gamma_d = 0.08$), and asymmetric bidirectional incoherent hopping $J_x^{(R)} = \sqrt{\gamma_R}\,c_{x+\hat{x}}^\dagger c_x$ ($\gamma_R = 0.06$), $J_x^{(L)} = \sqrt{\gamma_L}\,c_x^\dagger c_{x+\hat{x}}$ ($\gamma_L = 0.04$), we have $\kappa_1 = \kappa_2 = \gamma_d + \gamma_R + \gamma_L = 0.18$, giving the $L$-independent bound $\|\mathcal{J}|_{\mathcal{B}_{2,1}}\|_{2\to 2} \le 0.18\sqrt{2} \approx 0.2546$. Across $3\times 2$ ($6$ sites, $\dim\mathcal{B}_{2,1} = 90$), $3\times 3$ ($9$ sites, $\dim\mathcal{B}_{2,1} = 324$), and $3\times 4$ ($12$ sites, $\dim\mathcal{B}_{2,1} = 792$), $\|\mathcal{J}|_{\mathcal{B}_{2,1}}\|_{2\to 2} = 0.1800$ stays strictly constant, $\eta_{\mathrm{Kato}} \le 0.1141 < 1$, eigenvalues genuinely shift with $s$, and the Ket-twisted Riesz-projector Chern numbers remain exact integers $C(\mathcal{B}_{2,1}) = +2$ ($3\times 2$) and $+6$ ($3\times 3$) identically at $s = 0, 0.5, 1$.

---

### 3.4 Theorem A3: Exact Third-Quantized Interpolating Generator $W_s(\mathbf{k})$ and Uniform-in-$L$ Survival at Extensive Filling

To address **extensive particle number** $N \propto |\Lambda|$ with **strictly non-block-triangular simultaneous loss and gain**, consider a general quadratic fermionic Lindbladian (`arXiv:0801.1257`, `arXiv:1908.08834`, `arXiv:2507.07187`):
$$
H = \sum_{i,j=1}^M h_{ij} c_i^\dagger c_j \quad (h = h^\dagger), \qquad L_m = \sum_{i=1}^M \ell_{mi} c_i, \qquad G_m = \sum_{i=1}^M g_{mi} c_i^\dagger,
$$
with positive semidefinite Hermitian loss and gain matrices $M_l := \ell^\dagger \ell \ge 0$ and $M_g := g^\dagger g \ge 0$. Since $\sum_m G_m^\dagger G_m = \mathrm{Tr}(M_g) - \sum_{i,j} (M_g^T)_{ij} c_i^\dagger c_j$, the no-jump Hamiltonian is $H_{\mathrm{eff}} = \sum_{i,j}(h_{\mathrm{eff}})_{ij} c_i^\dagger c_j - \frac{i}{2}\mathrm{Tr}(M_g)I$ with
$$
h_{\mathrm{eff}} := h - \frac{i}{2}\bigl(M_l - M_g^T\bigr).
$$

**Theorem A3 (Exact Third-Quantized Interpolating Matrix $W_s$ and Extensive-$L$ Survival Criteria).**
1. *(Exact spectrum for all $s \in [0, 1]$): Define the $2M \times 2M$ interpolating single-particle generator*
   $$
   W_s := \begin{pmatrix} -i h - \frac{1}{2}(M_l - M_g^T) & s\,M_g^T \\ s\,M_l & -i h + \frac{1}{2}(M_l - M_g^T) \end{pmatrix} = I_2 \otimes (-i h) + D_s.
   $$
   *Then for every $s \in [0, 1]$, the entire $4^M$-element spectrum of the many-body interpolating Liouvillian $\mathcal{L}_s$ is given identically (combining both even and odd fermion parity sectors) by*
   $$
   \sigma(\mathcal{L}_s) = \left\{\, i\,\mathrm{Tr}(h) - \frac{1}{2}\mathrm{Tr}(M_l + M_g) + \sum_{\alpha=1}^{2M} \nu_\alpha\,\lambda_\alpha(W_s) \;:\; \nu_\alpha \in \{0, 1\} \,\right\}.
   $$
   *Moreover, at $s = 1$, the similarity transform $T = \begin{pmatrix} I & I \\ 0 & I \end{pmatrix}$ brings $W_1$ to exact block-lower-triangular form:*
   $$
   T\,W_1\,T^{-1} = \begin{pmatrix} -i(\mathcal{H}^{\mathrm{eff}})^\dagger & 0 \\ M_l & -i\mathcal{H}^{\mathrm{eff}} \end{pmatrix}, \qquad \mathcal{H}^{\mathrm{eff}} := h - \frac{i}{2}\bigl(M_l + M_g^T\bigr),
   $$
   *revealing the exact mechanism separating $s = 0$ ($h_{\mathrm{eff}}$ with $M_l - M_g^T$) from $s = 1$ ($\mathcal{H}^{\mathrm{eff}}$ with $M_l + M_g^T$).*
2. *(Translation-invariant Bloch reduction): For a $d$-dimensional translation-invariant lattice of linear size $L$ with $r$ orbitals per unit cell ($M = r L^d$), $W_s$ decomposes into $2r \times 2r$ Bloch matrices $W_s(\mathbf{k}) = I_2 \otimes (-i h(\mathbf{k})) + D_s(\mathbf{k})$ with $M_l(\mathbf{k}), \tilde{M}_g(\mathbf{k}) \ge 0$ ($\mathbf{k} \in \mathbb{T}^d$). Its single-particle spectrum is independent of $L$. Under the common Peierls boundary twist $(\boldsymbol{\theta}_K, \boldsymbol{\theta}_B) = (\boldsymbol{\theta}, \boldsymbol{\theta})$ (which preserves translation invariance of the jump coupling and shifts $\mathbf{k} \mapsto \mathbf{k} + \boldsymbol{\theta}/L$ in $W_s(\mathbf{k})$), the isolated $L^2$-dimensional single-NMM sector ($N_a + N_d = 1$, i.e. $N_K - N_B = 1 - M$) — and symmetrically the single-NMM-hole sector ($N_a + N_d = 2M - 1$, i.e. $N_K - N_B = M - 1$, carrying $-C_{\mathrm{Bloch}}$) — has many-body twisted-boundary Chern number equal to the Bloch Chern number of the corresponding isolated band of $W_s(\mathbf{k})$ for every $L \ge 1$.*
3. *(Uniform-in-$L$ coherence-dominated line-gap survival): Suppose $h(\mathbf{k})$ has an energy band gap $\Delta_H(\mathbf{k}) \ge \Delta_H > 0$ separating an isolated band group across $\mathbb{T}^d$. If*
   $$
   \sup_{\mathbf{k}\in\mathbb{T}^d}\sup_{s\in[0,1]} \|D_s(\mathbf{k})\|_2 < \frac{\Delta_H}{2}
   $$
   *(sufficient explicit condition: $\sup_{\mathbf{k}}\bigl[\frac{1}{2}\|M_l(\mathbf{k})-\tilde{M}_g(\mathbf{k})\|_2 + \max(\|M_l(\mathbf{k})\|_2, \|\tilde{M}_g(\mathbf{k})\|_2)\bigr] < \Delta_H/2$), then the horizontal line gap bisecting $-i\sigma(h(\mathbf{k}))$ stays open for all $(s, \mathbf{k}) \in [0, 1] \times \mathbb{T}^d$ and all $L \to \infty$, preserving the bulk Chern number (and symmetry indices) from $s = 0$ to $s = 1$.*
4. *(Uniform-in-$L$ strong-dissipation imbalance survival): Write $M_l(\mathbf{k}) = \gamma_l I_r + \delta M_l(\mathbf{k})$ and $\tilde{M}_g(\mathbf{k}) = \gamma_g I_r + \delta\tilde{M}_g(\mathbf{k})$ with uniform loss–gain imbalance $|\gamma_l - \gamma_g| > 0$. For the isotropic part ($\delta M_l = \delta\tilde{M}_g = 0$), $W_s^{\mathrm{iso}}(\mathbf{k}) = I_2 \otimes (-i h(\mathbf{k})) + A_s \otimes I_r$, where the two damping branches split by $\pm\mu_s$ with*
   $$
   \mu_s := \frac{1}{2}\sqrt{(\gamma_l - \gamma_g)^2 + 4 s^2 \gamma_l\gamma_g} \ge \frac{1}{2}|\gamma_l - \gamma_g| > 0 \qquad (\forall s \in [0, 1]),
   $$
   *strictly increasing with $s$ and uniformly diagonalizable by $S_s \otimes U_h(\mathbf{k})$ whose exact eigenvector condition number satisfies the universal bound*
   $$
   \kappa(S_s) = \sqrt{\frac{1 + c(s)}{1 - c(s)}} \le 1 + \sqrt{2}, \qquad c(s) := \frac{s\,|\gamma_l - \gamma_g|}{\sqrt{(\gamma_l - \gamma_g)^2 + s^2(\gamma_l + \gamma_g)^2}} \le \frac{1}{\sqrt{2}}
   $$
   *for all $\gamma_l, \gamma_g \ge 0$ ($\gamma_l \ne \gamma_g$) and all $s \in [0, 1]$. Consequently, even for arbitrarily strong dissipation $\gamma_l, \gamma_g \gg \Delta_H$, if the anisotropic dissipation perturbation satisfies $\sup_{\mathbf{k},s}\|\delta D_s(\mathbf{k})\|_2 < \frac{1}{2\kappa(S_s)}\min(\Delta_H, |\gamma_l - \gamma_g|)$ (in particular, $< \frac{\sqrt{2}-1}{2}\min(\Delta_H, |\gamma_l - \gamma_g|)$), every single isolated NMM band of $W_s(\mathbf{k})$ remains gapped with unchanged Chern number from $s=0$ to $s=1$ uniformly in $L$.*

**Proof.**
(1) Let $\mathcal{P}(\rho) := (-1)^N \rho (-1)^N$ denote the total fermion-parity superoperator ($\mathcal{P}^2 = I$, commuting with $\mathcal{L}_s$), and define the operator-level superfermions on $\mathcal{B}(\mathcal{F})$ by
$$
a_i(\rho) := c_i\,\rho, \qquad a_i^\dagger(\rho) := c_i^\dagger\,\rho, \qquad b_j(\rho) := -\mathcal{P}(\rho)\,c_j^\dagger, \qquad b_j^\dagger(\rho) := \mathcal{P}(\rho)\,c_j.
$$
Using $\mathcal{P}(c_i \rho) = -c_i \mathcal{P}(\rho)$ and $\mathcal{P}(\rho c_j^\dagger) = -\mathcal{P}(\rho) c_j^\dagger$, direct calculation confirms exact canonical anticommutation $\{a_i, a_j^\dagger\} = \{b_i, b_j^\dagger\} = \delta_{ij}$, $\{a_i, b_j\} = \{a_i, b_j^\dagger\} = \{a_i, a_j\} = \{b_i, b_j\} = 0$ on all of $\mathcal{B}(\mathcal{F})$, with $a_i^\dagger, b_j^\dagger$ the exact Hilbert–Schmidt adjoints of $a_i, b_j$. Moreover, on any parity eigensector $\mathcal{P}(\rho) = P\,\rho$ ($P \in \{+1, -1\}$),
$$
a_i^\dagger a_j(\rho) = c_i^\dagger c_j \rho, \qquad b_j^\dagger b_i(\rho) = \rho c_i^\dagger c_j, \qquad b_j a_i(\rho) = P\,c_i \rho c_j^\dagger, \qquad a_i^\dagger b_j^\dagger(\rho) = P\,c_i^\dagger \rho c_j.
$$
Performing the canonical particle–hole transformation $d_i := b_i^\dagger$, $d_i^\dagger := b_i$ converts $+i\sum_{ij}(h_{\mathrm{eff}}^*)_{ij} b_i^\dagger b_j = +i\mathrm{Tr}(h_{\mathrm{eff}}^*) - i\sum_{ij}(h_{\mathrm{eff}}^\dagger)_{ij} d_i^\dagger d_j$, while on the even-parity sector ($P = +1$), $s\sum_{ij}(M_l)_{ji} c_i\rho c_j^\dagger = s\,d^\dagger M_l a(\rho)$ and $s\sum_{ij}(M_g)_{ji} c_i^\dagger \rho c_j = s\,a^\dagger M_g^T d(\rho)$; on the odd-parity sector ($P = -1$), the jump terms acquire the opposite sign ($s \mapsto -s$). Collecting the scalar $+i\mathrm{Tr}(h_{\mathrm{eff}}^*) - \mathrm{Tr}(M_g) = i\mathrm{Tr}(h) - \frac{1}{2}\mathrm{Tr}(M_l + M_g)$ gives $\mathcal{L}_s|_{\mathrm{even}} = \Psi^\dagger W_s \Psi + \mathrm{const}$ and $\mathcal{L}_s|_{\mathrm{odd}} = \Psi^\dagger W_{-s} \Psi + \mathrm{const}$ with $\Psi = (a, d)^T$. Since $N_a + N_d = N_a + M - N_b$ satisfies $(-1)^{N_a+N_d} = (-1)^M \mathcal{P}$, the even-parity sector spans the $2^{2M-1}$ occupation patterns with $\sum_\alpha \nu_\alpha \equiv M \pmod 2$ for $W_s$, while the odd-parity sector spans the complementary $2^{2M-1}$ occupation patterns with $\sum_\alpha \nu_\alpha \equiv M+1 \pmod 2$ for $W_{-s} = \mathrm{diag}(I,-I)\,W_s\,\mathrm{diag}(I,-I)$, which shares the exact same eigenvalues $\lambda_\alpha(W_s)$. Taking their union yields all $4^M$ eigenvalues of $\mathcal{L}_s$. Direct block multiplication verifies $T W_1 T^{-1}$: its $(1,2)$ block is $(s-1)(M_g^T - M_l)|_{s=1} = 0$, its $(1,1)$ block is $-ih + \frac{1}{2}(M_l + M_g^T) = -i(\mathcal{H}^{\mathrm{eff}})^\dagger$, and its $(2,2)$ block is $-ih - \frac{1}{2}(M_l + M_g^T) = -i\mathcal{H}^{\mathrm{eff}}$.

(2)–(4) Under translation invariance with the common Peierls twist $(\boldsymbol{\theta}, \boldsymbol{\theta})$, Fourier transformation block-diagonalizes $W_s(\boldsymbol{\theta})$ into $\bigoplus_{\mathbf{k} \in \frac{2\pi}{L}\mathbb{Z}_L^2} W_s(\mathbf{k} + \boldsymbol{\theta}/L)$. On the single-NMM sector $N_a + N_d = 1$ ($N_K - N_B = 1 - M$), the $L^2$-dimensional Riesz projector onto an isolated band $\alpha$ is $\mathcal{P}_{s,\mathrm{MB}}(\boldsymbol{\theta}) = \bigoplus_{\mathbf{k}} P_\alpha(\mathbf{k} + \boldsymbol{\theta}/L)$ (which is strictly $2\pi$-periodic because shifting $\theta_\mu \mapsto \theta_\mu + 2\pi$ merely permutes the $\mathbf{k}$-summands). By the chain rule $\partial_{\theta_\mu} = L^{-1}\partial_{q_\mu}$ ($\mathbf{q} = \mathbf{k} + \boldsymbol{\theta}/L$) and Jacobian $d\theta_x d\theta_y = L^2 dq_x dq_y$, the $L^{-2}$ and $L^2$ factors cancel identically and the $L^2$ patches tile $\mathbb{T}^2$ once, giving $C(\mathcal{P}_{s,\mathrm{MB}}) = C(P_\alpha^{\mathrm{Bloch}})$ for every $L \ge 1$. Because $I_2 \otimes (-i h(\mathbf{k}))$ is anti-Hermitian (normal), along the horizontal line $z = x - i E_{\mathrm{mid}}(\mathbf{k})$ bisecting $\Delta_H(\mathbf{k})$ we have $\|(z + I_2 \otimes i h(\mathbf{k}))^{-1}\|_2 \le 2/\Delta_H$, proving (3). In (4), the isotropic $2\times 2$ matrix $A_s = \begin{pmatrix} -a & s\gamma_g \\ s\gamma_l & a \end{pmatrix}$ ($a = \frac{\gamma_l-\gamma_g}{2} \ne 0$) has eigenvalues $\pm\mu_s = \pm\sqrt{a^2 + s^2\gamma_l\gamma_g}$ with $|\mu_s| \ge |a| > 0$. Taking normalized right eigenvectors $v_\pm \propto (s\gamma_g, a \pm \mu_s)^T$ (and by direct limit $v_+ = (0,1)^T, v_- = (1,-1)^T/\sqrt{2}$ if $\gamma_g = 0$, symmetrically if $\gamma_l = 0$), direct algebra gives $u_+^\dagger u_- = -2a s^2 \gamma_g$ and $\|u_+\|_2^2 \|u_-\|_2^2 = s^2\gamma_g^2\bigl[4a^2 + s^2(\gamma_l+\gamma_g)^2\bigr]$, whence
$$
c(s) := |v_+^\dagger v_-| = \frac{s\,|\gamma_l - \gamma_g|}{\sqrt{(\gamma_l - \gamma_g)^2 + s^2(\gamma_l + \gamma_g)^2}} \le \frac{|\gamma_l - \gamma_g|}{\sqrt{2(\gamma_l^2 + \gamma_g^2)}} \le \frac{1}{\sqrt{2}}
$$
for all $\gamma_l, \gamma_g \ge 0$ ($\gamma_l \ne \gamma_g$) and all $s \in [0, 1]$. Thus $S_s = [v_+, v_-]$ has exact singular values $\sqrt{1 \pm c(s)}$ and condition number $\kappa(S_s) = \sqrt{(1+c(s))/(1-c(s))} \le 1 + \sqrt{2}$, uniformly preventing eigenvector coalescence. Since $W_s^{\mathrm{iso}}(\mathbf{k})$ is diagonalized by $S_s \otimes U_h(\mathbf{k})$ ($U_h$ unitary) with inter-branch separation $2\mu_s \ge |\gamma_l - \gamma_g|$ and intra-branch gap $\Delta_H$, choosing a contour at distance $\ge \frac{1}{2}\min(\Delta_H, |\gamma_l - \gamma_g|)$ gives $\|(z - W_s^{\mathrm{iso}}(\mathbf{k}))^{-1}\|_2 \le 2\kappa(S_s)/\min(\Delta_H, |\gamma_l-\gamma_g|)$, proving (4) by Neumann-series resolvent stability. $\square$

---

### 3.5 Theorem A4: Hilbert–Schmidt Dissipativity and Logarithmic-Norm Convexity for Interacting Frustration-Free Dark Topological Manifolds

**Theorem A4 (Uniform-in-$L$ Survival for Dark Topological Manifolds Under Pumping + Arbitrarily Strong Normal Non-Triangular Jumps).** *Let $H(\boldsymbol{\theta})$ be a local interacting Hermitian Hamiltonian and $\{J_a(\boldsymbol{\theta})\}$ be local (possibly completely non-block-triangular) jump operators sharing a dark topological subspace $\mathcal{D}(\boldsymbol{\theta}) = \bigcap_a \ker J_a(\boldsymbol{\theta})$ (orthogonal projector $P_{\mathcal{D}(\boldsymbol{\theta})}$, complement $Q_{\mathcal{D}(\boldsymbol{\theta})} = I - P_{\mathcal{D}(\boldsymbol{\theta})}$) invariant under $H(\boldsymbol{\theta})$. Let $\mathcal{V}_{\mathrm{dark}}(\boldsymbol{\theta}) := \mathcal{D}(\boldsymbol{\theta}) \otimes \mathcal{D}(\mathbf{0})^*$ and $\mathcal{V}_{\mathrm{dark}}^\perp(\boldsymbol{\theta})$ be its Hilbert–Schmidt orthogonal complement.*
1. *(Exact $3$-block upper-triangular reduction): Decompose $\mathcal{V}_{\mathrm{dark}}^\perp(\boldsymbol{\theta}) = \mathcal{V}_1(\boldsymbol{\theta}) \oplus \mathcal{V}_2(\boldsymbol{\theta})$ orthogonally with $\mathcal{V}_1(\boldsymbol{\theta}) := (\mathcal{D}(\boldsymbol{\theta})^\perp \otimes \mathcal{D}(\mathbf{0})^*) \oplus (\mathcal{D}(\boldsymbol{\theta}) \otimes \mathcal{D}(\mathbf{0})^{\perp *})$ and $\mathcal{V}_2(\boldsymbol{\theta}) := \mathcal{D}(\boldsymbol{\theta})^\perp \otimes \mathcal{D}(\mathbf{0})^{\perp *}$. For every $s \in [0, 1]$ and $\boldsymbol{\theta} \in \mathbb{T}^2$, $\mathcal{V}_{\mathrm{dark}}(\boldsymbol{\theta})$ is right-invariant under $\mathcal{L}_s(\boldsymbol{\theta}, \mathbf{0})$ with $\sigma(\mathcal{L}_s|_{\mathcal{V}_{\mathrm{dark}}}) \subset i\mathbb{R}$, and $\mathcal{L}_s(\boldsymbol{\theta}, \mathbf{0})$ has the exact $3\times 3$ block-upper-triangular form*
   $$
   \mathcal{L}_s(\boldsymbol{\theta}, \mathbf{0}) = \begin{pmatrix} \mathcal{L}_0|_{\mathcal{V}_{\mathrm{dark}}} & 0 & s\,\mathcal{J}_{0,2} \\ 0 & \mathcal{L}_0|_{\mathcal{V}_1} & s\,\mathcal{J}_{1,2} \\ 0 & 0 & \mathcal{L}_s^{\perp\perp}(\boldsymbol{\theta}) \end{pmatrix}, \qquad \mathcal{L}_s^\perp(\boldsymbol{\theta}) = \begin{pmatrix} \mathcal{L}_0|_{\mathcal{V}_1} & s\,\mathcal{J}_{1,2} \\ 0 & \mathcal{L}_s^{\perp\perp}(\boldsymbol{\theta}) \end{pmatrix} = (1-s)\mathcal{L}_0^\perp(\boldsymbol{\theta}) + s\,\mathcal{L}_1^\perp(\boldsymbol{\theta}),
   $$
   *so $\sigma(\mathcal{L}_s^\perp(\boldsymbol{\theta})) = \sigma(\mathcal{L}_0|_{\mathcal{V}_1}) \cup \sigma(\mathcal{L}_s^{\perp\perp}(\boldsymbol{\theta}))$ identically (even when a single jump operator $J_a$ has both $P_{\mathcal{D}} J_a Q_{\mathcal{D}} \ne 0$ and $Q_{\mathcal{D}} J_a Q_{\mathcal{D}} \ne 0$).*
2. *(General logarithmic-norm convexity criterion): If there exists an induced norm $\|\cdot\|_*$ on $\mathcal{V}_{\mathrm{dark}}^\perp$ whose logarithmic norm $\mu_*(A) := \lim_{h\to 0^+}\frac{\|I+hA\|_*-1}{h}$ satisfies $\mu_*(\mathcal{L}_0^\perp(\boldsymbol{\theta})) \le -\Delta_0 < 0$ and $\mu_*(\mathcal{L}_1^\perp(\boldsymbol{\theta})) \le -\Delta_1 < 0$ uniformly in $(\boldsymbol{\theta}, L)$, then for all $s \in [0, 1]$, $\boldsymbol{\theta} \in \mathbb{T}^2$, and $L$,*
   $$
   \max_{\lambda\in\sigma(\mathcal{L}_s^\perp(\boldsymbol{\theta}))}\mathrm{Re}\,\lambda \le \mu_*(\mathcal{L}_s^\perp(\boldsymbol{\theta})) \le -\bigl((1-s)\Delta_0 + s\Delta_1\bigr) \le -\min(\Delta_0, \Delta_1) < 0,
   $$
   *so $\mathcal{V}_{\mathrm{dark}}(\boldsymbol{\theta})$ remains uniformly isolated from $\mathcal{V}_{\mathrm{dark}}^\perp(\boldsymbol{\theta})$ and $C(\mathcal{P}_1) = C(\mathcal{P}_0) = \dim(\mathcal{D})\,C(P_{\mathcal{D}})$.*
3. *(Explicit operator inequality for pumping + arbitrarily strong normal non-triangular jumps): Define the projected jump operators $J_a^\perp(\boldsymbol{\theta}) := Q_{\mathcal{D}(\boldsymbol{\theta})} J_a(\boldsymbol{\theta}) Q_{\mathcal{D}(\boldsymbol{\theta})}$, total decay $\Gamma_\perp(\boldsymbol{\theta}) := Q_{\mathcal{D}(\boldsymbol{\theta})}\Gamma(\boldsymbol{\theta})Q_{\mathcal{D}(\boldsymbol{\theta})}$, and within-$\mathcal{D}^\perp$ recycling $\tilde{\Gamma}_\perp(\boldsymbol{\theta}) := \sum_a J_a^\perp(\boldsymbol{\theta}) J_a^\perp(\boldsymbol{\theta})^\dagger$. If there exist uniform-in-$L$ constants $\Delta_\Gamma, \Delta_1 > 0$ such that*
   $$
   \Gamma_\perp(\boldsymbol{\theta}) \ge \Delta_\Gamma\,Q_{\mathcal{D}(\boldsymbol{\theta})} \qquad \text{and} \qquad \Gamma_\perp(\boldsymbol{\theta}) - \tilde{\Gamma}_\perp(\boldsymbol{\theta}) = \sum_a (P_{\mathcal{D}} J_a Q_{\mathcal{D}})^\dagger(P_{\mathcal{D}} J_a Q_{\mathcal{D}}) + \sum_a \bigl[(J_a^\perp)^\dagger J_a^\perp - J_a^\perp(J_a^\perp)^\dagger\bigr] \ge \Delta_1\,Q_{\mathcal{D}(\boldsymbol{\theta})},
   $$
   *then in the Hilbert–Schmidt norm $\mu_2(\mathcal{L}_0|_{\mathcal{V}_1}) \le -\frac{1}{2}\Delta_\Gamma$ and $\mu_2(\mathcal{L}_s^{\perp\perp}(\boldsymbol{\theta})) \le -\bigl((1-s)\Delta_\Gamma + s\Delta_1\bigr) \le -\min(\Delta_\Gamma, \Delta_1)$, whence every eigenvalue $\lambda \in \sigma(\mathcal{L}_s^\perp(\boldsymbol{\theta}))$ satisfies*
   $$
   \mathrm{Re}\,\lambda \le -\min\!\left(\frac{\Delta_\Gamma}{2},\,(1-s)\Delta_\Gamma + s\Delta_1\right) \le -\frac{1}{2}\min(\Delta_\Gamma, \Delta_1) < 0
   $$
   *uniformly in $(s, \boldsymbol{\theta}, L)$ (with the same bound holding for $\mu_2(\mathcal{L}_s^\perp)$ directly whenever $\mathcal{J}_{1,2} = 0$, and for the weighted Hilbert–Schmidt norm $\|(X_1, X_2)\|_\epsilon^2 = \epsilon^2\|X_1\|_2^2 + \|X_2\|_2^2$ at small $\epsilon > 0$ in general), so $C(\mathcal{P}_1) = C(\mathcal{P}_0) = \dim(\mathcal{D}) C(P_{\mathcal{D}})$ survives uniformly in $L$.*
   *In particular, adding **arbitrarily strong** normal (or Hermitian) non-block-triangular jumps $\{K_b\}$ inside $\mathcal{D}^\perp$ ($K_b|_{\mathcal{D}} = 0$, $[K_b^\dagger, K_b] = 0$, e.g., two-body dephasing $n_i n_j$ or bidirectional Hermitian hopping on $\mathcal{D}^\perp$) leaves $\Gamma_\perp - \tilde{\Gamma}_\perp$ **identically unchanged**, so spectral isolation and $C(\mathcal{P}_s)$ survive for arbitrarily large $\|K_b\|$.*

**Proof.**
(1) Since $H(\boldsymbol{\theta})$ is Hermitian and leaves $\mathcal{D}(\boldsymbol{\theta})$ invariant, it also leaves $\mathcal{D}(\boldsymbol{\theta})^\perp$ invariant, so $\mathcal{L}_0$ preserves each of $\mathcal{V}_{\mathrm{dark}}$, $\mathcal{V}_1$, and $\mathcal{V}_2$. Because $J_a(\boldsymbol{\theta}) P_{\mathcal{D}(\boldsymbol{\theta})} = 0$ and $J_a(\mathbf{0}) P_{\mathcal{D}(\mathbf{0})} = 0$, $\mathcal{J}(\boldsymbol{\theta}, \mathbf{0})$ vanishes identically on $\mathcal{V}_{\mathrm{dark}}$ and $\mathcal{V}_1$, acting nontrivially only on $\mathcal{V}_2 = \mathcal{D}^\perp\otimes\mathcal{D}^{\perp *}$ (which maps into $\mathcal{V}_{\mathrm{dark}} \oplus \mathcal{V}_1 \oplus \mathcal{V}_2$). Thus $\mathcal{L}_s$ has the exact $3\times 3$ block-upper-triangular form above, $\mathcal{V}_{\mathrm{dark}}$ has purely unitary ($i\mathbb{R}$-valued) spectrum, and $\sigma(\mathcal{L}_s^\perp) = \sigma(\mathcal{L}_0|_{\mathcal{V}_1}) \cup \sigma(\mathcal{L}_s^{\perp\perp})$.

(2) By triangle inequality, $\|I + h((1-s)\mathcal{L}_0^\perp + s\mathcal{L}_1^\perp)\|_* \le (1-s)\|I + h\mathcal{L}_0^\perp\|_* + s\|I + h\mathcal{L}_1^\perp\|_*$, giving convexity $\mu_*(\mathcal{L}_s^\perp) \le (1-s)\mu_*(\mathcal{L}_0^\perp) + s\mu_*(\mathcal{L}_1^\perp)$. For any eigenpair $\mathcal{L}_s^\perp v = \lambda v$ ($\|v\|_* = 1$), $\frac{\|(I+h\mathcal{L}_s^\perp)v\|_* - 1}{h} = \mathrm{Re}\,\lambda + O(h)$, so $\mathrm{Re}\,\lambda \le \mu_*(\mathcal{L}_s^\perp)$.

(3) On each diagonal block of $\mathcal{L}_s^\perp$, the Hamiltonian contribution $\mathrm{Re}\langle\!\langle X | -i(H(\boldsymbol{\theta})X - X H(\mathbf{0}))\rangle\!\rangle = 0$ vanishes identically and $\Gamma = \Gamma_\perp$ commutes with $P_{\mathcal{D}}$. First, for any $X_1 = X_{\perp, d} + X_{d, \perp} \in \mathcal{V}_1$ (where $\mathcal{J}(X_1) = 0$),
$$
\mathrm{Re}\,\langle\!\langle X_1 | \mathcal{L}_0 | X_1 \rangle\!\rangle_{\mathrm{HS}}
= -\frac{1}{2}\mathrm{Tr}\!\left(X_{\perp,d}^\dagger \Gamma_\perp(\boldsymbol{\theta}) X_{\perp,d} + X_{d,\perp}^\dagger X_{d,\perp}\Gamma_\perp(\mathbf{0})\right)
\le -\frac{\Delta_\Gamma}{2}\|X_1\|_2^2,
$$
so $\mu_2(\mathcal{L}_0|_{\mathcal{V}_1}) \le -\frac{1}{2}\Delta_\Gamma$. Second, for any $X_2 = X_{\perp,\perp} \in \mathcal{V}_2$, the projected operator $\mathcal{L}_s^{\perp\perp}(X_2) = \mathcal{L}_0(X_2) + s\sum_a J_a^\perp(\boldsymbol{\theta}) X_2 J_a^\perp(\mathbf{0})^\dagger$ satisfies
$$
\mathrm{Re}\,\langle\!\langle X_2 | \mathcal{L}_s^{\perp\perp}(\boldsymbol{\theta}) | X_2 \rangle\!\rangle_{\mathrm{HS}}
= -\frac{1}{2}\mathrm{Tr}\!\left(X_2^\dagger \Gamma_\perp(\boldsymbol{\theta}) X_2 + X_2^\dagger X_2\Gamma_\perp(\mathbf{0})\right)
+ s\,\mathrm{Re}\sum_a \mathrm{Tr}\!\left(X_2^\dagger J_a^\perp(\boldsymbol{\theta}) X_2 J_a^\perp(\mathbf{0})^\dagger\right).
$$
By Cauchy–Schwarz and AM–GM, the last term is bounded above by
$$
s\sum_a \|J_a^\perp(\boldsymbol{\theta})^\dagger X_2\|_2 \|X_2 J_a^\perp(\mathbf{0})^\dagger\|_2 \le \frac{s}{2}\mathrm{Tr}\!\left(X_2^\dagger \tilde{\Gamma}_\perp(\boldsymbol{\theta}) X_2 + X_2^\dagger X_2\tilde{\Gamma}_\perp(\mathbf{0})\right).
$$
Since $\Gamma_\perp - s\tilde{\Gamma}_\perp = (1-s)\Gamma_\perp + s(\Gamma_\perp - \tilde{\Gamma}_\perp) \ge ((1-s)\Delta_\Gamma + s\Delta_1)Q_{\mathcal{D}}$, we obtain
$$
\mathrm{Re}\,\langle\!\langle X_2 | \mathcal{L}_s^{\perp\perp}(\boldsymbol{\theta}) | X_2 \rangle\!\rangle_{\mathrm{HS}} \le -\bigl((1-s)\Delta_\Gamma + s\Delta_1\bigr)\|X_2\|_2^2,
$$
so $\mu_2(\mathcal{L}_s^{\perp\perp}(\boldsymbol{\theta})) \le -\bigl((1-s)\Delta_\Gamma + s\Delta_1\bigr)$. Combining both diagonal blocks via $\sigma(\mathcal{L}_s^\perp) = \sigma(\mathcal{L}_0|_{\mathcal{V}_1}) \cup \sigma(\mathcal{L}_s^{\perp\perp})$ gives $\mathrm{Re}\,\lambda \le -\min(\frac{1}{2}\Delta_\Gamma, (1-s)\Delta_\Gamma + s\Delta_1) \le -\frac{1}{2}\min(\Delta_\Gamma, \Delta_1)$ uniformly in $(s, \boldsymbol{\theta}, L)$, separating $\sigma(\mathcal{L}_s^\perp)$ from $i\mathbb{R}$ uniformly. Lemma 2 yields $C(\mathcal{P}_1) = C(\mathcal{P}_0) = \dim(\mathcal{D}) C(P_{\mathcal{D}})$. Finally, for any normal jump $K_b$ with $K_b|_{\mathcal{D}} = 0$ and any $|\psi\rangle \in \mathcal{D}$, $\|K_b^\dagger|\psi\rangle\|_2^2 = \langle\psi|K_b K_b^\dagger|\psi\rangle = \langle\psi|K_b^\dagger K_b|\psi\rangle = \|K_b|\psi\rangle\|_2^2 = 0$, so $K_b^\dagger P_{\mathcal{D}} = 0$ and hence $P_{\mathcal{D}} K_b = 0$; therefore $K_b^\perp = Q_{\mathcal{D}} K_b Q_{\mathcal{D}} = K_b$ and $(K_b^\perp)^\dagger K_b^\perp - K_b^\perp (K_b^\perp)^\dagger = K_b^\dagger K_b - K_b K_b^\dagger = 0$, contributing zero to $\Gamma_\perp - \tilde{\Gamma}_\perp$. $\square$

---

## 4. Part B: Mechanisms Where Full $s=1$ Dynamics Diverges in Topology or Boundary Localization from $s=0$

We now identify **five distinct, rigorous breakdown mechanisms** strictly beyond block-triangular jump terms, each realized in an explicit local lattice model (including interacting many-body models) and verified to machine precision.

### 4.1 Mechanism B1: Bulk Chern-Number Reversal Driven by Non-Block-Triangular Loss–Gain Recycling (with Exact Critical $s_c = 1/\sqrt{3}$)

**Physical Mechanism.** In the no-jump generator $H_{\mathrm{eff}}$, fermionic loss and gain enter with **opposite** signs ($M_l - \tilde{M}_g$) due to canonical anticommutation $c c^\dagger = 1 - c^\dagger c$, whereas turning on the recycling term $s\mathcal{J}$ converts the damping matrix at $s=1$ to $M_l + \tilde{M}_g$ (Theorem A3). If the loss matrix $M_l(\mathbf{k})$ carries a topological Dirac texture while a purely on-site gain imbalance $\delta_g\sigma_z$ tunes the Dirac mass, the sign flip $-\delta_g \to +\delta_g$ between $s=0$ and $s=1$ drives a bulk topological phase transition across $s_c \in (0, 1)$, reversing the Chern number even when $H = 0$ and the spectrum is purely real at both endpoints!

**Explicit Local 2D Lattice Model.** On a $2\mathrm{D}$ square lattice with two orbitals $\alpha \in \{A, B\}$ per site $\mathbf{r}$, set $H = 0$ (or add Hubbard interaction $H = U\sum_{\mathbf{r}} n_{\mathbf{r},A} n_{\mathbf{r},B}$) and define $10$ strictly local nearest-neighbor/on-site loss operators per unit cell:
$$
\begin{aligned}
L_{\mathbf{r},1} &= \tfrac{1}{\sqrt{2}}(c_{\mathbf{r},A} - i c_{\mathbf{r}+\hat{x},B}), &
L_{\mathbf{r},2} &= \tfrac{1}{\sqrt{2}}(c_{\mathbf{r},A} + i c_{\mathbf{r}-\hat{x},B}), \\
L_{\mathbf{r},3} &= \tfrac{1}{\sqrt{2}}(c_{\mathbf{r},A} - c_{\mathbf{r}+\hat{y},B}), &
L_{\mathbf{r},4} &= \tfrac{1}{\sqrt{2}}(c_{\mathbf{r},A} + c_{\mathbf{r}-\hat{y},B}), \\
L_{\mathbf{r},5} &= \tfrac{1}{\sqrt{2}}(c_{\mathbf{r},A} - c_{\mathbf{r}+\hat{x},A}), &
L_{\mathbf{r},6} &= \tfrac{1}{\sqrt{2}}(c_{\mathbf{r},A} - c_{\mathbf{r}+\hat{y},A}), \\
L_{\mathbf{r},7} &= \tfrac{1}{\sqrt{2}}(c_{\mathbf{r},B} + c_{\mathbf{r}+\hat{x},B}), &
L_{\mathbf{r},8} &= \tfrac{1}{\sqrt{2}}(c_{\mathbf{r},B} + c_{\mathbf{r}+\hat{y},B}), \\
L_{\mathbf{r},9} &= \sqrt{2}\,c_{\mathbf{r},A}, &
L_{\mathbf{r},10} &= \sqrt{2}\,c_{\mathbf{r},B},
\end{aligned}
$$
together with $2$ strictly on-site sublattice-imbalanced gain operators:
$$
G_{\mathbf{r},A} = \sqrt{c_g + \delta_g}\,c_{\mathbf{r},A}^\dagger, \qquad G_{\mathbf{r},B} = \sqrt{c_g - \delta_g}\,c_{\mathbf{r},B}^\dagger \qquad (c_g = 2,\; \delta_g = 1.5).
$$
Direct Fourier algebra yields the exact positive definite Bloch matrices
$$
M_l(\mathbf{k}) = 6 I_2 + \sin k_x\,\sigma_x + \sin k_y\,\sigma_y - (\cos k_x + \cos k_y)\,\sigma_z \ge 4 I_2, \qquad \tilde{M}_g(\mathbf{k}) = \mathrm{diag}(3.5,\,0.5) = 2 I_2 + 1.5\,\sigma_z > 0.
$$

**Proposition B1 (Exact Chern Reversal at $s_c = 1/\sqrt{3}$ and Interaction Stability).**
1. *At $s = 0$:* $W_0(\mathbf{k}) = \mathrm{diag}\bigl(-\frac{1}{2}(M_l - \tilde{M}_g),\,+\frac{1}{2}(M_l - \tilde{M}_g)\bigr)$ has $M_l - \tilde{M}_g = 4 I_2 + \sin k_x\,\sigma_x + \sin k_y\,\sigma_y + (-1.5 - \cos k_x - \cos k_y)\sigma_z \ge 0.5 I_2$. Its isolated lowest band $\lambda_1(\mathbf{k}; 0)$ has uniform-in-$L$ gap $\Delta_0 = 0.5$ and exact Chern number **$C(\mathcal{P}_0) = +1$** (mass $m_0 = -1.5 \in (-2, 0)$).
2. *At $s = 1$:* By Theorem A3, the lower two bands of $W_1(\mathbf{k})$ are $-\frac{1}{2}(M_l + \tilde{M}_g) = -\frac{1}{2}\bigl[8 I_2 + \sin k_x\,\sigma_x + \sin k_y\,\sigma_y + (+1.5 - \cos k_x - \cos k_y)\sigma_z\bigr]$. The continuously tracked lowest band $\lambda_1(\mathbf{k}; 1)$ has uniform-in-$L$ gap $\Delta_1 = 0.5$ and exact Chern number **$C(\mathcal{P}_1) = -1$** (mass $m_1 = +1.5 \in (0, 2)$).
3. *Exact critical point:* At the two high-symmetry Dirac momenta $\mathbf{k} \in \{(0, \pi), (\pi, 0)\}$, $M_l = 6 I_2$ and $\tilde{M}_g = \mathrm{diag}(3.5, 0.5)$ are both diagonal in $\sigma_z$, so the lower two eigenvalues of $W_s(\mathbf{k})$ are explicitly
   $$
   \lambda_A(s) = -\frac{1}{2}\sqrt{(6 - 3.5)^2 + 4 s^2 (6)(3.5)} = -\frac{1}{2}\sqrt{6.25 + 84 s^2}, \qquad \lambda_B(s) = -\frac{1}{2}\sqrt{(6 - 0.5)^2 + 4 s^2 (6)(0.5)} = -\frac{1}{2}\sqrt{30.25 + 12 s^2}.
   $$
   They collide simultaneously at $(0, \pi)$ and $(\pi, 0)$ when $6.25 + 84 s_c^2 = 30.25 + 12 s_c^2$, i.e., at the exact critical jump strength
   $$
   s_c = \frac{1}{\sqrt{3}} \approx 0.57735027 \in (0, 1),
   $$
   transferring $\Delta C = -2$ between $\lambda_1$ and $\lambda_2$.
4. *Interacting robustness:* Adding a local Hubbard interaction $H = U\sum_{\mathbf{r}} n_{\mathbf{r},A} n_{\mathbf{r},B}$ opens no gap closure at $s=0$ or $s=1$ for $|U| \ll \Delta_0, \Delta_1$; exact diagonalization of the full $16$-dimensional many-body Liouvillian on the twisted unit-cell torus at $U = 0.25$ confirms that the slowest-decaying excitation band in $N_K - N_B = +1$ (corresponding to a single hole $N_a + N_d = 3 = 2M - 1$ obtained by removing $\lambda_1(W_s)$, carrying Chern number $-C(\lambda_1)$) retains $C(s=0) = -1$ and $C(s=1) = +1$ (gap $\ge 0.50$). (Replacing $m_l = 0, c_g = 2, \delta_g = 1.5$ by $m_l = 1, c_g = 2.5, \delta_g = 2$ — shifting $M_l$ by $+I_2$ to keep $M_l \ge 4I_2$ and both gain rates strictly positive — yields $m_0 = -1, m_1 = +3$, giving a topological-to-trivial transition $C(\mathcal{P}_0) = +1 \to C(\mathcal{P}_1) = 0$.) $\square$

---

### 4.2 Mechanism B2: Line-Gap Type Transmutation via an Intermediate Liouvillian Exceptional-Ring Phase

**Physical Mechanism.** When coherent Hermitian topology competes with sublattice-imbalanced non-triangular loss and gain, cancellation in $M_l - \tilde{M}_g$ can render $H_{\mathrm{eff}}$ completely Hermitian-shifted (topological real-energy line gap) at $s = 0$, while constructive addition in $M_l + \tilde{M}_g$ at $s = 1$ pushes the imaginary sublattice mass above the Dirac radius, transmuting the real-energy line gap into a topologically trivial damping-rate line gap via an extended intermediate exceptional-ring phase (`arXiv:1706.07435`, `arXiv:1912.10048`).

**Explicit 2D Model and Exact Analytical Phase Boundaries.** Take the Qi–Wu–Zhang Chern insulator $h(\mathbf{k}) = \sin k_x\,\sigma_x + \sin k_y\,\sigma_y + (1 - \cos k_x - \cos k_y)\sigma_z$ (gap $\Delta_H = 2$) with on-site sublattice-imbalanced loss $M_l = \gamma_l I_2 + \delta\sigma_z$ and gain $\tilde{M}_g = \gamma_g I_2 + \delta\sigma_z$, setting $\gamma_l = 3.0$, $\gamma_g = 1.6$, $\delta = 1.5$ (all four rates $\gamma_{l,A}=4.5$, $\gamma_{l,B}=1.5$, $\gamma_{g,A}=3.1$, $\gamma_{g,B}=0.1$ strictly positive; $\Delta_\gamma := \gamma_l - \gamma_g = 1.4$).

**Proposition B2 (Exact Exceptional-Ring Interval $[s_{c1}, s_{c2}]$).**
1. *At $s = 0$:* $M_l - \tilde{M}_g = \Delta_\gamma I_2 = 1.4 I_2$, so $h_{\mathrm{eff}}(\mathbf{k}) = h(\mathbf{k}) - 0.7i I_2$ has an open real-energy (imaginary-$\lambda$) line gap of width $2$ and exact Chern number $C_{\mathrm{im}}(\mathcal{P}_0) = -1$ for the decaying valence band ($\mathrm{Re}\,\lambda < 0, \mathrm{Im}\,\lambda < 0$).
2. *At $s = 1$:* $M_l + \tilde{M}_g = 4.6 I_2 + 3.0\sigma_z$, giving $\mathcal{H}^{\mathrm{eff}}(\mathbf{k}) = \mathbf{d}(\mathbf{k})\cdot\boldsymbol{\sigma} - 1.5i\sigma_z - 2.3i I_2$. Along the zero-mass contour $d_z(\mathbf{k}) = 1 - \cos k_x - \cos k_y = 0$, $d_\perp(\mathbf{k}) := \sqrt{\sin^2 k_x + \sin^2 k_y} \in [1, \sqrt{3/2}] \approx [1, 1.2247] < 1.5$, so the real-energy gap is replaced by a damping-rate (real-$\lambda$) line gap (at least $2\sqrt{1.5^2 - 1.5} = \sqrt{3} \approx 1.7321$ along $d_z = 0$, and with global Brillouin-zone minimum $\min_{\mathbf{k}\in\mathbb{T}^2}\Delta_{\mathrm{re}}(\mathbf{k}) \approx 1.6291 > 0$ attained at $k_x = k_y \approx 1.1445$) with trivial Chern number $C_{\mathrm{re}}(\mathcal{P}_1) = 0$.
3. *Exact intermediate exceptional-ring phase:* On $d_z(\mathbf{k}) = 0$, rotating in the $(x, y)$ spin plane sets $h(\mathbf{k}) = d_\perp\sigma_x$. Reordering the basis as $(A_K, A_B, B_K, B_B)$ yields $W_s = \begin{pmatrix} G_A & -i d_\perp I_2 \\ -i d_\perp I_2 & G_B \end{pmatrix}$ with $G_\alpha = \begin{pmatrix} -\Delta_\gamma/2 & s\gamma_{g,\alpha} \\ s\gamma_{l,\alpha} & \Delta_\gamma/2 \end{pmatrix}$ ($\mathrm{Tr}\,G_\alpha = 0$, $\det G_\alpha = -\mu_\alpha^2 := -(\frac{\Delta_\gamma^2}{4} + s^2 \gamma_{l,\alpha}\gamma_{g,\alpha})$). Because $-i d_\perp I_2$ commutes with $G_A, G_B$, the exact characteristic polynomial is biquadratic:
   $$
   \lambda^4 + \bigl(2 d_\perp^2 - \mu_A^2 - \mu_B^2\bigr)\lambda^2 + \bigl(\mu_A^2\mu_B^2 + d_\perp^2\mathrm{Tr}(G_A G_B) + d_\perp^4\bigr) = 0,
   $$
   whose discriminant in $\lambda^2$ simplifies identically to
   $$
   \mathrm{Disc}(\lambda^2) = 4 s^4 \delta^2(\gamma_l + \gamma_g)^2 - 4 d_\perp^2\bigl(\Delta_\gamma^2 + 4 s^2\gamma_l\gamma_g\bigr).
   $$
   Exceptional points occur precisely where $\mathrm{Disc}(\lambda^2) = 0$, i.e., along the closed curve $d_z(\mathbf{k}) = 0$, $d_\perp(\mathbf{k}) = s^2\delta(\gamma_l+\gamma_g)/\sqrt{\Delta_\gamma^2 + 4s^2\gamma_l\gamma_g}$, which exists across the exact interval $s \in [s_{c1}, s_{c2}]$ determined by $d_\perp \in [1, \sqrt{3/2}]$:
   $$
   s_{c}(d_\perp) = \left[\frac{2 d_\perp^2\gamma_l\gamma_g + d_\perp\sqrt{4 d_\perp^2\gamma_l^2\gamma_g^2 + \delta^2(\gamma_l+\gamma_g)^2\Delta_\gamma^2}}{\delta^2(\gamma_l+\gamma_g)^2}\right]^{1/2} \implies s_{c1} = 0.6983484, \quad s_{c2} = 0.8330104. \qquad \square
   $$

---

### 4.3 Mechanism B3: Jump-Induced Interacting Liouvillian Skin Effect Absent in $H_{\mathrm{eff}}$ (Quantum ASEP + Hubbard Interactions)

**Physical Mechanism.** Even when $H_{\mathrm{eff}}$ is completely Hermitian-shifted or strictly inversion-symmetric — possessing **identically zero** point-gap winding $W(H_{\mathrm{eff}}) = 0$ and zero non-Hermitian skin effect at $s = 0$ — non-block-triangular directional jump operators can generate genuine non-Hermitian point-gap topology and macroscopic **Liouvillian skin localization** at $s = 1$ in both non-interacting and **strongly interacting** many-body lattice systems!

**Explicit Interacting 1D Model (Quantum ASEP + Hubbard Repulsion).** Consider spinless fermions on a $1\mathrm{D}$ chain of length $L$ with reciprocal hopping, nearest-neighbor Hubbard interaction $V$, and strong-$U(1)$ asymmetric incoherent hopping jumps:
$$
H = t\sum_j \bigl(c_{j+1}^\dagger c_j + c_j^\dagger c_{j+1}\bigr) + V\sum_j n_j n_{j+1}, \qquad J_j^{(R)} = \sqrt{\gamma_R}\,c_{j+1}^\dagger c_j, \qquad J_j^{(L)} = \sqrt{\gamma_L}\,c_j^\dagger c_{j+1} \qquad (\gamma_R > \gamma_L > 0).
$$

**Proposition B3 (Zero Skin Effect in $H_{\mathrm{eff}}$ vs. Macroscopic Many-Body Liouvillian Skin Effect in $\mathcal{L}_1$).**
1. *Exact $s = 0$ inversion symmetry and trivial point-gap topology:* Under periodic boundary conditions (PBC),
   $$
   \Gamma_{\mathrm{PBC}} = \sum_{j=1}^L \Bigl(\gamma_R\,n_j(1 - n_{j+1}) + \gamma_L\,n_{j+1}(1 - n_j)\Bigr) = (\gamma_R + \gamma_L)N - (\gamma_R + \gamma_L)\sum_{j=1}^L n_j n_{j+1},
   $$
   depends **only** on the symmetric sum $\gamma_R + \gamma_L$, completely independent of the directional bias $\gamma_R - \gamma_L$! Hence for every particle number $N \ge 1$, interaction strength $V$, and length $L$,
   $$
   H_{\mathrm{eff}}^{\mathrm{PBC}} = t\sum_j (c_{j+1}^\dagger c_j + \mathrm{h.c.}) + \left(V + \frac{i}{2}(\gamma_R + \gamma_L)\right)\sum_j n_j n_{j+1} - \frac{i}{2}(\gamma_R + \gamma_L)N
   $$
   commutes identically with spatial inversion $I_{\mathrm{inv}}: j \mapsto L + 1 - j$ ($[I_{\mathrm{inv}}, H_{\mathrm{eff}}^{\mathrm{PBC}}] = 0$). In particular:
   - for $N = 1$, $H_{\mathrm{eff}}^{\mathrm{PBC}}$ is Hermitian up to a scalar shift $-\frac{i}{2}(\gamma_R + \gamma_L)I$;
   - for all $N \ge 1$, the twisted-boundary spectrum satisfies $\sigma(H_{\mathrm{eff}}(\theta)) = \sigma(H_{\mathrm{eff}}(-\theta))$, forcing the point-gap winding number $W(H_{\mathrm{eff}}) = 0$ identically and ruling out any bulk non-Hermitian skin effect under open boundary conditions (OBC).
2. *Jump-induced point-gap winding and Liouvillian skin localization at $s = 1$:*
   - In the incoherent limit $t = 0$, the diagonal population subspace $\rho = \sum_{\mathbf{n}} p_{\mathbf{n}}|\mathbf{n}\rangle\langle\mathbf{n}|$ decouples exactly into the Asymmetric Simple Exclusion Process (ASEP). For $N = 1$, $\mathcal{L}_s|_{\mathrm{diag}}$ is the exact Hatano–Nelson generator with Bloch eigenvalues $\lambda_{\mathrm{diag}}(k; s) = s(\gamma_R e^{-ik} + \gamma_L e^{ik}) - (\gamma_R + \gamma_L)$: completely flat and trivial ($W = 0$) at $s = 0$, but tracing a non-degenerate ellipse with winding $|W(\mathcal{L}_s)| = 1$ for every $s \in (0, 1]$, which collapses completely onto the real interval $[-(\sqrt{\gamma_R}+\sqrt{\gamma_L})^2, -(\sqrt{\gamma_R}-\sqrt{\gamma_L})^2] \cup \{0\}$ under OBC with every eigenmode exponentially localized at the right edge ($\xi = 1/\ln(\gamma_R/\gamma_L)$)!
   - For $t \ne 0$ and Hubbard repulsion $V \ne 0$ (Check 8A: $t = 0.4, V = 1.0, \gamma_R = 2.0, \gamma_L = 0.4$), at $s = 0$ the OBC eigenstates of $H_{\mathrm{eff}}$ remain symmetrically distributed ($\langle x\rangle/L = 0.5595$ vs midpoint $0.5500$ for $L=10, N=1$; $0.5883$ vs $0.5833$ for $L=6, N=2$), whereas at $s = 1$ the full interacting Liouvillian exhibits macroscopic right-edge skin localization: $\langle x\rangle_{\mathrm{NESS}}/L = 0.9634$ for $L=10, N=1$, and $\langle x\rangle_{\mathrm{NESS}}/L = 0.8774$ for interacting $L=6, N=2$ (near the Pauli-exclusion maximum $11/12 \approx 0.9167$), forming a many-body Fermi-sea boundary domain wall ($\langle n_5\rangle = 0.7605, \langle n_6\rangle = 0.9348$). $\square$

*Connection to Quadratic Systems (`arXiv:1904.08432`, `arXiv:2507.07187`).* An analogous jump-induced skin effect occurs in quadratic chains with $L_j = \sqrt{\gamma}(c_j - ic_{j+1})$ and $G_j = \sqrt{\gamma}(c_j^\dagger + ic_{j+1}^\dagger)$: at $s=0$, $h_{\mathrm{eff}}(k) = 2t\cos k$ is purely Hermitian ($W = 0$), whereas at $s=1$, $\mathcal{H}^{\mathrm{eff}}(k) = 2t\cos k + 2i\gamma\sin k - 2i\gamma$ carries $|W| = 1$ and macroscopic Liouvillian skin localization.

---

### 4.4 Mechanism B4: Continuous Skin-Effect Reversal and Complete Suppression Along $s \in [0, 1]$

**Physical Mechanism & Prior Attribution.** The skin-effect reversal between postselected ($s = 0$) and full Lindbladian ($s = 1$) dynamics in the 1D non-block-triangular Hatano–Nelson chain, driven by the balance of chiral loss and gain, was already established by Chaduteau, Lee, and Schindler (`arXiv:2507.07187`, abstract and Lindbladian Hatano–Nelson model). What Mechanism B4 adds beyond `arXiv:2507.07187` is the **continuous third-quantized interpolation across $s \in [0, 1]$** (using uniform on-site loss $\gamma_0$ to isolate the two branches of $W_0(k)$ at $s = 0$ so $m_l(k) > \tilde{m}_g(k)$ everywhere on $\mathbb{T}^1$, eliminating $s=0$ branch intersections) together with the **exact closed-form critical recycling threshold $s_c$** separating survival ($s_c > 1$), complete skin suppression ($s_c = 1$), and skin-effect reversal ($s_c \in (0, 1)$).

**Explicit 1D Model and Exact Critical Threshold.** Take $H = t\sum_j (c_{j+1}^\dagger c_j + \mathrm{h.c.})$ with on-site loss $L_j^{(0)} = \sqrt{\gamma_0}\,c_j$, chiral loss $L_j = \sqrt{\gamma_l}(c_j - ic_{j+1})$, and chiral gain $G_j = \sqrt{\gamma_g}(c_j^\dagger - ic_{j+1}^\dagger)$ (under the Fourier convention $c_j = L^{-1/2}\sum_k e^{-ikj} c_k$, choosing $\gamma_0 > 4\gamma_g$ so $m_l(k) = \gamma_0 + 2\gamma_l(1 - \sin k) > 2\gamma_g(1 + \sin k) = \tilde{m}_g(k)$ for all $k$). By Theorem A3, the isolated lower-$\mathrm{Re}$ branch of $W_s(k)$ is
$$
\lambda_-(k; s) = -2it\cos k - \frac{1}{2}\sqrt{\bigl(m_l(k) - \tilde{m}_g(k)\bigr)^2 + 4 s^2\,m_l(k)\,\tilde{m}_g(k)}.
$$

**Proposition B4 (Exact Point-Gap Closing Threshold $s_c$ for Reversal and Suppression).** *Writing $Q(u; s) := (m_l - \tilde{m}_g)^2 + 4 s^2 m_l\tilde{m}_g$ as a quadratic polynomial in $u = \sin k$, its odd part $Q(u; s) - Q(-u; s) = 2\bigl[8 s^2\gamma_0\gamma_g - 4(\gamma_l + \gamma_g)(\gamma_0 + 2(\gamma_l - \gamma_g))\bigr]u$ vanishes identically for all $k \in \mathbb{T}^1$ (collapsing the entire Bloch loop onto a zero-area double-covered arc since $\mathrm{Im}\,\lambda_-(k; s) = -2t\cos k$ is even in $k$) precisely at*
$$
s_c = \sqrt{\frac{(\gamma_l + \gamma_g)\bigl(\gamma_0 + 2(\gamma_l - \gamma_g)\bigr)}{2\gamma_0\gamma_g}}.
$$
- *Survival condition:* The $s=0$ point gap and right-edge skin localization ($\nu = +1$) survive to $s=1$ iff $s_c > 1 \iff \gamma_l > \gamma_g$.
- *Complete suppression ($\gamma_l = \gamma_g$):* Here $s_c = 1$ identically (e.g., $\gamma_0=10, \gamma_l=\gamma_g=1$): $H_{\mathrm{eff}}$ has $\nu(0) = +1$ and right-edge skin localization ($\langle x\rangle_{\mathrm{OBC}}/L = 1.000$ at $L=32$), while $\mathcal{L}_1$ has $\nu(1) = 0$ and completely delocalized OBC modes ($\langle x\rangle_{\mathrm{OBC}}/L = 0.5156$).
- *Complete reversal ($\gamma_g > \gamma_l$):* Here $s_c \in (0, 1)$ (e.g., $\gamma_0 = 10, \gamma_l = 1, \gamma_g = 2 \implies s_c = \sqrt{3/5} \approx 0.774597$): $\nu(s)$ switches from $+1$ ($s < s_c$, right-edge localization $\langle x\rangle/L = 0.9874$ at $s=0$) through $0$ ($s = s_c$, delocalized $\langle x\rangle/L = 0.5123$) to $-1$ ($s > s_c$, **left-edge** localization $\langle x\rangle/L = 0.0664$ at $s=1$). $\square$

---

### 4.5 Mechanism B5: Tightness — Unital Dephasing Gap Collapse at $s=1$ and Extensive-Volume $O(\gamma L)$ Breakdown

Two sharp no-go mechanisms demonstrate that the structural conditions of Part A (Theorems A1–A4) cannot be casually weakened:

1. **Mechanism B5(i) — Unital / Self-Adjoint Dephasing Gap Collapse Right at $s = 1$ (Tightness of Theorem A4).** Suppose $J_a = J_a^\dagger$ (pure self-adjoint / projective dephasing jumps with zero pumping into the dark topological manifold $\mathcal{D}$, so $\Gamma_\perp - \tilde{\Gamma}_\perp = 0$ in Theorem A4). Even if $\Gamma_\perp \ge \Delta_\Gamma Q_{\mathcal{D}} > 0$ isolates $\mathcal{V}_{\mathrm{dark}} = \mathcal{D}\otimes\mathcal{D}^*$ by a uniform gap $\Delta_\Gamma > 0$ at $s = 0$, unitality $\mathcal{L}_1(I) = 0$ together with $\mathcal{L}_1(P_{\mathcal{D}}) = 0$ forces the orthogonal operator $Q_{\mathcal{D}} = I - P_{\mathcal{D}} \in \mathcal{D}^\perp \otimes \mathcal{D}^{\perp *}$ to be an exact steady state ($\lambda = 0$) of $\mathcal{L}_1$ at $\boldsymbol{\theta} = \mathbf{0}$. Indeed, $\mathcal{L}_s(Q_{\mathcal{D}}) = -(1-s)\Gamma_\perp$ whenever $[H, P_{\mathcal{D}}]=0$, so $\mathcal{L}_1(Q_{\mathcal{D}}) = 0$ is an exact zero mode at $s = 1$ (with Hilbert–Schmidt Rayleigh quotient $\langle\!\langle Q_{\mathcal{D}} | \mathcal{L}_s^\perp | Q_{\mathcal{D}}\rangle\!\rangle / \|Q_{\mathcal{D}}\|_2^2 = -(1-s)\mathrm{Tr}(\Gamma_\perp)/\mathrm{Tr}(Q_{\mathcal{D}}) \to 0$ as $s \to 1^-$), closing the gap to $\mathcal{V}_{\mathrm{dark}}$ precisely at $s = 1$. Thus the strictly positive pumping inequality $\Gamma_\perp - \tilde{\Gamma}_\perp \ge \Delta_1 Q_{\mathcal{D}}$ in Theorem A4 is tight.
2. **Mechanism B5(ii) — Extensive-Volume $O(\gamma L)$ Spectral Flow Breakdown (Tightness of Uniform-in-$L$ Hypotheses).** Whenever $\Gamma = \sum_a J_a^\dagger J_a \ge c|\Lambda|I$ with $c > 0$ (e.g., uniform site-wise spin-flip $J_j^\pm = \sqrt{\gamma}\sigma_j^\pm$ on a chain of $L$ qubits with $H = \frac{\Delta}{2}\sum_j \sigma_j^z$, giving $\Gamma = \gamma L I$), Lemma 1 forces every eigenvalue of $\mathcal{L}_0$ to satisfy $\mathrm{Re}\,\lambda^{(0)} \le -\gamma L \to -\infty$, whereas trace preservation forces $0 \in \sigma(\mathcal{L}_1)$ at $s = 1$. Explicitly, for the qubit chain $\mathrm{Re}\,\sigma(\mathcal{L}_0) = \{-\gamma L\}$ while $\mathrm{Re}\,\sigma(\mathcal{L}_1) = \{-\gamma m : m = 0, 1, \dots, 2L\}$ spans $[-2\gamma L, 0]$. For *any* fixed $\gamma > 0$, once $2\gamma L > \Delta$, eigenvalues traverse an extensive distance $O(\gamma L)$ and sweep across any fixed-$O(1)$ contour in the complex plane. Therefore, mere smallness of the local jump rate $\gamma \ll \Delta$ never guarantees survival from $s = 0$ to $s = 1$ as $L \to \infty$; structural decoupling, bounded excitation number, Bloch quasiparticle reduction, or frustration-free pumping dissipativity (Theorems A1–A4) is essential.

---

## 5. Summary of Independent Numerical Verification (`verify_all.py`)

All lemmas, survival theorems (Part A), and breakdown mechanisms (Part B) are verified to machine precision by the standalone script `verify_all.py` (archived output in `verification_output.txt`), summarized below:

- **Check 1 (Lemma 1):** On a $3$-site interacting Ket-twisted fermion ring with non-triangular jumps, $\max\mathrm{Re}\,\sigma(\mathcal{L}_s(\theta)) \le -\frac{1-s}{2}(\gamma_K+\gamma_B)$ and trace-norm contraction $\|e^{0.4\mathcal{L}_s(\theta)}\|_{1\to 1} \le e^{-0.2(1-s)(\gamma_K+\gamma_B)}$ verified across $s \in \{0, 0.35, 0.70, 1.0\}$.
- **Check 2 (Lemma 2):** On a $3\times 3$ Chern model containing an exact $2\times 2$ Jordan block ($\|(M-\lambda)P\| = 0.8000$, $\|(M-\lambda)^2 P\| = 5.38\times 10^{-33}$), the smooth orthogonalization $P_{\mathrm{orth}}$ and idempotent homotopy $\mathcal{P}_t$ hold to $< 4\times 10^{-16}$, giving exact integer $C(\mathcal{P}) = -1.000000000000$.
- **Check 3 (Theorem A3 Exact Third Quantization):** Across all $4^3 = 64$ many-body eigenvalues of a random complex $(h, L, G)$ fermion model at $s \in \{0, 0.3, 0.7, 1.0\}$, $\max|\sigma(\mathcal{L}_s) - \sigma_{\mathrm{recon}}(W_s)| \le 2.3\times 10^{-13}$, and $T W_1 T^{-1}$ matches block-lower-triangular form to $< 8\times 10^{-16}$.
- **Check 4 (Theorems A1 & A2):** On the interacting $2\mathrm{D}$ Harper–Hofstadter Hubbard lattice ($\phi = 1/3, V = 0.25$) with non-block-triangular dephasing + asymmetric bidirectional hopping across $3\times 2$, $3\times 3$, and $3\times 4$ lattices, $\|\mathcal{J}|_{\mathcal{B}_{2,1}}\|_{2\to 2} = 0.1800 \le 0.2546$ stays $L$-independent, $\eta_{\mathrm{Kato}} \le 0.1141 < 1$, eigenvalues shift nontrivially with $s$, and Ket-twisted Chern numbers remain exact integers $C(\mathcal{B}_{2,0}) = +1, C(\mathcal{B}_{2,1}) = +2$ ($3\times 2$) and $C(\mathcal{B}_{2,0}) = +2, C(\mathcal{B}_{2,1}) = +6$ ($3\times 3$) for all $s \in \{0, 0.5, 1\}$.
- **Check 5 (Theorem A3 Survival Regimes):** Both coherence-dominated ($\|D_s\|_2 < \Delta_H/2$, $C = +2$ for valence pair) and strong-dissipation imbalance ($\gamma_l = 6, \gamma_g = 2 \gg \Delta_H$, $C = +1$ for single isolated NMM band) regimes preserve spectral gaps and exact Chern numbers across $s \in \{0, 0.5, 1\}$.
- **Check 6 (Theorem A4 & Mechanism B5(i)):** With pumping $g_p = 1.0$ and huge normal non-triangular jumps $g_d = 10.0$, $\Delta_1 = 1.0$, $\max\mathrm{Re}\,\sigma(\mathcal{L}_s^\perp) \le -1.0 \le -0.5$, and $C(\mathcal{P}_s) = +1.000000$ for all $s \in [0, 1]$; setting $g_p = 0.0$ causes exact unital gap closure ($\max\mathrm{Re} = 0.00 \times 10^0$) right at $s = 1$.
- **Check 7 (Mechanisms B1 & B2):** Local $10$-jump reconstruction matches $M_l(\mathbf{k})$ to $1.84\times 10^{-15}$; B1 reverses $C: +1 \to -1$ across exact $s_c = 1/\sqrt{3}$ ($\text{gap} = 0.000\times 10^0$), persisting at Hubbard $U = 0.25$ in the $16$-dim many-body Liouvillian ($C: -1 \to +1$ on the slowest-decaying $N_K-N_B=+1$ hole band); B2 matches exact EP-ring endpoints $s_{c1} = 0.6983484, s_{c2} = 0.8330104$ ($|\lambda_1-\lambda_2| < 7\times 10^{-8}$) and transmutes $C_{\mathrm{im}}(0) = -1$ into $C_{\mathrm{re}}(1) = 0$.
- **Check 8 (Mechanisms B3, B4, B5(ii)):** Interacting Quantum ASEP ($L=10, N=1$ and $L=6, N=2, V=1.0$) satisfies $\|[I_{\mathrm{inv}}, H_{\mathrm{eff}}^{\mathrm{PBC}}]\| = 0$, symmetric $H_{\mathrm{eff}}$ OBC eigenstates at $s=0$, and macroscopic right-edge skin localization ($\langle x\rangle_{\mathrm{NESS}}/L = 0.9634$ and $0.8774$ with Pauli domain wall) at $s=1$; B4 verifies skin reversal at $s_c = \sqrt{3/5}$ ($\nu: +1 \to 0 \to -1$, OBC $\langle x\rangle/L: 0.9874 \to 0.5123 \to 0.0664$) and suppression at $s_c = 1$ ($\nu: +1 \to 0$, OBC $\langle x\rangle/L: 1.0000 \to 0.5156$); B5(ii) verifies extensive $O(\gamma L)$ spectral flow.
