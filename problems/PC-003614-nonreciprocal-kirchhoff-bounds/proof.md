# Material- and Volume-Constrained Bounds on Nonreciprocal Absorptivity, Emissivity, and Kirchhoff-Law Contrast (`PC-003614`)

## Executive Summary & Main Results

**Question (`PC-003614`, open question posed in Miller & Monticone, arXiv:2605.24738, Sec. 4):**
At fixed angular frequency $`\omega = c k_0`$, enclose an isothermal, linear, time-invariant (LTI) passive emitter in a specified design region $`\Omega \subset \mathbb{R}^3`$ of volume $`V = |\Omega|`$, with allowed local constitutive tensors $`\chi(\mathbf{r}) \in \{0\} \cup \mathcal{X}`$ (including nonreciprocal parts and material loss). Let $`S`$ map a complete power-orthonormal set of incoming radiation channels to their time-reversed outgoing partners, including every radiative loss channel. For a prescribed channel $`i`$, let $`a_i = (I - S^\dagger S)_{ii}`$ and $`e_i = (I - S S^\dagger)_{ii}`$. Do Maxwell's equations and the specified material and volume constraints restrict the jointly attainable pairs $`(a_i, e_i)`$ beyond the passivity-only constraints, and what quantitative bounds govern $`a_i`$, $`e_i`$, and $`|e_i - a_i|`$?

**Answer: YES — strictly, universally, and quantitatively.**
Whereas passivity alone ($`\|S\|_{\mathrm{op}} \le 1`$) permits the **entire unit square** $`(a_i, e_i) \in [0, 1]^2`$ and maximal Kirchhoff-law contrast $`\max|e_i - a_i| = 1`$ whenever the radiation Hilbert space has dimension $`N \ge 2`$ (in particular $`N = \infty`$ in 3D free space), macroscopic Maxwell's equations combined with local constitutive constraints $`\chi(\mathbf{r}) \in \{0\} \cup \mathcal{X}`$ and finite design volume $`V`$ strictly restrict the jointly attainable pairs $`(a_i, e_i)`$ via **four interlocking quantitative mechanisms**, summarized in Theorems 1–4 below:

1. **Exact Material-Nonreciprocity Joint Envelope (Theorem 2 — Valid at ALL Volumes $`V \in (0, \infty]`$ and Under Arbitrary Lossless Reciprocal Structuring):**
   Define the dimensionless local **nonreciprocity-to-loss index** of any strictly passive $`6\times 6`$ bianisotropic (or $`3\times 3`$ electric) susceptibility tensor $`\chi`$ (with Lorentz-reciprocity adjoint $`\chi^{\mathcal{R}} := \mathcal{P}\chi^T\mathcal{P}`$, $`\mathcal{P} = \operatorname{diag}(I_3, -I_3)`$, and dissipative part $`\operatorname{Asym}\chi := (\chi - \chi^\dagger)/(2i) \succ 0`$):

   ```math
   \gamma(\chi) := \frac{1}{2}\Bigl\|(\operatorname{Asym}\chi^{\mathcal{R}})^{-1/2}\bigl(\chi - \chi^{\mathcal{R}}\bigr)(\operatorname{Asym}\chi)^{-1/2}\Bigr\|_{\mathrm{op}} = \frac{1}{2}\Bigl\|(\operatorname{Asym}\xi^{\mathcal{R}})^{-1/2}\bigl(\xi - \xi^{\mathcal{R}}\bigr)(\operatorname{Asym}\xi)^{-1/2}\Bigr\|_{\mathrm{op}},
   ```

   where $`\xi := -\chi^{-1}`$ (exact $`\chi \leftrightarrow \xi`$ invariance proved in Lemma 2). Let $`\gamma_{\max} := \sup_{\chi \in \mathcal{X}} \gamma(\chi)`$. Then **every** emitter with $`\chi(\mathbf{r}) \in \{0\} \cup \mathcal{X}`$ — of arbitrary geometry, arbitrary volume $`V`$, in any channel basis, and even supplemented by arbitrary lossless reciprocal mirrors, cavities, or metamaterials — obeys the strictly convex universal joint bound

   ```math
   \sqrt{(1 - a_i)(1 - e_i)} + \sqrt{1 + \gamma_{\max}^2}\,\sqrt{a_i e_i} \ge 1,
   ```

   equivalently $`e_-(a_i) \le e_i \le \min(1, e_+(a_i))`$ with algebraic boundary curves

   ```math
   e_\mp(a) := a\,\frac{\bigl(\sqrt{1 + \gamma_{\max}^2} \mp \gamma_{\max}\sqrt{1 - a}\bigr)^2}{\bigl(1 + \gamma_{\max}^2 a\bigr)^2}.
   ```

   Consequently, the Kirchhoff-law contrast is strictly bounded at **all volumes** by the exact closed-form ceiling

   ```math
   |e_i - a_i| \le \Delta_{\max}(\gamma_{\max}) := \frac{2\sqrt{2 s^* - 1}}{1 + s^*} < 1, \qquad s^* := \frac{\sqrt{(1 + \gamma_{\max}^2)(9 + \gamma_{\max}^2)} - (1 + \gamma_{\max}^2)}{4} \in \left[\tfrac{1}{2}, 1\right),
   ```

   with small- and large-nonreciprocity asymptotics $`\Delta_{\max}(\gamma) = \frac{4}{3\sqrt{3}}\gamma - \frac{4}{9\sqrt{3}}\gamma^3 + O(\gamma^5)`$ as $`\gamma \to 0`$ and $`\Delta_{\max}(\gamma) = 1 - \gamma^{-2} + 2\gamma^{-4} + O(\gamma^{-6})`$ as $`\gamma \to \infty`$. At $`\gamma = 1`$, $`s^* = (\sqrt{5}-1)/2`$ (the inverse golden ratio) and $`\Delta_{\max}(1) = (\sqrt{5}-1)\sqrt{\sqrt{5}-2} \approx 0.6005662120`$.
   - For a general gyrotropic medium $`\chi_{ee} = \chi_\perp I_\perp + i g J_\perp \oplus \chi_\parallel`$ with complex off-diagonal $`g = g' + i g''`$, $`\gamma(\chi) = |g| / \sqrt{(\chi''_\perp)^2 - (g'')^2}`$.
   - For a **magnetized Drude plasma** (e.g., n-doped InAs under static bias $`B_0`$), $`\gamma(\chi) \equiv \omega_c \tau = \omega_c / \Gamma`$ is **identically independent of frequency $`\omega`$ and plasma frequency $`\omega_p`$**.
   - **Exact Sharpness (Theorem 2B):** Every point on the boundary curve $`\sqrt{(1-a)(1-e)} + \sqrt{1+\gamma^2}\sqrt{ae} = 1`$, including the exact peak $`\Delta_{\max}(\gamma)`$, is **saturated with exact equality** by a single subwavelength gyrotropic sphere in the circularly polarized $`\mathrm{TM}_{1,+}`$ vector spherical wave (VSW) channel along the resonance circle $`u^2 + s^2 = 1 + \gamma^2`$.

2. **Exact Material- and Volume-Constrained Ceilings on $`a_i`$, $`e_i`$, and Combined Contrast $`\Delta_{\mathrm{mv}}`$ (Theorem 1 & Corollaries 1.1, 2.1):**
   Let $`\zeta := \sup_{\chi \in \mathcal{X}} \|(\operatorname{Asym}(-\chi^{-1}))^{-1}\|_{\mathrm{op}}`$ be the maximal material absorption figure of merit (for scalar $`\chi`$, $`\zeta = |\chi|^2/\operatorname{Im}\chi`$), and let $`\mathbf{v}_i`$ be the power-normalized regular incident field of channel $`i`$ on $`\Omega`$, with coupling norm $`\rho_i := \|\mathbf{v}_i\|_{L^2(\Omega)}^2 \le \lambda_{\max}(\operatorname{Asym}\Gamma_0|_{\Omega}) \le \frac{k_0^3 V}{6\pi}`$ (universal for arbitrary 3D region $`\Omega`$ of volume $`V`$ and both electric-only and full 6-component bianisotropic media!). Defining the channel-weighted material-volume couplings

   ```math
   \eta_i := \int_\Omega \sup_{\chi \in \mathcal{X}} \Bigl[\mathbf{v}_i(\mathbf{r})^\dagger \bigl(\operatorname{Asym}(-\chi^{-1})\bigr)^{-1} \mathbf{v}_i(\mathbf{r})\Bigr]\,d^3\mathbf{r} \le \frac{\zeta k_0^3 V}{6\pi}, \qquad \tilde{\eta}_i := \int_\Omega \sup_{\chi \in \mathcal{X}} \Bigl[\mathbf{v}_i(\mathbf{r})^\dagger \bigl(\operatorname{Asym}(-\chi^{\mathcal{R},-1})\bigr)^{-1} \mathbf{v}_i(\mathbf{r})\Bigr]\,d^3\mathbf{r} \le \frac{\zeta k_0^3 V}{6\pi},
   ```

   every passive emitter inside $`\Omega`$ satisfies

   ```math
   a_i \le B(\eta_i) \le B\!\left(\frac{\zeta k_0^3 V}{6\pi}\right), \qquad e_i \le B(\tilde{\eta}_i) \le B\!\left(\frac{\zeta k_0^3 V}{6\pi}\right), \qquad B(\eta) := \begin{cases} \dfrac{4\eta}{(1 + \eta)^2}, & \eta < 1, \\ 1, & \eta \ge 1. \end{cases}
   ```

   In particular, unity absorptivity or emissivity ($`a_i = 1`$ or $`e_i = 1`$) requires the universal minimum volume $`V \ge V_{\min} = \frac{6\pi}{\zeta k_0^3} = \frac{3\lambda^3}{4\pi^2 \zeta}`$, and $`B(\eta_i)`$ is **saturated with equality** by a resonant subwavelength sphere for every $`\eta_i \in (0, 1]`$. Intersecting Theorem 1 and Theorem 2 yields the closed-form volume- and material-constrained contrast bound

   ```math
   a_i - e_i \le \Delta_{\mathrm{mv}}\bigl(B(\eta_i), \gamma_{\max}\bigr), \qquad e_i - a_i \le \Delta_{\mathrm{mv}}\bigl(B(\tilde{\eta}_i), \gamma_{\max}\bigr),
   ```

   which also tightens the multi-channel majorization spectrum of Guo & Fan (PRL 2023) and the nonreciprocal total thermal-emission trace $`\sum_i a_i = \sum_i e_i \le \sum_n B(\zeta \rho_n)`$ (Corollary 1.1).

3. **Channel Time-Reversal Symmetry & Quadratic Volume Scaling $`O((k_0^3 V)^2)`$ (Theorem 3):**
   Let $`\tau_i := |\langle \mathcal{T}\mathbf{v}_i | \mathbf{v}_i \rangle| / \|\mathbf{v}_i\|^2 \in [0, 1]`$ measure the channel's self-time-reversal overlap on $`\Omega`$. The extinction contrast obeys $`|\mathrm{ext}_i - \widetilde{\mathrm{ext}}_i| \le 4\gamma_{\max}\zeta \rho_i \sqrt{1 - \tau_i^2}`$. For **self-time-reversed channels** ($`\tau_i = 1`$, e.g., real standing linear VSWs), $`\mathrm{ext}_i = \widetilde{\mathrm{ext}}_i`$ identically and $`e_i - a_i = s_i - \tilde{s}_i`$ is purely radiative, giving strictly stronger quadratic volume suppression:

   ```math
   e_i - a_i \le \lambda_{\max} a_i - \bigl(1 - \sqrt{1 - e_i}\bigr)^2, \qquad |e_i - a_i| \le 2\sqrt{\lambda_{\max}}\bigl(\sqrt{a_i} + \sqrt{e_i}\bigr)\min\!\left\{\sqrt{2\sqrt{1+\gamma_{\max}^2}\sqrt{a_i e_i} - a_i - e_i},\; 2\sqrt{\lambda_{\max}}\,\gamma_{\max}\sqrt{\min(a_i, e_i)}\right\},
   ```

   with $`\lambda_{\max} \le \frac{\zeta k_0^3 V}{6\pi}`$, yielding $`|e_i - a_i| = O\bigl(\min(1, \gamma_{\max})(\zeta k_0^3 V)^2\bigr)`$ as $`V \to 0`$ (contrast with the tight $`O(k_0^3 V)`$ scaling for circular channels $`\tau_i = 0`$!). A $`45^\circ`$-tilted subwavelength gyrotropic ellipsoid witnesses exact $`\Theta((k_0^3 V)^2)`$ saturation in the linear self-TR basis.

4. **Reactive-Power Tightening & Universal 10-Variable Coupled Two-Scenario Dual SDP Hierarchy (Theorem 4):**
   For subwavelength non-resonant dielectrics where $`R_1 := -\operatorname{Sym}(\Gamma_0 + \xi) \succ 0`$, reactive-power conservation yields the closed-form bound $`a_i \le 4\lambda_{\max}(R_1^{-1/2} (\operatorname{Asym}\xi) R_1^{-1/2}) \langle \mathbf{v}_i | R_1^{-1} | \mathbf{v}_i \rangle \lesssim \frac{2}{3\pi}\chi'' k_0^3 V`$, tightening optical-theorem-only bounds by $`4\text{--}5`$ orders of magnitude when $`\chi'' \ll \chi'`$. Combining all global real + reactive self and cross-correlation constraints (Shim–Kuang–Lin–Miller, arXiv:2112.10816) with the exact diagonal reciprocity constraint $`\langle \tilde{\mathbf{v}}_i | (\phi_1 - \phi_2) \rangle = 0`$ yields a 10-real-variable Cholesky-certified convex dual SDP upper bound on every support functional $`c_a a_i + c_e e_i`$, tightening hierarchically under local subdomain projections $`\mathbb{D}_k`$.

---

## 1. Passivity-Only Baseline

**Proposition 1 (Passivity-Only Feasible Region).**
*Let $`S`$ be a bounded linear scattering operator on a radiation Hilbert space $`\mathcal{H}_{\mathrm{rad}}`$ of dimension $`N`$ satisfying passivity $`I - S^\dagger S \succeq 0`$ (equivalently $`\|S\|_{\mathrm{op}} \le 1`$, $`I - S S^\dagger \succeq 0`$). Fix a channel index $`i`$.*
- *If $`N = 1`$, passivity forces $`a_1 = e_1 = 1 - |S_{11}|^2 \in [0, 1]`$, so $`|e_1 - a_1| = 0`$.*
- *If $`N \ge 2`$ (in particular $`N = \infty`$ in 3D free space), the set of pairs $`(a_i, e_i) = \bigl((I - S^\dagger S)_{ii},\, (I - S S^\dagger)_{ii}\bigr)`$ attainable over all passive operators $`S`$ is the **entire unit square** $`[0, 1]^2`$, and $`\max |e_i - a_i| = 1`$.*

*Proof.* Passivity implies $`0 \le I - S^\dagger S \preceq I`$ and $`0 \le I - S S^\dagger \preceq I`$, so $`(a_i, e_i) \in [0, 1]^2`$. Conversely, for any $`(a, e) \in [0, 1]^2`$ and any $`N \ge 2`$, select a partner channel $`j \ne i`$ and define $`S`$ on $`\operatorname{span}\{i, j\}`$ by the $`2\times 2`$ block

$$
S_{\{i,j\}} = \begin{pmatrix} 0 & \sqrt{1 - e} \\ \sqrt{1 - a} & 0 \end{pmatrix}
$$

and $`S = I`$ on $`\operatorname{span}\{i, j\}^\perp`$. Then $`I - S_{\{i,j\}}^\dagger S_{\{i,j\}} = \operatorname{diag}(a, e) \succeq 0`$ and $`I - S_{\{i,j\}} S_{\{i,j\}}^\dagger = \operatorname{diag}(e, a) \succeq 0`$, so $`\|S\|_{\mathrm{op}} \le 1`$, $`a_i = a`$, and $`e_i = e`$. The corners $`(1, 0)`$ and $`(0, 1)`$ correspond to ideal isolator blocks (cf. Miller & Monticone, arXiv:2605.24738, Sec. 4.3). $`\square`$

Under unitary change of basis $`S \mapsto U^T S U`$ for a *fixed* passive $`S`$ with absorption eigenvalues $`\alpha_k = 1 - \sigma_k(S)^2 \in [0, 1]`$, Guo & Fan (PRL 130, 146202, 2023) proved that the diagonal vectors $`\mathbf{a}, \mathbf{e}`$ are majorized by $`\boldsymbol{\alpha}`$, constraining $`a_i, e_i \in [\alpha_{\min}, \alpha_{\max}]`$ and $`|e_i - a_i| \le \alpha_{\max} - \alpha_{\min}`$. Without Maxwell/material/volume constraints, passivity permits $`\alpha_{\min} = 0`$ and $`\alpha_{\max} = 1`$, collapsing back to the full unit square $`[0, 1]^2`$.

---

## 2. Exact Macroscopic Maxwell Formulation & Generalized-Reciprocity Scattering Identity

We work in frequency-domain macroscopic electrodynamics with $`e^{-i\omega t}`$ time dependence and impedance-symmetrized 6-vector fields $`\psi = (\tilde{\mathbf{E}}, \tilde{\mathbf{H}})^T := (\sqrt{\varepsilon_0}\mathbf{E}, \sqrt{\mu_0}\mathbf{H})^T`$ and induced polarization/magnetization density $`\phi = (\tilde{\mathbf{P}}, \tilde{\mathbf{M}})^T = \chi(\mathbf{r}) \psi(\mathbf{r})`$, where $`k_0 = \omega/c = \omega\sqrt{\varepsilon_0\mu_0}`$ and

$$
\chi(\mathbf{r}) = \begin{pmatrix} \chi_{ee}(\mathbf{r}) & \chi_{em}(\mathbf{r}) \\ \chi_{me}(\mathbf{r}) & \chi_{mm}(\mathbf{r}) \end{pmatrix} \in \mathbb{C}^{6\times 6}
$$

is supported in $`\Omega_s := \operatorname{supp}(\chi) \subseteq \Omega`$ of volume $`|\Omega| = V`$. (For nonmagnetic electric-only media, $`\chi_{mm} = \chi_{em} = \chi_{me} = 0`$ and all formulas restrict verbatim to the $`3\times 3`$ electric block $`\chi_{ee} = \varepsilon/\varepsilon_0 - I_3`$ and $`\tilde{\mathbf{E}}, \tilde{\mathbf{P}}`$.)

Maxwell's curl equations read $`(\mathcal{M}_0 - i k_0 I)\psi = i k_0 \phi`$ with $`\mathcal{M}_0 = \begin{pmatrix} 0 & -\nabla\times \\ \nabla\times & 0 \end{pmatrix}`$. Let $`\mathcal{P} := \operatorname{diag}(I_3, -I_3)`$ denote the electromagnetic time-reversal parity matrix ($`\mathbf{E} \to \mathbf{E}^*`$, $`\mathbf{H} \to -\mathbf{H}^*`$), and define for any operator $`A`$:

$$
\operatorname{Sym} A := \frac{A + A^\dagger}{2}, \qquad \operatorname{Asym} A := \frac{A - A^\dagger}{2i}, \qquad A^{\mathcal{R}} := \mathcal{P} A^T \mathcal{P},
$$

where $`A^T`$ is the bilinear (unconjugated) transpose. Strict local passivity of $`\chi \in \mathcal{X}`$ requires positive dissipated power $`P_{\mathrm{abs}} = \frac{\omega}{2}\int_{\Omega_s} \psi^\dagger (\operatorname{Asym}\chi)\psi\,d^3\mathbf{r} > 0`$, i.e. $`\operatorname{Asym}\chi \succ 0`$ on $`\Omega_s`$. Setting $`\xi(\mathbf{r}) := -\chi(\mathbf{r})^{-1}`$ on $`\Omega_s`$, we have

$$
\operatorname{Asym}\xi = \frac{\chi^{-\dagger} - \chi^{-1}}{2i} = \chi^{-\dagger}(\operatorname{Asym}\chi)\chi^{-1} = \chi^{-1}(\operatorname{Asym}\chi)\chi^{-\dagger} \succ 0.
$$

Lorentz reciprocity of a material tensor is $`\chi^{\mathcal{R}} = \chi`$ ($`\chi_{ee} = \chi_{ee}^T`$, $`\chi_{mm} = \chi_{mm}^T`$, $`\chi_{em} = -\chi_{me}^T`$; cf. Miller & Monticone, arXiv:2605.24738, Sec. 1.3).

The outgoing free-space dyadic Green's operator $`\Gamma_0 = (\mathcal{M}_0 - i k_0 I)^{-1}(i k_0)`$ (with Silver–Müller radiation condition) satisfies:
1. **Free-space Lorentz reciprocity:** $`\Gamma_0^{\mathcal{R}} = \mathcal{P}\Gamma_0^T\mathcal{P} = \Gamma_0`$.
2. **Volume integral (Lippmann–Schwinger) equation:** $`\psi = \psi_{\mathrm{inc}} + \Gamma_0 \phi`$, or on $`\Omega_s`$:

   ```math
   (\Gamma_0 + \xi)\phi = -\psi_{\mathrm{inc}}, \qquad \phi = \mathbb{T}(\chi)\psi_{\mathrm{inc}}, \qquad \mathbb{T}(\chi) := -(\Gamma_0 + \xi)^{-1}.
   ```

3. **Generalized reciprocity of the volume $`\mathbb{T}`$-operator:**

   ```math
   \mathbb{T}(\chi)^{\mathcal{R}} = \mathcal{P}\mathbb{T}(\chi)^T\mathcal{P} = -(\mathcal{P}\Gamma_0^T\mathcal{P} + \mathcal{P}\xi^T\mathcal{P})^{-1} = -(\Gamma_0 + \xi^{\mathcal{R}})^{-1} = \mathbb{T}(\chi^{\mathcal{R}}).
   ```

**Lemma 1 (Exact Scattering-Matrix Representation, Adjoint-Medium Emissivity Identity, and Universal Volume-Eigenvalue Bound).**
*Let $`\{\psi_\alpha^{\mathrm{in}}\}`$ be a complete power-orthonormal basis of self-time-reversed incoming free-space waves (carrying unit inward power) with time-reversed outgoing partners $`\psi_\alpha^{\mathrm{out}} = \mathcal{T}\psi_\alpha^{\mathrm{in}} := \mathcal{P}(\psi_\alpha^{\mathrm{in}})^*`$, such that the regular incident waves $`\psi_\alpha^{\mathrm{reg}} = \psi_\alpha^{\mathrm{in}} + \psi_\alpha^{\mathrm{out}}`$ satisfy $`\mathcal{T}\psi_\alpha^{\mathrm{reg}} = \psi_\alpha^{\mathrm{reg}}`$. Define the dimensionless channel vectors $`\mathbf{u}_\alpha := \sqrt{\omega/8}\,\psi_\alpha^{\mathrm{reg}}|_{\Omega}`$ and operator $`U_{\mathrm{rad}}\mathbf{c} = \sum_\alpha c_\alpha \mathbf{u}_\alpha`$. For any arbitrary power-orthonormal channel basis obtained via a unitary change of basis $`W`$ ($`W^\dagger W = I`$), define $`V := U_{\mathrm{rad}} W`$ (columns $`\mathbf{v}_i`$), $`\tilde{V} := U_{\mathrm{rad}} W^* = \mathcal{T}V`$ (columns $`\tilde{\mathbf{v}}_i = \mathcal{P}\mathbf{v}_i^*`$), and vacuum scattering matrix $`S_0 := W^T W`$. Then:*
1. *(Exact channel factorization of $`\operatorname{Asym}\Gamma_0`$):* $`\operatorname{Asym}\Gamma_0|_{\Omega} = U_{\mathrm{rad}} U_{\mathrm{rad}}^\dagger = V V^\dagger = \tilde{V}\tilde{V}^\dagger = \sum_m |\mathbf{v}_m\rangle\langle\mathbf{v}_m| \succeq 0`$.
2. *(Exact scattering matrix and generalized reciprocity):*

   ```math
   S_W(\chi) = S_0 + 2i\,\tilde{V}^\dagger \mathbb{T}(\chi) V, \qquad S_W(\chi)^T = S_W(\chi^{\mathcal{R}}).
   ```

3. *(Exact coupled two-scenario representation of $`(a_i, e_i)`$):* For every channel $`i`$,

   ```math
   \begin{aligned}
   a_i &= \bigl(I - S_W^\dagger S_W\bigr)_{ii} = 4\langle \phi_1 | \operatorname{Asym}\xi | \phi_1 \rangle = 4\langle \psi_1 | \operatorname{Asym}\chi | \psi_1 \rangle, &\qquad (\Gamma_0 + \xi)\phi_1 &= -\mathbf{v}_i, \\
   e_i &= \bigl(I - S_W S_W^\dagger\bigr)_{ii} = 4\langle \phi_2 | \operatorname{Asym}\xi^{\mathcal{R}} | \phi_2 \rangle = 4\langle \psi_2 | \operatorname{Asym}\chi^{\mathcal{R}} | \psi_2 \rangle, &\qquad (\Gamma_0 + \xi^{\mathcal{R}})\phi_2 &= -\mathbf{v}_i,
   \end{aligned}
   ```

   where $`\psi_1 = -\xi\phi_1 = \mathbf{v}_i + \Gamma_0\phi_1`$ and $`\psi_2 = -\xi^{\mathcal{R}}\phi_2 = \mathbf{v}_i + \Gamma_0\phi_2`$ are the total normalized fields in the original and transposed media.
4. *(Exact diagonal reciprocity & row-column scattering norm):* For every channel $`i`$ and arbitrary $`\chi(\mathbf{r})`$ supported in $`\Omega`$,

   ```math
   \langle \tilde{\mathbf{v}}_i | (\phi_1 - \phi_2) \rangle = 0, \qquad 4\langle \phi_2 - \phi_1 | \operatorname{Asym}\Gamma_0 | \phi_2 - \phi_1 \rangle = \sum_m \bigl|S_{W,im} - S_{W,mi}\bigr|^2 \ge \bigl(\sqrt{1 - e_i} - \sqrt{1 - a_i}\bigr)^2.
   ```

5. *(Universal volume-eigenvalue bound):* For any measurable region $`\Omega \subset \mathbb{R}^3`$ of volume $`V`$ and any channel $`i`$ (for both electric-only and full 6-component bianisotropic media),

   ```math
   \rho_i := \|\mathbf{v}_i\|_{L^2(\Omega)}^2 \le \lambda_{\max}(\operatorname{Asym}\Gamma_0|_{\Omega}) \le \frac{k_0^3 V}{6\pi}.
   ```

*Proof.*
(1) Applying Poynting's theorem to $`\psi_{\mathrm{scat}} = \Gamma_0\phi`$ yields radiated power $`P_{\mathrm{rad}} = \frac{\omega}{2}\langle \phi | \operatorname{Asym}\Gamma_0 | \phi \rangle`$. Expanding $`\psi_{\mathrm{scat}} = \sum_\alpha b_\alpha \psi_\alpha^{\mathrm{out}}`$ outside an enclosing sphere $`S_\infty`$ and applying bilinear Lorentz reciprocity between $`\psi_{\mathrm{scat}}`$ and $`\psi_\alpha^{\mathrm{reg}} = \psi_\alpha^{\mathrm{in}} + \psi_\alpha^{\mathrm{out}}`$ on $`S_\infty`$ (using $`\mathcal{P}(\psi_\alpha^{\mathrm{reg}})^* = \psi_\alpha^{\mathrm{reg}}`$ and $`\int_{S_\infty} \tilde{\mathbf{E}}_\beta^{\mathrm{out}}\cdot \tilde{\mathbf{E}}_\alpha^{\mathrm{out}*}\,dA = \frac{2}{c}\delta_{\alpha\beta}`$) gives $`-\frac{4}{c} b_\alpha = -i k_0 \langle \psi_\alpha^{\mathrm{reg}} | \phi \rangle`$, hence $`b_\alpha = \frac{i\omega}{4}\langle \psi_\alpha^{\mathrm{reg}} | \phi \rangle = \sqrt{\frac{\omega}{2}}\,i\langle \mathbf{u}_\alpha | \phi \rangle`$. Equating $`P_{\mathrm{rad}} = \sum_\alpha |b_\alpha|^2 = \frac{\omega}{2}\sum_\alpha |\langle \mathbf{u}_\alpha | \phi \rangle|^2`$ with $`\frac{\omega}{2}\langle \phi | \operatorname{Asym}\Gamma_0 | \phi \rangle`$ gives $`\operatorname{Asym}\Gamma_0|_{\Omega} = U_{\mathrm{rad}} U_{\mathrm{rad}}^\dagger`$. Since $`W`$ is unitary, $`V V^\dagger = U_{\mathrm{rad}} W W^\dagger U_{\mathrm{rad}}^\dagger = U_{\mathrm{rad}} U_{\mathrm{rad}}^\dagger`$ and similarly $`\tilde{V}\tilde{V}^\dagger = \operatorname{Asym}\Gamma_0|_{\Omega}`$.

(2) Under unit-power incident wave $`\psi_\beta^{\mathrm{reg}} = \sqrt{8/\omega}\,\mathbf{u}_\beta`$, the scattered outgoing amplitudes are $`b_\alpha = \frac{i\omega}{4}\cdot\frac{8}{\omega}\langle \mathbf{u}_\alpha | \mathbb{T} | \mathbf{u}_\beta \rangle = 2i\langle \mathbf{u}_\alpha | \mathbb{T} | \mathbf{u}_\beta \rangle`$, so in the real basis $`S(\chi) = I + 2i U_{\mathrm{rad}}^\dagger \mathbb{T}(\chi) U_{\mathrm{rad}}`$. Under unitary basis transformation $`W`$ (Miller & Monticone, arXiv:2605.24738, Sec. 4.3), $`S_W(\chi) = W^T S(\chi) W = S_0 + 2i \tilde{V}^\dagger \mathbb{T}(\chi) V`$. Since $`\mathcal{P} U_{\mathrm{rad}}^* = U_{\mathrm{rad}}`$, we have $`U_{\mathrm{rad}}^T = U_{\mathrm{rad}}^\dagger \mathcal{P}`$, whence $`S(\chi)^T = I + 2i U_{\mathrm{rad}}^\dagger (\mathcal{P}\mathbb{T}(\chi)^T\mathcal{P}) U_{\mathrm{rad}} = S(\chi^{\mathcal{R}})`$ and therefore $`S_W(\chi)^T = W^T S(\chi)^T W = S_W(\chi^{\mathcal{R}})`$.

(3) Direct expansion using $`\operatorname{Asym}\mathbb{T} = \mathbb{T}^\dagger (\operatorname{Asym}\Gamma_0 + \operatorname{Asym}\xi)\mathbb{T}`$ and $`U_{\mathrm{rad}} U_{\mathrm{rad}}^\dagger = \operatorname{Asym}\Gamma_0`$ yields

$$
I - S(\chi)^\dagger S(\chi) = 4 U_{\mathrm{rad}}^\dagger \operatorname{Asym}\mathbb{T}\,U_{\mathrm{rad}} - 4 U_{\mathrm{rad}}^\dagger \mathbb{T}^\dagger (\operatorname{Asym}\Gamma_0)\mathbb{T} U_{\mathrm{rad}} = 4 U_{\mathrm{rad}}^\dagger \mathbb{T}^\dagger (\operatorname{Asym}\xi)\mathbb{T} U_{\mathrm{rad}}.
$$

Conjugating by $`W`$ gives $`I - S_W^\dagger S_W = 4 V^\dagger \mathbb{T}^\dagger(\operatorname{Asym}\xi)\mathbb{T} V`$, whose $`(i,i)`$ entry is $`a_i = 4\langle \phi_1 | \operatorname{Asym}\xi | \phi_1 \rangle`$. For $`e_i`$, the exact matrix identity $`(M M^\dagger)_{ii} = \sum_m |M_{im}|^2 = ((M^T)^\dagger M^T)_{ii}`$ combined with $`S_W(\chi)^T = S_W(\chi^{\mathcal{R}})`$ gives $`e_i(\chi) = a_i(\chi^{\mathcal{R}}) = 4\langle \phi_2 | \operatorname{Asym}\xi^{\mathcal{R}} | \phi_2 \rangle`$.

(4) Since $`S_{W,mi}(\chi) = S_{0,mi} + 2i\langle \tilde{\mathbf{v}}_m | \phi_1 \rangle`$ and $`S_{W,im}(\chi) = S_{W,mi}(\chi^{\mathcal{R}}) = S_{0,mi} + 2i\langle \tilde{\mathbf{v}}_m | \phi_2 \rangle`$, subtracting yields $`S_{W,im} - S_{W,mi} = 2i\langle \tilde{\mathbf{v}}_m | (\phi_2 - \phi_1) \rangle`$. Setting $`m = i`$ gives $`0 = 2i\langle \tilde{\mathbf{v}}_i | (\phi_2 - \phi_1) \rangle`$. Summing $`|S_{W,im} - S_{W,mi}|^2`$ over all $`m`$ and using $`\sum_m |\tilde{\mathbf{v}}_m\rangle\langle\tilde{\mathbf{v}}_m| = \operatorname{Asym}\Gamma_0`$ gives $`4\langle \phi_2 - \phi_1 | \operatorname{Asym}\Gamma_0 | \phi_2 - \phi_1 \rangle = \|\mathbf{r}_i - \mathbf{c}_i\|_2^2`$, where $`\mathbf{r}_i = (S_{W,im})_m`$ and $`\mathbf{c}_i = (S_{W,mi})_m`$ have $`\|\mathbf{r}_i\|_2 = \sqrt{1 - e_i}`$ and $`\|\mathbf{c}_i\|_2 = \sqrt{1 - a_i}`$; the reverse triangle inequality in $`\ell^2`$ gives $`\|\mathbf{r}_i - \mathbf{c}_i\|_2^2 \ge (\sqrt{1 - e_i} - \sqrt{1 - a_i})^2`$.

(5) By (1), $`|\mathbf{v}_i\rangle\langle\mathbf{v}_i| \preceq \operatorname{Asym}\Gamma_0|_{\Omega}`$, so $`\rho_i = \|\mathbf{v}_i\|^2 \le \lambda_{\max}(\operatorname{Asym}\Gamma_0|_{\Omega})`$. The plane-wave resolution of the $`6\times 6`$ vacuum kernel is

$$
\operatorname{Asym}\Gamma_0(\mathbf{r} - \mathbf{r}') = \frac{k_0^3}{4\pi}\int_{S^2} \frac{d\Omega_{\hat{\mathbf{k}}}}{4\pi}\, e^{i k_0 \hat{\mathbf{k}}\cdot(\mathbf{r} - \mathbf{r}')} P(\hat{\mathbf{k}}), \qquad P(\hat{\mathbf{k}}) = \sum_{\lambda=1,2}\begin{pmatrix} \hat{\mathbf{e}}_\lambda \\ \hat{\mathbf{k}}\times\hat{\mathbf{e}}_\lambda \end{pmatrix}\begin{pmatrix} \hat{\mathbf{e}}_\lambda^* & (\hat{\mathbf{k}}\times\hat{\mathbf{e}}_\lambda)^* \end{pmatrix}.
$$

For any $`\mathbf{f} \in L^2(\Omega; \mathbb{C}^6)`$, applying Cauchy–Schwarz on $`\int_\Omega d^3\mathbf{r}`$ to each plane-wave mode gives

$$
\langle \mathbf{f} | \operatorname{Asym}\Gamma_0 | \mathbf{f} \rangle \le \frac{k_0^3 V}{4\pi} \int_\Omega \mathbf{f}(\mathbf{r})^\dagger \left(\int_{S^2} \frac{d\Omega_{\hat{\mathbf{k}}}}{4\pi}\,P(\hat{\mathbf{k}})\right)\mathbf{f}(\mathbf{r})\,d^3\mathbf{r} = \frac{k_0^3 V}{6\pi}\|\mathbf{f}\|_{L^2(\Omega)}^2,
$$

since the off-diagonal blocks $`\mp\hat{\mathbf{k}}\times`$ of $`P(\hat{\mathbf{k}})`$ are odd in $`\hat{\mathbf{k}}`$ and integrate to zero while $`\int_{S^2} (I_3 - \hat{\mathbf{k}}\hat{\mathbf{k}}^T)\frac{d\Omega}{4\pi} = \frac{2}{3}I_3`$. $`\square`$

*Exact spherical-domain channel eigenvalues.* For a spherical design region $`\Omega = B_R`$ of radius $`R`$ ($`x := k_0 R`$, $`V = \frac{4\pi}{3}R^3`$), the electric-only VSW eigenmodes $`\mathbf{M}_{\ell m}`$ (TE) and $`\mathbf{N}_{\ell m}`$ (TM) diagonalize $`\operatorname{Asym} G_{ee}|_{B_R}`$ with exact eigenvalues (multiplicity $`2\ell+1`$ each):

$$
\rho_{\ell,\mathrm{TE}}(x) = \int_0^x u^2 j_\ell(u)^2\,du = \frac{x^3}{2}\bigl(j_\ell(x)^2 - j_{\ell-1}(x)j_{\ell+1}(x)\bigr),
$$

$$
\rho_{\ell,\mathrm{TM}}(x) = \frac{\ell+1}{2\ell+1}\int_0^x u^2 j_{\ell-1}(u)^2\,du + \frac{\ell}{2\ell+1}\int_0^x u^2 j_{\ell+1}(u)^2\,du,
$$

satisfying $`\sum_{\ell=1}^\infty (2\ell+1)\bigl(\rho_{\ell,\mathrm{TE}}(x) + \rho_{\ell,\mathrm{TM}}(x)\bigr) = \frac{2}{3}x^3 = \frac{k_0^3 V}{2\pi} = \operatorname{Tr}(\operatorname{Asym} G_{ee}|_{B_R})`$. For $`x \ll 1`$, $`\rho_{1,\mathrm{TM}}(x) = \frac{2}{9}x^3 - \frac{2}{75}x^5 + \cdots \to \frac{k_0^3 V}{6\pi}`$, whereas $`\rho_{1,\mathrm{TE}}(x) \sim x^5/45`$ and higher multipoles decay super-exponentially as $`O((e x / (2\ell))^{2\ell+1})`$; for $`x \gg \ell`$, $`\rho_{\ell,p}(x) \sim x/2 = k_0 R / 2`$.

---

## 3. Theorem 1: Material- and Volume-Constrained Ceilings on $`a_i`$ and $`e_i`$

**Theorem 1 (Single-Channel Material-Volume Absorptivity & Emissivity Bounds).**
*For any passive emitter with spatially varying constitutive tensor $`\chi(\mathbf{r}) \in \{0\} \cup \mathcal{X}`$ inside $`\Omega`$ of volume $`V`$ and any prescribed radiation channel $`i`$, define*

$$
\eta_i := \int_\Omega \sup_{\chi \in \mathcal{X}} \Bigl[\mathbf{v}_i(\mathbf{r})^\dagger \bigl(\operatorname{Asym}(-\chi^{-1})\bigr)^{-1} \mathbf{v}_i(\mathbf{r})\Bigr]\,d^3\mathbf{r}, \qquad \tilde{\eta}_i := \int_\Omega \sup_{\chi \in \mathcal{X}} \Bigl[\mathbf{v}_i(\mathbf{r})^\dagger \bigl(\operatorname{Asym}(-\chi^{\mathcal{R},-1})\bigr)^{-1} \mathbf{v}_i(\mathbf{r})\Bigr]\,d^3\mathbf{r},
$$

*and $`\zeta := \sup_{\chi \in \mathcal{X}} \|(\operatorname{Asym}(-\chi^{-1}))^{-1}\|_{\mathrm{op}}`$. Then $`\eta_i, \tilde{\eta}_i \le \zeta \rho_i \le \frac{\zeta k_0^3 V}{6\pi}`$, and*

$$
a_i \le B(\eta_i) \le B\!\left(\frac{\zeta k_0^3 V}{6\pi}\right), \qquad e_i \le B(\tilde{\eta}_i) \le B\!\left(\frac{\zeta k_0^3 V}{6\pi}\right), \qquad B(\eta) := \begin{cases} \dfrac{4\eta}{(1 + \eta)^2}, & 0 \le \eta < 1, \\ 1, & \eta \ge 1. \end{cases}
$$

*Moreover, for a fixed allowed tensor $`\chi`$ arbitrarily patterned in $`\Omega`$ ($`\chi(\mathbf{r}) \in \{0, \chi\}`$), retaining the full $`\operatorname{Asym}\Gamma_0|_{\Omega}`$ yields the tightened 1D dual bounds*

$$
a_i \le B_{\mathrm{OT}}(\mathbf{v}_i; \xi, \Omega) := \inf_{\nu \ge 1} \nu^2 \Bigl\langle \mathbf{v}_i \,\Big|\, \bigl(\nu\operatorname{Asym}\Gamma_0|_{\Omega} + (\nu - 1)\operatorname{Asym}\xi\bigr)^{-1} \,\Big|\, \mathbf{v}_i \Bigr\rangle \le B(\eta_i),
$$

*and $`e_i \le B_{\mathrm{OT}}(\mathbf{v}_i; \xi^{\mathcal{R}}, \Omega) \le B(\tilde{\eta}_i)`$.*

*Proof.* Take the imaginary part of $`\langle \phi_1 | (\Gamma_0 + \xi)\phi_1 \rangle = -\langle \phi_1 | \mathbf{v}_i \rangle`$ (the optical theorem):

$$
\langle \phi_1 | \operatorname{Asym}\Gamma_0 | \phi_1 \rangle + \langle \phi_1 | \operatorname{Asym}\xi | \phi_1 \rangle = \operatorname{Im}\langle \mathbf{v}_i | \phi_1 \rangle.
$$

Let $`z := \langle \mathbf{v}_i | \phi_1 \rangle`$ and $`r := |z| \ge 0`$. By Lemma 1(1), $`\operatorname{Asym}\Gamma_0 \succeq |\mathbf{v}_i\rangle\langle\mathbf{v}_i|`$, so $`\langle \phi_1 | \operatorname{Asym}\Gamma_0 | \phi_1 \rangle \ge r^2`$. Since $`a_i = 4\langle \phi_1 | \operatorname{Asym}\xi | \phi_1 \rangle`$ and $`\operatorname{Im} z \le r`$, the optical theorem gives

$$
\frac{a_i}{4} + r^2 \le r \implies \frac{a_i}{4} \le r - r^2.
$$

Simultaneously, since $`\phi_1`$ vanishes outside $`\Omega_s = \operatorname{supp}(\chi) \subseteq \Omega`$, Cauchy–Schwarz weighted by $`W_1(\mathbf{r}) := \operatorname{Asym}\xi(\mathbf{r}) \succ 0`$ on $`\Omega_s`$ gives

$$
r^2 = \left|\int_{\Omega_s} \bigl(W_1^{-1/2}\mathbf{v}_i\bigr)^\dagger \bigl(W_1^{1/2}\phi_1\bigr)\,d^3\mathbf{r}\right|^2 \le \left(\int_{\Omega_s} \mathbf{v}_i^\dagger W_1(\mathbf{r})^{-1} \mathbf{v}_i\,d^3\mathbf{r}\right) \frac{a_i}{4} \le \eta_i \frac{a_i}{4}.
$$

Combining $`r^2 / \eta_i \le a_i / 4 \le r - r^2`$ forces $`r^2(1 + \eta_i^{-1}) \le r`$, hence $`0 \le r \le \frac{\eta_i}{1 + \eta_i}`$. On $`[0, 1/2]`$, $`4(r - r^2)`$ is strictly increasing with peak $`1`$ at $`r = 1/2`$. If $`\eta_i < 1`$, then $`\frac{\eta_i}{1 + \eta_i} < \frac{1}{2}`$, so $`a_i \le 4\left[\frac{\eta_i}{1+\eta_i} - \left(\frac{\eta_i}{1+\eta_i}\right)^2\right] = \frac{4\eta_i}{(1+\eta_i)^2}`$; if $`\eta_i \ge 1`$, $`a_i \le 1`$. Applying the identical argument to $`(\Gamma_0 + \xi^{\mathcal{R}})\phi_2 = -\mathbf{v}_i`$ yields $`e_i \le B(\tilde{\eta}_i)`$.

For the tightened bound $`B_{\mathrm{OT}}`$ with fixed $`\xi`$, the Lagrangian for maximizing $`4\langle \phi_1 | W_1 | \phi_1 \rangle`$ subject to $`\langle \phi_1 | (G_A + W_1) | \phi_1 \rangle = \operatorname{Im}\langle \mathbf{v}_i | \phi_1 \rangle`$ ($`G_A := \operatorname{Asym}\Gamma_0|_{\Omega}`$) is $`\mathcal{L}(\phi_1, \nu) = -4\langle \phi_1 | (\nu G_A + (\nu - 1)W_1) | \phi_1 \rangle + 4\nu\operatorname{Im}\langle \mathbf{v}_i | \phi_1 \rangle`$. For any $`\nu \ge 1`$ (where $`\nu G_A + (\nu - 1)W_1 \succ 0`$ on $`\Omega`$), maximizing over $`\phi_1 \in L^2(\Omega)`$ gives $`B_{\mathrm{OT}}`$, and replacing $`G_A`$ by $`|\mathbf{v}_i\rangle\langle\mathbf{v}_i|`$ recovers $`B(\eta_i)`$ via the Sherman–Morrison formula (with $`\nu^* = \max(1, 2/(\eta_i + 1))`$). $`\square`$

*Sharpness & Critical Volume Threshold.* Whenever $`\eta_i < 1`$ — in particular whenever $`V < V_{\min} := \frac{6\pi}{\zeta k_0^3} = \frac{3\lambda^3}{4\pi^2 \zeta}`$ — unity absorptivity is strictly impossible regardless of structuring or nonreciprocity. For a subwavelength gyrotropic particle with circular eigenvalue $`\chi_+ = \chi_\perp - g`$, depolarization factor $`L^* = -\operatorname{Re}(\chi_+^{-1})`$, and radiative coupling $`\rho_+ = \frac{k_0^3 V}{6\pi}`$, exact evaluation yields $`a_+ = \frac{4\eta_+}{(1 + \eta_+)^2} = B(\eta_+)`$ for every $`\eta_+ \in (0, 1]`$ (verified to $`1.67 \times 10^{-16}`$ in `verify_all.py`, Part 4.1). Notice also that for a fixed gyrotropic tensor with fixed bias axis, $`\eta_+ \neq \tilde{\eta}_+`$ in general, producing an **asymmetric** volume-limited box $`[0, B(\eta_+)] \times [0, B(\tilde{\eta}_+)]`$.

**Corollary 1.1 (Multi-Channel Eigenvalue & Nonreciprocal Thermal-Emission Trace Bound).**
*Let $`\rho_1 \ge \rho_2 \ge \cdots > 0`$ be the eigenvalues of $`\operatorname{Asym}\Gamma_0|_{\Omega}`$. Every absorption/emission eigenvalue $`\alpha_k = 1 - \sigma_k(S)^2`$ (governing the Guo–Fan majorization polytope under arbitrary unitary basis changes $`U^T S U`$) satisfies*

$$
\alpha_k \le B(\zeta \rho_1) \le B\!\left(\frac{\zeta k_0^3 V}{6\pi}\right),
$$

*and the total channel-summed emission / angle-integrated absorption of an arbitrary **nonreciprocal** passive emitter inside $`\Omega`$ satisfies*

$$
\sum_i a_i = \sum_i e_i = \operatorname{Tr}(I - S^\dagger S) = \operatorname{Tr}(I - S S^\dagger) \le \sum_{n=1}^\infty B(\zeta \rho_n).
$$

*Proof.* The eigenvalue bound follows by applying Theorem 1 to any unit-norm right singular vector $`\mathbf{c}`$ of $`S`$, whose incident field $`\mathbf{v}_{\mathbf{c}} = U_{\mathrm{rad}}\mathbf{c}`$ satisfies $`\|\mathbf{v}_{\mathbf{c}}\|^2 \le \rho_1`$. For the trace bound, expanding $`\operatorname{Asym}\Gamma_0|_{\Omega} = \sum_n \rho_n |\mathbf{q}_n\rangle\langle\mathbf{q}_n|`$ in its orthonormal eigenbasis and using cyclicity of the trace in Lemma 1(3) (without assuming $`\mathbb{T}^T = \mathbb{T}`$!) gives

$$
\operatorname{Tr}(I - S^\dagger S) = 4\sum_n \left(\rho_n \operatorname{Im}\mathbb{T}_{nn} - \rho_n^2 |\mathbb{T}_{nn}|^2 - \sum_{m \ne n} \rho_n \rho_m |\mathbb{T}_{mn}|^2\right),
$$

where $`\mathbb{T}_{mn} := \langle \mathbf{q}_m | \mathbb{T} | \mathbf{q}_n \rangle`$. From $`\operatorname{Asym}\mathbb{T} = \mathbb{T}^\dagger(\operatorname{Asym}\Gamma_0 + \operatorname{Asym}\xi)\mathbb{T}`$ evaluated on $`|\mathbf{q}_n\rangle`$, dropping $`m \ne n`$ in $`\operatorname{Asym}\Gamma_0`$ and using $`\operatorname{Asym}\xi \succeq \zeta^{-1} I`$ on $`\Omega_s`$ gives $`(\rho_n + \zeta^{-1})|\mathbb{T}_{nn}|^2 \le \operatorname{Im}\mathbb{T}_{nn} \le |\mathbb{T}_{nn}|`$, hence $`|\mathbb{T}_{nn}| \le \frac{\zeta}{1 + \zeta\rho_n}`$. Maximizing $`4(\rho_n t_n - \rho_n^2 t_n^2)`$ over $`0 \le t_n \le \frac{\zeta}{1 + \zeta\rho_n}`$ gives $`B(\zeta\rho_n)`$ term by term. (This extends Molesky–Jin–Venkataram–Rodriguez, PRL 123, 257401 (2019) / arXiv:1907.04418 to nonreciprocal media while strictly tightening each unsaturated channel from $`4\zeta\rho_n(1 - \zeta\rho_n)`$ to $`\frac{4\zeta\rho_n}{(1+\zeta\rho_n)^2}`$.) $`\square`$

---

## 4. Theorem 2: Exact Universal Material-Nonreciprocity Joint Envelope & Sharp Maximum Kirchhoff Contrast

Theorem 1 caps $`a_i`$ and $`e_i`$ individually at small volume, but relaxes to $`a_i, e_i \le 1`$ when $`V \ge V_{\min}`$. We now prove that **even at arbitrarily large volume $`V \to \infty`$**, Maxwell's equations together with the local nonreciprocity-to-loss ratio strictly constrain the joint $`(a_i, e_i)`$ region and the maximum Kirchhoff contrast $`|e_i - a_i|`$.

**Lemma 2 (Exact Operator Identity & $`\chi \leftrightarrow \xi`$ Invariance of the Nonreciprocity Index).**
*For any invertible strictly passive constitutive tensor $`\chi \in \mathbb{C}^{d\times d}`$ ($`d=3`$ or $`6`$) with $`\operatorname{Asym}\chi =: L_1 \succ 0`$ and $`\operatorname{Asym}\chi^{\mathcal{R}} =: L_2 = \mathcal{P} L_1^* \mathcal{P} \succ 0`$, define*

$$
M(\chi) := L_2^{-1/2}\left(\frac{\chi - (\chi^{\mathcal{R}})^\dagger}{2i}\right) L_1^{-1/2}, \qquad K(\chi) := L_2^{-1/2}\left(\frac{\chi^{\mathcal{R}} - \chi}{2}\right) L_1^{-1/2}.
$$

*Then:*
1. *(Exact operator identity):* $`M(\chi)^\dagger M(\chi) = I + K(\chi)^\dagger K(\chi)`$.
2. *(Exact operator norm):* $`\|M(\chi)\|_{\mathrm{op}} = \sqrt{1 + \gamma(\chi)^2} \ge 1`$, where $`\gamma(\chi) := \|K(\chi)\|_{\mathrm{op}} \ge 0`$, with $`\gamma(\chi) = 0 \iff \chi = \chi^{\mathcal{R}}`$ (reciprocity).
3. *(Exact $`\chi \leftrightarrow \xi`$ invariance):* Setting $`\xi := -\chi^{-1}`$, $`\gamma(\xi) = \gamma(\chi)`$ and $`\|M(\xi)\|_{\mathrm{op}} = \|M(\chi)\|_{\mathrm{op}}`$.
4. *(Closed forms for gyrotropic and magnetized Drude media):*
   - For a general gyrotropic electric tensor $`\chi_{ee} = \begin{pmatrix} \chi_\perp & i g & 0 \\ -i g & \chi_\perp & 0 \\ 0 & 0 & \chi_\parallel \end{pmatrix}`$ with complex $`g = g' + i g''`$ and passivity $`\chi''_\perp > |g''|`$, $`\chi''_\parallel > 0`$,

     ```math
     \gamma(\chi_{ee}) = \frac{|g|}{\sqrt{(\chi''_\perp)^2 - (g'')^2}} = \frac{|\chi_+ - \chi_-|}{2\sqrt{(\operatorname{Im}\chi_+)(\operatorname{Im}\chi_-)}}, \qquad \chi_\pm = \chi_\perp \mp g.
     ```

   - For a magnetized Drude plasma $`\chi_\pm(\omega) = -\frac{\omega_p^2}{\omega(\omega \pm \omega_c + i\Gamma)}`$ ($`\Gamma = \tau^{-1} > 0`$),

     ```math
     \gamma(\chi_{\mathrm{Drude\text{-}mag}}) \equiv \frac{|\omega_c|}{\Gamma} = |\omega_c|\tau,
     ```

     **independent of frequency $`\omega`$ and plasma frequency $`\omega_p`$**.

*Proof.*
(1) Using $`\chi^{\mathcal{R}} - (\chi^{\mathcal{R}})^\dagger = 2i L_2`$, write $`\chi - (\chi^{\mathcal{R}})^\dagger = (\chi - \chi^{\mathcal{R}}) + 2i L_2`$ and $`\chi^\dagger - \chi^{\mathcal{R}} = (\chi^\dagger - (\chi^{\mathcal{R}})^\dagger) - 2i L_2`$. Expanding

$$
\begin{aligned}
(\chi^\dagger - \chi^{\mathcal{R}}) L_2^{-1} (\chi - (\chi^{\mathcal{R}})^\dagger)
&= (\chi^\dagger - (\chi^{\mathcal{R}})^\dagger) L_2^{-1} (\chi - \chi^{\mathcal{R}}) + 2i(\chi^\dagger - (\chi^{\mathcal{R}})^\dagger) - 2i(\chi - \chi^{\mathcal{R}}) + 4 L_2 \\
&= (\chi^{\mathcal{R}} - \chi)^\dagger L_2^{-1} (\chi^{\mathcal{R}} - \chi) + 2i(\chi^\dagger - \chi) + 2i(\chi^{\mathcal{R}} - (\chi^{\mathcal{R}})^\dagger) + 4 L_2 \\
&= (\chi^{\mathcal{R}} - \chi)^\dagger L_2^{-1} (\chi^{\mathcal{R}} - \chi) + 4 L_1 - 4 L_2 + 4 L_2.
\end{aligned}
$$

Dividing by $`4`$ and conjugating by $`L_1^{-1/2}`$ gives $`M(\chi)^\dagger M(\chi) = K(\chi)^\dagger K(\chi) + I`$.

(2) Immediate from taking the largest eigenvalue of $`M^\dagger M = I + K^\dagger K`$.

(3) With $`W_1 := \operatorname{Asym}\xi = \chi^{-\dagger} L_1 \chi^{-1}`$ and $`W_2 := \operatorname{Asym}\xi^{\mathcal{R}} = (\chi^{\mathcal{R}})^{-1} L_2 (\chi^{\mathcal{R}})^{-\dagger}`$, we have $`W_1^{-1} = \chi L_1^{-1} \chi^\dagger`$, $`W_2^{-1} = (\chi^{\mathcal{R}})^\dagger L_2^{-1} \chi^{\mathcal{R}}`$, and $`\xi^{\mathcal{R}} - \xi = (\chi^{\mathcal{R}})^{-1}(\chi^{\mathcal{R}} - \chi)\chi^{-1}`$. Therefore

$$
W_1^{-1}(\xi^{\mathcal{R}} - \xi)^\dagger W_2^{-1}(\xi^{\mathcal{R}} - \xi) = \chi \Bigl[L_1^{-1}(\chi^{\mathcal{R}} - \chi)^\dagger L_2^{-1}(\chi^{\mathcal{R}} - \chi)\Bigr]\chi^{-1},
$$

which is similar to $`L_1^{-1}(\chi^{\mathcal{R}} - \chi)^\dagger L_2^{-1}(\chi^{\mathcal{R}} - \chi)`$ and hence shares the exact same largest eigenvalue $`4\gamma(\chi)^2`$.

(4) In the unitary circular basis $`\hat{\mathbf{e}}_\pm = (\hat{\mathbf{x}} \pm i\hat{\mathbf{y}})/\sqrt{2}`$, $`\chi_{ee} = \operatorname{diag}(\chi_+, \chi_-, \chi_\parallel)`$ and $`\chi_{ee}^T = \operatorname{diag}(\chi_-, \chi_+, \chi_\parallel)`$ are simultaneously diagonal, giving $`K(\chi_{ee}) = \operatorname{diag}\bigl(\frac{\chi_- - \chi_+}{2\sqrt{\chi''_+\chi''_-}}, \frac{\chi_+ - \chi_-}{2\sqrt{\chi''_+\chi''_-}}, 0\bigr)`$ and $`\gamma(\chi_{ee}) = \frac{|\chi_+ - \chi_-|}{2\sqrt{\chi''_+\chi''_-}} = \frac{|g|}{\sqrt{(\chi''_\perp)^2 - (g'')^2}}`$. Substituting $`\chi_\pm = -\frac{\omega_p^2}{\omega(\omega \pm \omega_c + i\Gamma)}`$ cancels all factors of $`\omega`$, $`\omega_p^2`$, and $`[(\omega\pm\omega_c)^2 + \Gamma^2]`$, leaving $`\gamma = |\omega_c|/\Gamma`$. $`\square`$

**Theorem 2 (Universal Material-Nonreciprocity Envelope & Exact Maximum Kirchhoff Contrast).**
*Let an emitter consist of arbitrary passive materials $`\chi(\mathbf{r}) \in \{0\} \cup \mathcal{X}`$ with $`\gamma_{\max} := \sup_{\chi \in \mathcal{X}} \gamma(\chi) < \infty`$, optionally supplemented by arbitrary lossless reciprocal structures ($`\chi_{\mathrm{rec}}^{\mathcal{R}} = \chi_{\mathrm{rec}}`$, $`\operatorname{Asym}\chi_{\mathrm{rec}} = 0`$) of arbitrary volume $`V \in (0, \infty]`$. Then for every radiation channel $`i`$ in every complete power-orthonormal basis:*
1. *(Exact joint convex envelope):*

   ```math
   \sqrt{(1 - a_i)(1 - e_i)} + \sqrt{1 + \gamma_{\max}^2}\,\sqrt{a_i e_i} \ge 1,
   ```

   *defining a strictly convex compact subset $`\mathcal{R}_{\mathrm{mat}}(\gamma_{\max}) \subsetneq [0, 1]^2`$ with explicit upper and lower boundaries*

   ```math
   e_-(a_i) \le e_i \le \min\!\bigl(1,\, e_+(a_i)\bigr), \qquad e_\mp(a) := a\,\frac{\bigl(\sqrt{1 + \gamma_{\max}^2} \mp \gamma_{\max}\sqrt{1 - a}\bigr)^2}{\bigl(1 + \gamma_{\max}^2 a\bigr)^2}.
   ```

   *In particular, if $`a_i = 1`$ then $`e_i \ge (1 + \gamma_{\max}^2)^{-1}`$, and if $`e_i = 1`$ then $`a_i \ge (1 + \gamma_{\max}^2)^{-1}`$; the passivity corners $`(1, 0)`$ and $`(0, 1)`$ are strictly forbidden at all volumes.*
2. *(Exact closed-form maximum Kirchhoff contrast):*

   ```math
   |e_i - a_i| \le \Delta_{\max}(\gamma_{\max}) := \frac{2\sqrt{2 s^* - 1}}{1 + s^*}, \qquad s^*(\gamma_{\max}) := \frac{\sqrt{(1 + \gamma_{\max}^2)(9 + \gamma_{\max}^2)} - (1 + \gamma_{\max}^2)}{4} \in \left[\tfrac{1}{2}, 1\right),
   ```

   *with unique maximizers $`(a^*, e^*) = \left(\frac{1 + \sqrt{2 s^* - 1}}{1 + s^*},\, \frac{1 - \sqrt{2 s^* - 1}}{1 + s^*}\right)`$ and $`(e^*, a^*)`$.*
3. *(Exact saturation / tightness):* *For every $`\gamma > 0`$, the entire boundary curve $`\sqrt{(1-a)(1-e)} + \sqrt{1+\gamma^2}\sqrt{ae} = 1`$ — including $`\Delta_{\max}(\gamma)`$ — is **saturated with exact equality** by a physical passive subwavelength gyrotropic sphere with $`\gamma(\chi) = \gamma`$ in the circularly polarized $`\mathrm{TM}_{1,+}`$ VSW channel (and in any linear/self-TR channel when paired with a lossless reciprocal quarter-wave mode converter).*

*Proof.*
(1) Set $`\delta\phi := \phi_2 - \phi_1`$ and $`\delta\psi := \psi_2 - \psi_1`$. Since $`\psi_1 = \mathbf{v}_i + \Gamma_0\phi_1`$ and $`\psi_2 = \mathbf{v}_i + \Gamma_0\phi_2`$, we have $`\delta\psi = \Gamma_0\delta\phi`$, so $`4\operatorname{Im}\langle \delta\phi | \delta\psi \rangle = 4\langle \delta\phi | \operatorname{Asym}\Gamma_0 | \delta\phi \rangle`$. On the other hand, substituting $`\delta\phi = \chi^{\mathcal{R}}\psi_2 - \chi\psi_1`$ and $`\delta\psi = \psi_2 - \psi_1`$ over $`\Omega_s`$ (note that any lossless reciprocal region has $`\chi = \chi^{\mathcal{R}} = \chi^\dagger`$, so $`\operatorname{Asym}\chi = \operatorname{Asym}\chi^{\mathcal{R}} = 0`$ and $`\chi - (\chi^{\mathcal{R}})^\dagger = 0`$, contributing identically zero!) gives

$$
\langle \delta\phi | \delta\psi \rangle = \langle \psi_2 | (\chi^{\mathcal{R}})^\dagger | \psi_2 \rangle + \langle \psi_1 | \chi^\dagger | \psi_1 \rangle - \langle \psi_2 | (\chi^{\mathcal{R}})^\dagger | \psi_1 \rangle - \langle \psi_1 | \chi^\dagger | \psi_2 \rangle.
$$

Taking $`4\operatorname{Im}(\cdot)`$, using $`\operatorname{Im}\langle x | A^\dagger | x \rangle = -\langle x | \operatorname{Asym} A | x \rangle`$ and $`\operatorname{Im}\langle \psi_1 | \chi^\dagger | \psi_2 \rangle = -\operatorname{Im}\langle \psi_2 | \chi | \psi_1 \rangle`$, yields the **exact two-field Maxwell identity**:

$$
4\langle \delta\phi | \operatorname{Asym}\Gamma_0 | \delta\phi \rangle + a_i + e_i = 4\operatorname{Im}\int_{\Omega_s} \psi_2(\mathbf{r})^\dagger \bigl(\chi(\mathbf{r}) - \chi^{\mathcal{R}}(\mathbf{r})^\dagger\bigr) \psi_1(\mathbf{r})\,d^3\mathbf{r}.
$$

Define normalized loss-weighted fields $`u_1(\mathbf{r}) := 2 L_1(\mathbf{r})^{1/2}\psi_1(\mathbf{r})`$ and $`u_2(\mathbf{r}) := 2 L_2(\mathbf{r})^{1/2}\psi_2(\mathbf{r})`$, so $`\|u_1\|_{L^2}^2 = a_i`$ and $`\|u_2\|_{L^2}^2 = e_i`$. Using $`\operatorname{Im}(w) = 2\operatorname{Re}\bigl(w/(2i)\bigr)`$, the right-hand side equals

$$
2\operatorname{Re}\int_{\Omega_s} u_2(\mathbf{r})^\dagger M(\chi(\mathbf{r})) u_1(\mathbf{r})\,d^3\mathbf{r} \le 2\left(\sup_{\chi\in\mathcal{X}} \|M(\chi)\|_{\mathrm{op}}\right)\|u_2\|_{L^2}\|u_1\|_{L^2} = 2\sqrt{1 + \gamma_{\max}^2}\,\sqrt{a_i e_i},
$$

by Cauchy–Schwarz and Lemma 2(2). Inserting Lemma 1(4), $`4\langle \delta\phi | \operatorname{Asym}\Gamma_0 | \delta\phi \rangle \ge (\sqrt{1 - e_i} - \sqrt{1 - a_i})^2`$, gives

$$
\bigl(\sqrt{1 - e_i} - \sqrt{1 - a_i}\bigr)^2 + a_i + e_i = 2 - 2\sqrt{(1 - a_i)(1 - e_i)} \le 2\sqrt{1 + \gamma_{\max}^2}\,\sqrt{a_i e_i},
$$

which simplifies directly to $`\sqrt{(1 - a_i)(1 - e_i)} + \sqrt{1 + \gamma_{\max}^2}\,\sqrt{a_i e_i} \ge 1`$. Convexity of $`\mathcal{R}_{\mathrm{mat}}(\gamma_{\max})`$ follows because $`(a, e) \mapsto \sqrt{(1-a)(1-e)} + \alpha\sqrt{ae}`$ is a positive linear combination of concave geometric-mean functions on $`[0, 1]^2`$.

Setting $`a = \sin^2\theta_a`$, $`e = \sin^2\theta_e`$ ($`\theta_a, \theta_e \in [0, \pi/2]`$) and $`R(a) := \sqrt{1 + \gamma^2 a}`$, the boundary equation $`\cos\theta_a\cos\theta_e + \sqrt{1+\gamma^2}\sin\theta_a\sin\theta_e = 1`$ becomes $`\cos(\theta_e - \phi) = 1/R(a)`$ with $`\cos\phi = \sqrt{1-a}/R(a)`$, $`\sin\phi = \sqrt{1+\gamma^2}\sqrt{a}/R(a)`$, and $`\sin\delta = \gamma\sqrt{a}/R(a)`$. Evaluating $`\sin(\phi \mp \delta)^2`$ yields the exact algebraic curves $`e_\mp(a)`$.

(2)–(3) Consider a subwavelength gyrotropic sphere (depolarization $`L = 1/3`$, radiative coupling $`\rho = k_0^3 V / (6\pi)`$) with $`\chi_\perp = \chi'_\perp + i b`$ ($`b > 0`$) and real $`g = \gamma b`$ illuminated by the circular $`\mathrm{TM}_{1,+}`$ VSW channel. Setting $`c = L - i\rho`$, $`y_{\mathrm{rad}} = \rho / |c|^2 > 0`$, dimensionless coupling $`s := y_{\mathrm{rad}}/b > 0`$, and detuning $`u := (\operatorname{Re}(c^{-1}) + \chi'_\perp)/b \in \mathbb{R}`$, exact scattering theory gives $`S_{-+} = (1 + c^*\chi_+)/(1 + c\chi_+)`$ and $`S_{+-} = (1 + c^*\chi_-)/(1 + c\chi_-)`$, whence

$$
a_+(u, s) = \frac{4s}{(u - \gamma)^2 + (1 + s)^2}, \qquad e_+(u, s) = \frac{4s}{(u + \gamma)^2 + (1 + s)^2}.
$$

Exact algebraic factorization (verified in `verify_all.py`, Part 1.5) yields

$$
\Bigl(D_+ D_- - N_+ N_- - 16 s^2(1 + \gamma^2)\Bigr)^2 - 64 s^2(1 + \gamma^2) N_+ N_- = -64\gamma^2 s^2\bigl(u^2 + s^2 - 1 - \gamma^2\bigr)^2,
$$

where $`D_\pm = (u \pm \gamma)^2 + (1+s)^2`$ and $`N_\pm = (u \pm \gamma)^2 + (1-s)^2`$. Hence on the semicircle $`u^2 + s^2 = 1 + \gamma^2`$ ($`s > 0`$), the sphere satisfies $`\sqrt{(1 - a_+)(1 - e_+)} + \sqrt{1 + \gamma^2}\sqrt{a_+ e_+} \equiv 1`$ identically, sweeping the **entire** lower ($`u > 0`$) and upper ($`u < 0`$) boundary curves of $`\mathcal{R}_{\mathrm{mat}}(\gamma)`$!

Along this exact boundary parameterization ($`u = \sqrt{\alpha^2 - s^2}`$ with $`\alpha^2 = 1 + \gamma^2`$), the contrast simplifies algebraically to

$$
a_+ - e_+ = \frac{4\gamma}{\alpha^2}\,\frac{s\sqrt{\alpha^2 - s^2}}{(1 + s)^2}, \qquad a_+ + e_+ = \frac{4s(\alpha^2 + s)}{\alpha^2(1 + s)^2}.
$$

Setting $`\frac{d}{ds}\ln\bigl[s\sqrt{\alpha^2 - s^2}/(1+s)^2\bigr] = \frac{1}{s} - \frac{s}{\alpha^2 - s^2} - \frac{2}{1+s} = 0`$ cancels all cubic $`s^3`$ terms identically and reduces to the quadratic $`2s^2 + \alpha^2 s - \alpha^2 = 0`$, whose unique positive root is $`s^* = \bigl(\sqrt{\alpha^2(\alpha^2 + 8)} - \alpha^2\bigr)/4 \in [1/2, 1)`$. Substituting $`\alpha^2 = 2(s^*)^2 / (1 - s^*)`$ yields $`a^* + e^* = \frac{2}{1 + s^*}`$ and $`\Delta_{\max}(\gamma) = \frac{2\sqrt{2 s^* - 1}}{1 + s^*}`$. $`\square`$

*Degenerate / lossless limit.* If $`\operatorname{Asym}\chi \succeq 0`$ is singular on $`\Omega_s`$, $`\gamma(\chi)`$ remains finite (computed with Moore–Penrose pseudoinverses) if and only if $`\operatorname{Range}(\chi - \chi^{\mathcal{R}}) \subseteq \operatorname{Range}(\operatorname{Asym}\chi)`$; if a lossless nonreciprocal channel exists, $`\gamma(\chi) = \infty`$ and $`\mathcal{R}_{\mathrm{mat}}(\infty) = [0, 1]^2`$, matching physical ideal lossless-isolator + absorber constructions.

**Corollary 2.1 (Closed-Form Combined Material- and Volume-Constrained Contrast Bound).**
*Intersecting Theorem 1 ($`a_i \le A_{\max} := B(\eta_i)`$, $`e_i \le E_{\max} := B(\tilde{\eta}_i)`$) with Theorem 2 yields, for every emitter in $`\Omega`$ of volume $`V`$,*

$$
a_i - e_i \le \Delta_{\mathrm{mv}}(A_{\max}, \gamma_{\max}) := \begin{cases} A_{\max}\!\left[1 - \dfrac{\bigl(\sqrt{1 + \gamma_{\max}^2} - \gamma_{\max}\sqrt{1 - A_{\max}}\bigr)^2}{(1 + \gamma_{\max}^2 A_{\max})^2}\right], & A_{\max} \le a^*(\gamma_{\max}), \\[12pt] \Delta_{\max}(\gamma_{\max}), & A_{\max} > a^*(\gamma_{\max}), \end{cases}
$$

*and symmetrically $`e_i - a_i \le \Delta_{\mathrm{mv}}(E_{\max}, \gamma_{\max})`$. In the subwavelength limit $`\eta_i \ll 1`$,*

$$
a_i - e_i \le 4\eta_i\,\frac{2\gamma_{\max}}{\sqrt{1 + \gamma_{\max}^2} + \gamma_{\max}} + O(\eta_i^2) \le \frac{4\gamma_{\max}}{3\pi\bigl(\sqrt{1+\gamma_{\max}^2}+\gamma_{\max}\bigr)}\,\zeta k_0^3 V + O\bigl((\zeta k_0^3 V)^2\bigr).
$$

### Reference Values of the Exact Universal Material Bound (Theorem 2, 50-Digit `mpmath` Certified)

| $`\gamma_{\max}`$ | $`s^*(\gamma_{\max})`$ | $`a^*(\gamma_{\max})`$ | $`e^*(\gamma_{\max})`$ | $`\Delta_{\max}(\gamma_{\max})`$ | $`e_-(1) = (1+\gamma_{\max}^2)^{-1}`$ |
|---:|---:|---:|---:|---:|---:|
| $`0.10`$ | $`0.5016593001`$ | $`0.7042924408`$ | $`0.6275675888`$ | $`0.0767248520`$ | $`0.9900990099`$ |
| $`0.25`$ | $`0.5101369742`$ | $`0.7564788066`$ | $`0.5679043681`$ | $`0.1885744385`$ | $`0.9411764706`$ |
| $`0.50`$ | $`0.5375919068`$ | $`0.8286962645`$ | $`0.4720389898`$ | $`0.3566572747`$ | $`0.8000000000`$ |
| $`1.00`$ | $`0.6180339887`$ | $`0.9183170948`$ | $`0.3177508827`$ | $`0.6005662120`$ | $`0.5000000000`$ |
| $`2.00`$ | $`0.7655644371`$ | $`0.9791689582`$ | $`0.1536132603`$ | $`0.8255556978`$ | $`0.2000000000`$ |
| $`5.00`$ | $`0.9330343737`$ | $`0.9987552073`$ | $`0.0358875426`$ | $`0.9628676648`$ | $`0.0384615385`$ |
| $`10.0`$ | $`0.9809454652`$ | $`0.9999065692`$ | $`0.0097123402`$ | $`0.9901942290`$ | $`0.0099009901`$ |

---

## 5. Theorem 3: Channel Time-Reversal Symmetry & Quadratic Volume Suppression

While circularly polarized channels attain $`|e_i - a_i| = \Theta(k_0^3 V)`$ at small volume, **self-time-reversed channels** (such as real standing VSWs $`\mathbf{M}_{\ell m}^{(e/o)}, \mathbf{N}_{\ell m}^{(e/o)}`$) experience an additional fundamental radiative suppression to $`O((k_0^3 V)^2)`$.

**Theorem 3 (Channel Time-Reversal Symmetry & Self-TR Quadratic Volume Bounds).**
*Define the channel's time-reversal overlap on $`\Omega`$ by $`\tau_i := |\langle \tilde{\mathbf{v}}_i | \mathbf{v}_i \rangle| / \|\mathbf{v}_i\|_{L^2(\Omega)}^2 \in [0, 1]`$, and let $`\lambda_{\max} := \sup_{\chi \in \mathcal{X}} \lambda_{\max}\bigl((\operatorname{Asym}\xi)^{-1/2} (\operatorname{Asym}\Gamma_0|_{\Omega}) (\operatorname{Asym}\xi)^{-1/2}\bigr) \le \zeta\lambda_{\max}(\operatorname{Asym}\Gamma_0|_{\Omega}) \le \frac{\zeta k_0^3 V}{6\pi}`$.*
1. *(General channel extinction contrast):* With $`\mathrm{ext}_i = 4\operatorname{Im}\langle \mathbf{v}_i | \phi_1 \rangle`$ and $`\widetilde{\mathrm{ext}}_i = 4\operatorname{Im}\langle \mathbf{v}_i | \phi_2 \rangle`$,

   ```math
   |\mathrm{ext}_i - \widetilde{\mathrm{ext}}_i| \le 4\gamma_{\max}\zeta \rho_i \sqrt{1 - \tau_i^2} \le \frac{2}{3\pi}\gamma_{\max}\zeta k_0^3 V \sqrt{1 - \tau_i^2}.
   ```

2. *(Exact self-time-reversed channel bounds, $`\tau_i = 1`$, i.e., $`\tilde{\mathbf{v}}_i = e^{i\theta}\mathbf{v}_i`$):* Extinctions cancel identically ($`\mathrm{ext}_i = \widetilde{\mathrm{ext}}_i`$), so $`e_i - a_i = s_i - \tilde{s}_i`$ (purely the difference in scattered powers $`s_i = 4\langle \phi_1 | \operatorname{Asym}\Gamma_0 | \phi_1 \rangle`$, $`\tilde{s}_i = 4\langle \phi_2 | \operatorname{Asym}\Gamma_0 | \phi_2 \rangle`$), yielding the strictly tighter volume-quadratic bounds:

   ```math
   e_i - a_i \le \lambda_{\max} a_i - \bigl(1 - \sqrt{1 - e_i}\bigr)^2, \qquad a_i - e_i \le \lambda_{\max} e_i - \bigl(1 - \sqrt{1 - a_i}\bigr)^2,
   ```

   ```math
   |e_i - a_i| \le 2\sqrt{\lambda_{\max}}\bigl(\sqrt{a_i} + \sqrt{e_i}\bigr)\min\!\left\{\sqrt{2\sqrt{1 + \gamma_{\max}^2}\sqrt{a_i e_i} - a_i - e_i},\; 2\sqrt{\lambda_{\max}}\,\gamma_{\max}\sqrt{\min(a_i, e_i)}\right\}.
   ```

   *Hence as $`V \to 0`$, every self-time-reversed channel obeys $`|e_i - a_i| = O\bigl(\min(1, \gamma_{\max})(\zeta k_0^3 V)^2\bigr)`$.*

*Proof.*
(1) Choose $`\theta \in [0, 2\pi)`$ so $`\langle \tilde{\mathbf{v}}_i | \mathbf{v}_i \rangle = e^{-i\theta}\tau_i \rho_i`$, and split $`\mathbf{v}_\pm := (\mathbf{v}_i \pm e^{i\theta}\tilde{\mathbf{v}}_i)/2`$. Then $`\|\mathbf{v}_\pm\|^2 = \frac{1 \pm \tau_i}{2}\rho_i`$, $`\mathcal{T}\mathbf{v}_+ = e^{-i\theta}\mathbf{v}_+`$, and $`\mathcal{T}\mathbf{v}_- = -e^{-i\theta}\mathbf{v}_-`$. Using $`\mathcal{P}\mathbb{T}(\chi)^T\mathcal{P} = \mathbb{T}(\chi^{\mathcal{R}})`$ gives $`\langle \mathbf{v}_- | \mathbb{T}(\chi) | \mathbf{v}_+ \rangle = -\langle \mathbf{v}_+ | \mathbb{T}(\chi^{\mathcal{R}}) | \mathbf{v}_- \rangle`$, so

$$
\langle \mathbf{v}_i | \mathbb{T}(\chi) | \mathbf{v}_i \rangle - \langle \tilde{\mathbf{v}}_i | \mathbb{T}(\chi) | \tilde{\mathbf{v}}_i \rangle = \langle \mathbf{v}_+ | \bigl(\mathbb{T}(\chi) - \mathbb{T}(\chi^{\mathcal{R}})\bigr) | \mathbf{v}_- \rangle = \langle \mathbb{T}(\chi^{\mathcal{R}})^\dagger \mathbf{v}_+ | (\xi^{\mathcal{R}} - \xi) | \mathbb{T}(\chi)\mathbf{v}_- \rangle
$$

by the exact resolvent identity $`\mathbb{T}(\chi) - \mathbb{T}(\chi^{\mathcal{R}}) = \mathbb{T}(\chi^{\mathcal{R}})(\xi^{\mathcal{R}} - \xi)\mathbb{T}(\chi)`$. From the optical theorem for any source $`\mathbf{f}`$, $`\|W_1^{1/2}\mathbb{T}(\chi)\mathbf{f}\| \le \|W_1^{-1/2}\mathbf{f}\| \le \sqrt{\zeta}\|\mathbf{f}\|`$ (and similarly for $`\mathbb{T}(\chi^{\mathcal{R}})^\dagger`$ with $`W_2`$). Combining with $`\|W_2^{-1/2}(\xi^{\mathcal{R}} - \xi)W_1^{-1/2}\|_{\mathrm{op}} = 2\gamma_{\max}`$ (Lemma 2(3)) yields $`|\mathrm{ext}_i - \widetilde{\mathrm{ext}}_i| \le 4 \cdot 2\gamma_{\max} \cdot \zeta \|\mathbf{v}_+\|\|\mathbf{v}_-\| = 4\gamma_{\max}\zeta\rho_i\sqrt{1 - \tau_i^2}`$.

(2) When $`\tau_i = 1`$, $`\mathrm{ext}_i = \widetilde{\mathrm{ext}}_i`$, so $`e_i - a_i = s_i - \tilde{s}_i`$. Since $`\mathcal{P}(\operatorname{Asym}\Gamma_0)^*\mathcal{P} = \operatorname{Asym}\Gamma_0`$ and $`W_2 = \mathcal{P} W_1^* \mathcal{P}`$, the generalized spectra of $`(G_A, W_1)`$ and $`(G_A, W_2)`$ coincide, giving $`s_i \le \lambda_{\max} a_i`$ and $`\tilde{s}_i \le \lambda_{\max} e_i`$. Moreover, $`a_i + s_i = \mathrm{ext}_i \le 4|\langle \mathbf{v}_i | \phi_1 \rangle| \le 2\sqrt{s_i}`$ implies $`(\sqrt{s_i} - 1)^2 \le 1 - a_i`$, hence $`s_i \ge (1 - \sqrt{1 - a_i})^2`$ and $`\tilde{s}_i \ge (1 - \sqrt{1 - e_i})^2`$, proving the first pair of inequalities.

Next, $`s_i - \tilde{s}_i = -4\operatorname{Re}\langle \phi_1 + \phi_2 | G_A | \delta\phi \rangle`$, so Cauchy–Schwarz in $`G_A^{1/2}`$ gives

$$
|e_i - a_i| = |s_i - \tilde{s}_i| \le 2(\sqrt{s_i} + \sqrt{\tilde{s}_i})\sqrt{4\langle \delta\phi | G_A | \delta\phi \rangle} \le 2\sqrt{\lambda_{\max}}(\sqrt{a_i} + \sqrt{e_i})\sqrt{4\langle \delta\phi | G_A | \delta\phi \rangle}.
$$

From the proof of Theorem 2, $`4\langle \delta\phi | G_A | \delta\phi \rangle \le 2\sqrt{1 + \gamma_{\max}^2}\sqrt{a_i e_i} - a_i - e_i`$. Independently, taking the imaginary part of $`\langle \delta\phi | (\Gamma_0 + \xi^{\mathcal{R}})\delta\phi \rangle = -\langle \delta\phi | (\xi^{\mathcal{R}} - \xi)\phi_1 \rangle`$ gives $`\|W_2^{1/2}\delta\phi\|^2 \le \langle \delta\phi | (G_A + W_2) | \delta\phi \rangle \le 2\gamma_{\max}\|W_2^{1/2}\delta\phi\|\|W_1^{1/2}\phi_1\| = \gamma_{\max}\sqrt{a_i}\|W_2^{1/2}\delta\phi\|`$, so $`4\langle \delta\phi | W_2 | \delta\phi \rangle \le 4\gamma_{\max}^2 a_i`$ and (by swapping $`1 \leftrightarrow 2`$) $`4\langle \delta\phi | G_A | \delta\phi \rangle \le 4\lambda_{\max}\gamma_{\max}^2 \min(a_i, e_i)`$. Taking the minimum of the two upper bounds yields the stated inequality. $`\square`$

*Physical witness of $`O(V^2)`$ vs $`O(V)`$ scaling.* A $`45^\circ`$-tilted subwavelength gyrotropic ellipsoid with depolarization tensor $`R(\pi/4)\operatorname{diag}(L_x, L_y)R(\pi/4)^T`$ ($`L_x \neq L_y`$) produces a $`2\times 2`$ $`\mathbb{T}`$-matrix with both symmetric off-diagonal coupling $`t_S`$ and antisymmetric gyrotropic coupling $`i t_A`$, yielding $`e_x - a_x = 16\rho^2\operatorname{Im}(t_S^* t_A) = \Theta((k_0^3 V)^2)`$ in the self-TR linear basis (verified log-log slope $`1.99960`$ vs $`0.99960`$ for the circular channel in `verify_all.py`, Part 4.4).

---

## 6. Theorem 4: Reactive-Power Tightening & Universal 10-Variable Coupled Two-Scenario Dual SDP Hierarchy

For weakly lossy subwavelength dielectrics ($`\operatorname{Re}\chi \succ 0`$, $`\chi'' \ll \chi'`$), both $`\zeta = |\chi|^2/\chi''`$ and $`\gamma = |g|/\chi''`$ can be large, yet Maxwell's equations forbid quasistatic resonances because $`\operatorname{Sym}\Gamma_0|_{\Omega}`$ and $`\operatorname{Sym}\xi = -\operatorname{Sym}(\chi^{-1})`$ share the same negative sign. Incorporating reactive power conservation and multi-scenario cross-correlation constraints (following Miller & Monticone, arXiv:2605.24738, Ch. 5; Molesky et al., PRR 2, 033172, 2020; Shim et al., arXiv:2112.10816) closes this gap completely.

**Theorem 4 (Closed-Form Reactive-Power Bound & Universal Coupled Dual SDP).**
1. *(Closed-form subwavelength dielectric bound):* Whenever $`R_1 := -\operatorname{Sym}(\Gamma_0|_{\Omega} + \xi) \succ 0`$ on $`\Omega`$ (which holds for every subwavelength dielectric with $`\lambda_{\min}(\operatorname{Sym}\chi^{-1}) > \lambda_{\max}(\operatorname{Sym}\Gamma_0|_{\Omega})`$),

   ```math
   a_i \le 4\,\lambda_{\max}\bigl(R_1^{-1/2} (\operatorname{Asym}\xi) R_1^{-1/2}\bigr)\,\langle \mathbf{v}_i | R_1^{-1} | \mathbf{v}_i \rangle,
   ```

   and analogously for $`e_i`$ with $`R_2 := -\operatorname{Sym}(\Gamma_0|_{\Omega} + \xi^{\mathcal{R}})`$. In the quasistatic dielectric limit ($`-\operatorname{Sym}\Gamma_0 \succeq 0`$, isotropic $`\chi = \chi' + i\chi''`$, $`\chi' > 0`$), this simplifies to $`a_i \le 4\frac{\chi''|\chi|^2}{(\chi')^2}\rho_i \approx 4\chi''\rho_i \le \frac{2}{3\pi}\chi'' k_0^3 V`$, which is **tight** for a subwavelength dielectric needle.
2. *(Universal 10-real-variable coupled two-scenario dual SDP):* For a prescribed constitutive tensor $`\chi`$ arbitrarily patterned inside $`\Omega`$ ($`\chi(\mathbf{r}) \in \{0, \chi\}`$), let $`A_1 := \Gamma_0|_{\Omega} + \xi`$, $`A_2 := \Gamma_0|_{\Omega} + \xi^{\mathcal{R}}`$, $`W_1 := \operatorname{Asym}\xi`$, $`W_2 := \operatorname{Asym}\xi^{\mathcal{R}}`$. Every physically realizable polarization pair $`\mathbf{x} = (\phi_1, \phi_2)^T`$ obeys the 4 global domain-oblivious complex quadratic constraints (self + single-structure cross-correlation) and the exact diagonal-reciprocity linear constraint (Lemma 1(4)):

   ```math
   \phi_1^\dagger A_1 \phi_1 + \phi_1^\dagger \mathbf{v}_i = 0, \quad \phi_2^\dagger A_2 \phi_2 + \phi_2^\dagger \mathbf{v}_i = 0, \quad \phi_2^\dagger A_1 \phi_1 + \phi_2^\dagger \mathbf{v}_i = 0, \quad \phi_1^\dagger A_2 \phi_2 + \phi_1^\dagger \mathbf{v}_i = 0, \quad \tilde{\mathbf{v}}_i^\dagger(\phi_1 - \phi_2) = 0.
   ```

   For any real weights $`(c_a, c_e) \in \mathbb{R}^2`$ (sweeping $`(c_a, c_e) = (\cos\theta, \sin\theta)`$ to trace the entire convex hull of attainable pairs $`(a_i, e_i)`$, with $`(1, -1)`$ and $`(-1, 1)`$ bounding $`a_i - e_i`$ and $`e_i - a_i`$), and any dual multipliers $`\mathbf{z} = (z_1, z_2, z_{21}, z_{12}) \in \mathbb{C}^4`$, $`w \in \mathbb{C}`$ satisfying the Hermitian positive-definiteness condition

   ```math
   Q(\mathbf{z}) := \begin{pmatrix} z_1 A_1 + z_1^* A_1^\dagger - 4 c_a W_1 & z_{12} A_2 + z_{21}^* A_1^\dagger \\ z_{21} A_1 + z_{12}^* A_2^\dagger & z_2 A_2 + z_2^* A_2^\dagger - 4 c_e W_2 \end{pmatrix} \succ 0,
   ```

   the emitter obeys the Cholesky-certifiable rigorous upper bound

   ```math
   c_a a_i + c_e e_i \le \inf_{\substack{\mathbf{z} \in \mathbb{C}^4,\; w \in \mathbb{C} \\ Q(\mathbf{z}) \succ 0}} \mathbf{b}(\mathbf{z}, w)^\dagger Q(\mathbf{z})^{-1} \mathbf{b}(\mathbf{z}, w), \qquad \mathbf{b}(\mathbf{z}, w) := \begin{pmatrix} -(z_1 + z_{12})\mathbf{v}_i - w^*\tilde{\mathbf{v}}_i \\ -(z_2 + z_{21})\mathbf{v}_i + w^*\tilde{\mathbf{v}}_i \end{pmatrix}.
   ```

   *Hierarchical local refinement* is obtained directly by inserting arbitrary spatially local subdomain/voxel projectors $`\mathbb{D}_k`$ ($`k = 1, \dots, K`$, $`\sum_k \mathbb{D}_k = I`$) into the four quadratic constraints ($`A_1 \mapsto \mathbb{D}_k A_1`$, $`A_2 \mapsto \mathbb{D}_k A_2`$, $`\mathbf{v}_i \mapsto \mathbb{D}_k \mathbf{v}_i`$).

*Proof.*
(1) Taking the real part of $`\langle \phi_1 | (\Gamma_0 + \xi)\phi_1 \rangle = -\langle \phi_1 | \mathbf{v}_i \rangle`$ gives $`\langle \phi_1 | R_1 | \phi_1 \rangle = \operatorname{Re}\langle \mathbf{v}_i | \phi_1 \rangle \le \|R_1^{-1/2}\mathbf{v}_i\|\|R_1^{1/2}\phi_1\|`$, whence $`\langle \phi_1 | R_1 | \phi_1 \rangle \le \langle \mathbf{v}_i | R_1^{-1} | \mathbf{v}_i \rangle`$. Bounding $`4\langle \phi_1 | W_1 | \phi_1 \rangle \le 4\lambda_{\max}(R_1^{-1/2} W_1 R_1^{-1/2})\langle \phi_1 | R_1 | \phi_1 \rangle`$ yields the result.

(2) Because $`\phi_1(\mathbf{r}) = \phi_2(\mathbf{r}) = 0`$ on $`\Omega \setminus \Omega_s`$ and $`(\Gamma_0 + \xi)\phi_1 + \mathbf{v}_i = 0`$, $`(\Gamma_0 + \xi^{\mathcal{R}})\phi_2 + \mathbf{v}_i = 0`$ on $`\Omega_s`$, all four quadratic expressions vanish identically for every subset $`\Omega_s \subseteq \Omega`$, and $`\tilde{\mathbf{v}}_i^\dagger(\phi_1 - \phi_2) = 0`$ holds identically by Lemma 1(4). Forming the real Lagrangian

$$
\mathcal{L}(\mathbf{x}; \mathbf{z}, w) = c_a a_i + c_e e_i - 2\operatorname{Re}\bigl[z_1(\phi_1^\dagger A_1 \phi_1 + \phi_1^\dagger\mathbf{v}_i) + z_2(\phi_2^\dagger A_2 \phi_2 + \phi_2^\dagger\mathbf{v}_i) + z_{21}(\phi_2^\dagger A_1 \phi_1 + \phi_2^\dagger\mathbf{v}_i) + z_{12}(\phi_1^\dagger A_2 \phi_2 + \phi_1^\dagger\mathbf{v}_i) + w\tilde{\mathbf{v}}_i^\dagger(\phi_1 - \phi_2)\bigr]
$$

reduces identically to $`-\mathbf{x}^\dagger Q(\mathbf{z})\mathbf{x} + 2\operatorname{Re}\bigl(\mathbf{b}(\mathbf{z}, w)^\dagger \mathbf{x}\bigr)`$. Whenever $`Q(\mathbf{z}) \succ 0`$, completing the square yields $`\max_{\mathbf{x}} \mathcal{L}(\mathbf{x}; \mathbf{z}, w) = \mathbf{b}(\mathbf{z}, w)^\dagger Q(\mathbf{z})^{-1}\mathbf{b}(\mathbf{z}, w)`$, which rigorously upper-bounds $`c_a a_i + c_e e_i`$ for every physically feasible $`\mathbf{x}`$. Notice that taking $`(z_1, z_2, z_{21}, z_{12}) = (-i, -i, +i, +i)`$ cancels $`\mathbf{v}_i`$ and recovers the exact two-field Maxwell identity underlying Theorem 2 as a special dual ray. $`\square`$

---

## 7. Quantitative 3D Full-Wave Verification Summary

All symbolic identities, high-precision tables, 3D coupled-dipole ensembles (300 random inhomogeneous electric-only and 100 random $`6\times 6`$ bianisotropic scatterers across multiple size scales), exact physical saturation witnesses, and 19-voxel 3D finite-volume Maxwell benchmarks are independently verified in `verify_all.py` (full log in `verification_output.txt`; **zero violations** across every test, total runtime $`18.8\text{ s}`$).

Key highlights from the 19-voxel 3D full-wave finite-volume benchmark (200 binary-patterned 3D designs per regime, all with $`\gamma = 1`$, where passivity allows $`a_i, e_i, |e_i - a_i| \le 1`$ and Theorem 2 caps $`|e_i - a_i| \le \Delta_{\max}(1) = 0.60057`$):

| 3D Regime ($`\gamma = 1`$) | Channel | Best of 200 3D Designs $`(a, e, a-e)`$ | Thm 1 & Thm 2 Analytic $`(a, e, \vert e-a\vert )`$ | 10-Var Cholesky-Certified SDP $`(a, e, a-e, e-a)`$ |
| :--- | :--- | :--- | :--- | :--- |
| Gyrotropic Dielectric ($`k_0 R = 0.25`$, $`\varepsilon_\perp = 5 + 0.05i`$, $`g = 0.05`$) | Circular $`\mathrm{TM}_{1+}`$ | $`(1.591\times 10^{-4},\, 1.553\times 10^{-4},\, 3.747\times 10^{-6})`$ | $`(1.000,\, 1.000,\, 0.6006)`$ | $`(1.723\times 10^{-4},\, 1.702\times 10^{-4},\, 3.840\times 10^{-6},\, 6.511\times 10^{-7})`$ |
| Gyrotropic Dielectric ($`k_0 R = 0.25`$) | Linear self-TR $`\mathrm{TM}_{1x}`$ | $`(1.584\times 10^{-4},\, 1.584\times 10^{-4},\, 3.09\times 10^{-9})`$ | $`(1.000,\, 1.000,\, 0.6006)`$ | $`(1.713\times 10^{-4},\, 1.713\times 10^{-4},\, 6.740\times 10^{-7},\, 6.740\times 10^{-7})`$ |
| Magnetized Plasmonic ($`k_0 R = 0.35`$, $`\chi_\perp = -2.5 + 0.4i`$, $`g = 0.4`$) | Circular $`\mathrm{TM}_{1+}`$ | $`(0.3108,\, 0.1510,\, 0.2070)`$ | $`(0.5544,\, 0.3475,\, 0.4265)`$ | $`(0.5469,\, 0.3166,\, 0.4159,\, 0.2143)`$ |
| Magnetized Plasmonic ($`k_0 R = 0.35`$) | Linear self-TR $`\mathrm{TM}_{1x}`$ | $`(0.2562,\, 0.2562,\, 2.846\times 10^{-3})`$ | $`(0.4600,\, 0.4600,\, 0.3604)`$ | $`(0.4291,\, 0.4291,\, 2.174\times 10^{-2},\, 2.174\times 10^{-2})`$ |
| Wavelength-Scale Gyrotropic ($`k_0 R = 0.80`$, $`\chi_\perp = -2 + 0.6i`$, $`g = 0.6`$) | Circular $`\mathrm{TM}_{1+}`$ | $`(0.9333,\, 0.4452,\, 0.5499)`$ | $`(1.000,\, 0.8066,\, 0.6006)`$ | $`(0.9980,\, 0.7139,\, 0.6006,\, 0.3585)`$ |
| Wavelength-Scale Gyrotropic ($`k_0 R = 0.80`$) | Linear self-TR $`\mathrm{TM}_{1x}`$ | $`(0.6769,\, 0.6769,\, 4.374\times 10^{-2})`$ | $`(0.9864,\, 0.9864,\, 0.6006)`$ | $`(0.8884,\, 0.8884,\, 0.2158,\, 0.2158)`$ |

Notable takeaways from the table:
- In the **subwavelength dielectric** regime, the 10-variable coupled dual SDP tightens the optical-theorem-only contrast bound by **$`> 1.5 \times 10^5\times`$** and comes within **$`2.5\%`$** of the exact 3D multi-voxel designs ($`3.840\times 10^{-6}`$ vs $`3.747\times 10^{-6}`$).
- In the **plasmonic self-TR linear** regime, including the exact diagonal reciprocity constraint $`\langle \tilde{\mathbf{v}}_i | (\phi_1 - \phi_2) \rangle = 0`$ tightens the contrast bound by **$`14.6\times`$** (from $`0.3171`$ down to $`0.02174`$).
- In the **wavelength-scale circular** regime, random binary 3D patterns already reach $`a - e = 0.5499`$ against the exact universal ceiling $`0.60057`$, while the opposite contrast $`e - a \le 0.3585`$ reflects the broken directional symmetry under fixed magnetic bias.

---

## Verified Sources Opened

- O. D. Miller and F. Monticone, *"Fundamental limits in photonics and electromagnetics: a tutorial,"* arXiv:2605.24738v2 (2026) — posing paper (Open Question in Sec. 4.3, "Scattering matrices: Changing the basis"; integral-equation and conservation-law framework in Secs. 1 & 5).
- C. Guo and S. Fan, *"Majorization theory for unitary control of optical absorption and emission,"* Phys. Rev. Lett. **130**, 146202 (2023), and *"Unitary control of partially coherent waves. I. Absorption,"* Phys. Rev. B **110**, 035430 (2024) / arXiv:2408.05637.
- Y. Park, V. S. Asadchy, B. Zhao, C. Guo, J. Wang, and S. Fan, *"Violating Kirchhoff's law of thermal radiation in semitransparent structures,"* ACS Photonics **8**, 2417–2424 (2021) / arXiv:2105.08954.
- S. Molesky, W. Jin, P. S. Venkataram, and A. W. Rodriguez, *"$`\mathbb{T}`$-operator bounds on angle-integrated absorption and thermal radiation for arbitrary objects,"* Phys. Rev. Lett. **123**, 257401 (2019) / arXiv:1907.04418.
- S. Molesky, P. Chao, W. Jin, and A. W. Rodriguez, *"Global $`\mathbb{T}`$ operator bounds on electromagnetic scattering: Upper bounds on far-field cross sections,"* Phys. Rev. Research **2**, 033172 (2020) / arXiv:2001.11531.
- Z. Kuang, L. Zhang, and O. D. Miller, *"Maximal single-frequency electromagnetic response,"* arXiv:2002.00521 (2020).
- Z. Kuang and O. D. Miller, *"Computational bounds to light–matter interactions via local conservation laws,"* Phys. Rev. Lett. **125**, 263607 (2020) / arXiv:2008.13325.
- H. Shim, Z. Kuang, Z. Lin, and O. D. Miller, *"Fundamental limits to multi-functional and tunable nanophotonic response,"* arXiv:2112.10816 (2021).
