# PC-4958 · Conditional cap selection and a two-moment test of tunneling versus no-boundary states

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4958) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11987#issuecomment-8174146027) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-004958-wdw-bunch-davies-hh-vilenkin)

## Model and assumptions

Use the single-mode truncation of [Chataignier, Kiefer and Moniz, Sec. 4.7](https://arxiv.org/abs/2306.14948), with $\hbar=c=1$, $\kappa=4\pi G/3$. The following comparison is of formal perturbative coefficients in the fixed normalization of Eq. (9). For positive curvature take $a=\sqrt{\mathcal K}/(H_0\sin(-\theta))$, $\theta=\sqrt{\mathcal K}\chi$, $\theta\in(-\pi/2,0)$ on the expanding branch. The reduced oscillator is $\hat H_{\rm MS}=(-\partial_v^2+\omega^2v^2)/2$ with $\omega^2=k^2-2H_0^2 a^2$, $k=n\sqrt{\mathcal K}$, appropriate to a de Sitter tensor harmonic ($n\ge3$) or minimally coupled massless spectator ($n\ge2$). The flat limit varies the curvature parameter in this reduced equation at fixed coupling. This comparison does not restore the volume factor of a growing closed spatial slice or include mode couplings. The first-order approximation need not be uniform at a turning point, at a cap endpoint, or in the tails of the field distribution.

For both prescriptions take the same Gaussian solution (21) and analytic continuation of the first-order coefficients around the turning point. Require the complex coefficients of the logarithm of the normalized shape to have finite limits on the smooth cap for HH. We ask exactly which further boundary data the outgoing prescription needs.

## Effective equation

$$\left[\frac{\kappa}{2a^p}\frac{\partial}{\partial a}\left(a^p\frac{\partial}{\partial a}\right) + \frac{a^2(H_0^2 a^2 - \mathcal{K})}{2\kappa} + \hat{H}_{\mathrm{MS}}(a)\right]\Psi(a, v) = 0. \tag{9}$$

**Theorem 1 (Exact $\mathcal{K}$-Dependent Faddeev–Popov Unitarization & Factor-Ordering Invariance).**
*For arbitrary $\mathcal{K} \ge 0$ and arbitrary factor ordering $p \in \mathbb{R}$, write $\Psi_+(a,v) = a^{(1-p)/2}\exp\bigl(\frac{i}{\kappa}S_0(a)\bigr)\psi(a,v)$ on the expanding semiclassical branch $a > a_*$, where $S_0(a) = -\frac{1}{3H_0^2}(H_0^2 a^2 - \mathcal{K})^{3/2}$ solves the $\mathcal{O}(\kappa^{-1})$ Hamilton–Jacobi equation $\frac{1}{2}(S_0')^2 = \frac{1}{2}a^2(H_0^2 a^2 - \mathcal{K})$ with $S_0' = -a\sqrt{H_0^2 a^2 - \mathcal{K}} < 0$. Define the no-coupling conformal-time clock $\chi(a) = -\mathcal{K}^{-1/2}\arcsin(\sqrt{\mathcal{K}}/(H_0 a))$ ($\partial_\chi = -S_0'\partial_a$), the conformal Hubble rate $\mathcal{H}_0(\chi) := \sqrt{H_0^2 a^2 - \mathcal{K}}$, the van Vleck density $F(\chi) := -a S_0'(a) = a^2\mathcal{H}_0(\chi)$, and the coupling kernel*
$$g(\chi) := \frac{1}{F(\chi)\mathcal{H}_0(\chi)} = \frac{1}{a(\chi)^2\bigl(H_0^2 a(\chi)^2 - \mathcal{K}\bigr)} = \frac{H_0^2}{\mathcal{K}^2}\frac{\sin^4(-\sqrt{\mathcal{K}}\chi)}{\cos^2(-\sqrt{\mathcal{K}}\chi)}. \tag{10}$$
*Then:*
1. *The exact phase-transformed WDW equation (9) maps via the Sturm–Liouville identity*
   $$F^{-1/2}\partial_\chi\!\left(\mathcal{H}_0^{-1}\partial_\chi(F^{-1/2}\psi_0)\right) \equiv \partial_\chi\!\left(g(\chi)\partial_\chi\psi_0\right) + 2V_{\mathrm{Q}}^{(1)}(\chi)\psi_0 \qquad (\psi_0 := F^{1/2}\psi) \tag{11}$$
   *and the quantized Faddeev–Popov determinant operator*
   $$\widehat{|\Delta_\chi|^{1/2}} = \left(1 + \frac{\kappa}{2}g(\chi)\hat{H}_{\mathrm{MS}}\right)\frac{1}{\sqrt{a}} + \mathcal{O}(\kappa^2), \qquad \tilde{\psi}(\chi, v) := \left(1 + \frac{\kappa}{2}g(\chi)\hat{H}_{\mathrm{MS}}\right)F(\chi)^{1/2}\psi(\chi, v), \tag{12}$$
   *into the **manifestly unitary effective Schrödinger equation** through $\mathcal{O}(\kappa^1)$:*
   $$i\frac{\partial\tilde{\psi}}{\partial\chi} = \hat{H}_{\mathrm{eff}}(\chi)\tilde{\psi}, \qquad \hat{H}_{\mathrm{eff}}(\chi) = \hat{H}_{\mathrm{MS}} - \frac{\kappa}{2}g(\chi)\hat{H}_{\mathrm{MS}}^2 + \kappa V_{\mathrm{Q}}^{(p)}(\chi) + \mathcal{O}(\kappa^2), \tag{13}$$
   *preserving the Faddeev–Popov inner product $(\Psi_2|\Psi_1)_{\mathrm{FP}} = \int\mathrm{d}v\,\tilde{\psi}_2^*(\chi,v)\tilde{\psi}_1(\chi,v)$ to $\mathcal{O}(\kappa^1)$.*
2. *The factor-ordering parameter $p$ enters **exclusively** through the $v$-independent prefactor $a^{(1-p)/2}$ (absorbed into the auxiliary measure $\int \mathrm{d}a\,a^{p+1}$) and the $v$-independent quantum potential shift*
   $$V_{\mathrm{Q}}^{(p)}(\chi) = V_{\mathrm{Q}}^{(1)}(\chi) - \frac{(1-p)^2}{8 a(\chi)^2}, \qquad V_{\mathrm{Q}}^{(1)}(\chi) := \frac{1}{2 F^{1/2}}\frac{\mathrm{d}}{\mathrm{d}\chi}\!\left(\frac{1}{\mathcal{H}_0}\frac{\mathrm{d}F^{-1/2}}{\mathrm{d}\chi}\right), \tag{14}$$
   *reducing at $\mathcal{K}=0, p=1$ to $V_{\mathrm{Q}}^{(1)} = 9/(8a^2)$ (`arXiv:2306.14948` Eq. (eq:H-eff)). Consequently, all mode-dependent functions $(\Omega_{\mathbf{q};0}, \Omega_{\mathbf{q};1}, \Gamma_{\mathbf{q}})$ and all equal-clock relational mode correlators $\langle\hat{\mathcal{O}}[v_{\mathbf{q}}^m|\chi=s]\rangle_{\mathrm{FP}}$ are **strictly independent of $p$ through $\mathcal{O}(\kappa^1)$**.*

*Proof.* Substituting $\Psi = a^{(1-p)/2}\Psi_{\mathrm{LB}}$ into $a^{-p}\partial_a(a^p\partial_a\Psi)$ gives the exact identity $a^{-p}\partial_a(a^p\partial_a\Psi) = a^{(1-p)/2}\bigl[a^{-1}\partial_a(a\partial_a\Psi_{\mathrm{LB}}) - \frac{(1-p)^2}{4a^2}\Psi_{\mathrm{LB}}\bigr]$. Setting $\Psi_{\mathrm{LB}} = e^{iS_0/\kappa}\psi$ in Eq. (9) eliminates the $\mathcal{O}(\kappa^{-1})$ terms and gives $-iF^{-1/2}\partial_\chi(F^{1/2}\psi) + \hat{H}_{\mathrm{MS}}\psi + \frac{\kappa}{2F}\partial_\chi(\mathcal{H}_0^{-1}\partial_\chi\psi) - \frac{\kappa(1-p)^2}{8a^2}\psi = 0$. Multiplying by $F^{1/2}$ and applying Eq. (11) (whose first-derivative coefficient satisfies $F^{-1/2}(\mathcal{H}_0^{-1}F^{-1/2})' + F^{-1/2}\mathcal{H}_0^{-1}(F^{-1/2})' = (\mathcal{H}_0^{-1}F^{-1})' = g'(\chi)$ identically) yields $i\partial_\chi\psi_0 = \hat{H}_{\mathrm{MS}}\psi_0 + \frac{\kappa}{2}\partial_\chi(g\,\partial_\chi\psi_0) + \kappa V_{\mathrm{Q}}^{(p)}\psi_0$. Substituting the $\mathcal{O}(\kappa^0)$ equation $\partial_\chi\psi_0 = -i\hat{H}_{\mathrm{MS}}\psi_0 + \mathcal{O}(\kappa)$ into the $\mathcal{O}(\kappa)$ term moves $-i\frac{\kappa}{2}\partial_\chi(g\hat{H}_{\mathrm{MS}}\psi_0)$ to the left-hand side, giving $i\partial_\chi\tilde{\psi} = (\hat{H}_{\mathrm{MS}} + \kappa V_{\mathrm{Q}}^{(p)})(1 - \frac{\kappa}{2}g\hat{H}_{\mathrm{MS}})\tilde{\psi} + \mathcal{O}(\kappa^2)$, which is Eq. (13). Classically, $\Delta_\chi = \{\chi(a), C\} = -\kappa p_a/(a^2\mathcal{H}_0) = a^{-1}(1 + \kappa g H_{\mathrm{MS}} + \mathcal{O}(\kappa^2))$ on shell, confirming that Eq. (12) is the exact quantization of $|\Delta_\chi|^{1/2}$. Finally, $V_{\mathrm{Q}}^{(p)}(\chi)$ commutes with all $v_{\mathbf{q}}$ and $\partial/\partial v_{\mathbf{q}}$ and shifts only the overall phase $\arg\mathcal{N}(\chi)$. $\square$

### 2.4 Single-Mode Perturbative Hierarchy Through $\mathcal{O}(\kappa^1)$

Following `arXiv:2306.14948` Sec. 4.7 and `arXiv:2011.06426` Sec. IV.A (single-mode / random-phase truncation of $\hat{H}_{\mathrm{MS}}^2$; inter-mode terms excluded here), the conditional wave function for each mode $\mathbf{q}$ has the perturbative form
$$\tilde{\psi}_{\mathbf{q}}(\chi, v_{\mathbf{q}}) = \mathcal{N}_{\mathbf{q}}(\chi)\exp\!\left[-\frac{1}{2}\Bigl(\Omega_{\mathbf{q};0}(\chi) + \kappa\,\Omega_{\mathbf{q};1}(\chi)\Bigr)v_{\mathbf{q}}^2 - \frac{\kappa}{4}\Gamma_{\mathbf{q}}(\chi)v_{\mathbf{q}}^4\right] + \mathcal{O}(\kappa^2). \tag{15}$$
Inserting Eq. (15) into Eq. (13) yields the exact coupled first-order hierarchy:
$$i\frac{\mathrm{d}\Omega_{\mathbf{q};0}}{\mathrm{d}\chi} = \Omega_{\mathbf{q};0}^2 - \omega_{\mathbf{q}}^2(\chi), \tag{16a}$$
$$i\frac{\mathrm{d}\Gamma_{\mathbf{q}}}{\mathrm{d}\chi} = 4\Omega_{\mathbf{q};0}\Gamma_{\mathbf{q}} + \frac{1}{2}g(\chi)\bigl(\Omega_{\mathbf{q};0}^2 - \omega_{\mathbf{q}}^2\bigr)^2, \tag{16b}$$
$$i\frac{\mathrm{d}\Omega_{\mathbf{q};1}}{\mathrm{d}\chi} = 2\Omega_{\mathbf{q};0}\Omega_{\mathbf{q};1} - 3\Gamma_{\mathbf{q}} - \frac{3}{2}g(\chi)\Omega_{\mathbf{q};0}\bigl(\Omega_{\mathbf{q};0}^2 - \omega_{\mathbf{q}}^2\bigr), \tag{16c}$$
together with the normalization equation $i\partial_\chi\ln\mathcal{N}_{\mathbf{q}} = \frac{1}{2}\Omega_{\mathbf{q}} + \frac{\kappa}{4}g\omega_{\mathbf{q}}^2 - \frac{3\kappa}{8}g\Omega_{\mathbf{q};0}^2 + \kappa V_{\mathrm{Q}}^{(p)}$. The equal-clock Faddeev–Popov relational two-point correlator and power spectrum are (`arXiv:2306.14948` Eq. (eq:PS-corr))
$$\langle v_{\mathbf{q}}^2 \rangle_{\mathrm{FP}}(\chi) = \frac{1 + \kappa\,\delta_{\mathbf{q}}(\chi)}{2\operatorname{Re}\Omega_{\mathbf{q};0}(\chi)} + \mathcal{O}(\kappa^2), \qquad \delta_{\mathbf{q}}(\chi) := -\frac{\operatorname{Re}\Omega_{\mathbf{q};1}(\chi)}{\operatorname{Re}\Omega_{\mathbf{q};0}(\chi)} - \frac{3\operatorname{Re}\Gamma_{\mathbf{q}}(\chi)}{2\bigl(\operatorname{Re}\Omega_{\mathbf{q};0}(\chi)\bigr)^2}. \tag{17}$$

Setting $\Omega_{\mathbf{q};0}(\chi) = -i y_{\mathbf{q}}'(\chi)/y_{\mathbf{q}}(\chi)$ linearizes Eq. (16a) to $y_{\mathbf{q}}'' + \omega_{\mathbf{q}}^2(\chi) y_{\mathbf{q}} = 0$, and simultaneously provides **exact integrating factors** $y_{\mathbf{q}}(\chi)^4$ and $y_{\mathbf{q}}(\chi)^2$ for Eqs. (16b)–(16c):
$$\frac{\mathrm{d}}{\mathrm{d}\chi}\bigl(y_{\mathbf{q}}^4\Gamma_{\mathbf{q}}\bigr) = -\frac{i}{2}g(\chi)\,y_{\mathbf{q}}^4\bigl(\Omega_{\mathbf{q};0}^2 - \omega_{\mathbf{q}}^2\bigr)^2, \tag{18a}$$
$$\frac{\mathrm{d}}{\mathrm{d}\chi}\bigl(y_{\mathbf{q}}^2\Omega_{\mathbf{q};1}\bigr) = 3i\,y_{\mathbf{q}}^2\Gamma_{\mathbf{q}} + \frac{3i}{2}g(\chi)\,y_{\mathbf{q}}^2\Omega_{\mathbf{q};0}\bigl(\Omega_{\mathbf{q};0}^2 - \omega_{\mathbf{q}}^2\bigr). \tag{18b}$$
The general $\mathcal{O}(\kappa^1)$ solution therefore differs from any particular solution by **precisely two complex integration constants** $(C_\Gamma, C_\Omega)$:
$$\Delta\Gamma_{\mathbf{q}}(\chi) = \frac{C_\Gamma}{y_{\mathbf{q}}(\chi)^4}, \qquad \Delta\Omega_{\mathbf{q};1}(\chi) = \frac{C_\Omega}{y_{\mathbf{q}}(\chi)^2} + \frac{3i\,C_\Gamma}{y_{\mathbf{q}}(\chi)^2}\int_{\chi_{\mathrm{ref}}}^\chi\frac{\mathrm{d}\chi'}{y_{\mathbf{q}}(\chi')^2}. \tag{19}$$

---

## 3. Exact Construction of the Three States and Closed-Form Solutions Through $\mathcal{O}(\kappa^1)$

### 3.1 Universal Turning-Point Zero-Residue and Zero-Monodromy Theorem

On closed $S^3$ ($\mathcal{K} > 0$), $g(\chi) = \bigl[a^2(H_0^2 a^2 - \mathcal{K})\bigr]^{-1}$ has a double pole at the turning point $\chi_* = -\pi/(2\sqrt{\mathcal{K}})$ ($a = a_*$). A naive expectation would be that analytically continuing $\Gamma_{\mathbf{q}}$ and $\Omega_{\mathbf{q};1}$ above vs. below $\chi_*$ in the complex $\chi$-plane (corresponding to Hartle–Hawking vs. Vilenkin contours) could pick up a nonzero $2\pi i\,\operatorname{Res}_{\chi_*}$ monodromy, shifting $(C_\Gamma, C_\Omega)$. We now prove this monodromy vanishes identically.

**Theorem 2 (Universal Turning-Point Zero-Residue & Zero-Monodromy Theorem).**
*For **any** configuration-space mode frequency $\omega_{\mathbf{q}}^2(a)$ that is analytic at the simple turning point $a = a_*$ (including exact de Sitter, slow-roll scalar and tensor perturbations, and massive fields) and **any** regular $\mathcal{O}(\kappa^0)$ solution $y_{\mathbf{q}}(\chi)$ with $y_{\mathbf{q}}(\chi_*) \neq 0$, both $\mathcal{O}(\kappa^1)$ right-hand sides in Eqs. (18a)–(18b) have **identically vanishing residues** at $\chi = \chi_*$:*
$$\operatorname{Res}_{\chi = \chi_*}\!\left[-\frac{i}{2}g(\chi)\,y_{\mathbf{q}}^4(\Omega_{\mathbf{q};0}^2 - \omega_{\mathbf{q}}^2)^2\right] = 0, \qquad \operatorname{Res}_{\chi = \chi_*}\!\left[3i\,y_{\mathbf{q}}^2\Gamma_{\mathbf{q}} + \frac{3i}{2}g(\chi)\,y_{\mathbf{q}}^2\Omega_{\mathbf{q};0}(\Omega_{\mathbf{q};0}^2 - \omega_{\mathbf{q}}^2)\right] = 0. \tag{20}$$
*Consequently, $\Gamma_{\mathbf{q}}(\chi)$ and $\Omega_{\mathbf{q};1}(\chi)$ have at most simple poles (no logarithmic branch cuts and zero monodromy) at $\chi = \chi_*$, so analytic continuation above or below the turning point produces the **identical** single-valued meromorphic functions.*

*Proof.* Let $\delta := \chi - \chi_*$. Because $a(\chi)$ is even in $\delta$ around the turning point ($a = a_* + \frac{1}{2}a''(\chi_*)\delta^2 + \mathcal{O}(\delta^4)$), we have $g(\chi) = c_g\,\delta^{-2} + \mathcal{O}(\delta^0)$ (no $\delta^{-1}$ term) and $\frac{\mathrm{d}(\omega_{\mathbf{q}}^2)}{\mathrm{d}\chi}\big|_{\chi_*} = \frac{\mathrm{d}(\omega_{\mathbf{q}}^2)}{\mathrm{d}a}\frac{\mathrm{d}a}{\mathrm{d}\chi}\big|_{\chi_*} = 0$. Using $y_{\mathbf{q}}'' = -\omega_{\mathbf{q}}^2 y_{\mathbf{q}}$, compute the exact identity
$$Q(\chi) := y_{\mathbf{q}}^2(\Omega_{\mathbf{q};0}^2 - \omega_{\mathbf{q}}^2) = i y_{\mathbf{q}}^2\Omega_{\mathbf{q};0}' = y_{\mathbf{q}}'' y_{\mathbf{q}} - (y_{\mathbf{q}}')^2 = -\omega_{\mathbf{q}}^2 y_{\mathbf{q}}^2 - (y_{\mathbf{q}}')^2.$$
Differentiating yields
$$Q'(\chi) = -(\omega_{\mathbf{q}}^2)' y_{\mathbf{q}}^2 - 2 y_{\mathbf{q}}'(y_{\mathbf{q}}'' + \omega_{\mathbf{q}}^2 y_{\mathbf{q}}) = -(\omega_{\mathbf{q}}^2)' y_{\mathbf{q}}^2.$$
Hence $Q'(\chi_*) = 0$, so $Q(\chi) = c_0 + \mathcal{O}(\delta^2)$ with $c_0 = Q(\chi_*)$. Therefore $g(\chi) Q(\chi)^2 = c_g c_0^2\,\delta^{-2} + \mathcal{O}(\delta^0)$ has zero $\delta^{-1}$ coefficient, proving the first identity in Eq. (20). Integrating Eq. (18a) gives $y_{\mathbf{q}}^4\Gamma_{\mathbf{q}} = \frac{i}{2}c_g c_0^2\,\delta^{-1} + \mathcal{O}(\delta^0)$, so the $\delta^{-1}$ coefficient of $3i\,y_{\mathbf{q}}^2\Gamma_{\mathbf{q}}$ is
$$\operatorname{Res}_{\chi_*}(3i\,y_{\mathbf{q}}^2\Gamma_{\mathbf{q}}) = 3i\cdot\frac{1}{y_*^2}\cdot\frac{i}{2}c_g c_0^2 = -\frac{3 c_g c_0^2}{2 y_*^2}.$$
Meanwhile, since $\Omega_{\mathbf{q};0}(\chi) = \Omega_* + \Omega_*'\delta + \mathcal{O}(\delta^2)$ with $i\Omega_*' = Q(\chi_*)/y_*^2 = c_0/y_*^2$, the $\delta^{-1}$ coefficient of $\frac{3i}{2}g(\chi)\Omega_{\mathbf{q};0}(\chi)Q(\chi)$ is
$$\operatorname{Res}_{\chi_*}\!\left(\frac{3i}{2}g\,\Omega_{\mathbf{q};0}\,Q\right) = \frac{3i}{2}c_g c_0\,\Omega_*' = \frac{3}{2}c_g c_0\,(i\Omega_*') = +\frac{3 c_g c_0^2}{2 y_*^2}.$$
The two residues sum identically to zero, proving the second identity in Eq. (20). $\square$

### 3.2 Exact Closed-$S^3$ Solution in the Complex $z = e^{2i\theta}$ Plane

Set $\mathcal{K} = 1, H_0 = 1$ momentarily (restored uniquely by dimensional scaling: $k = n\sqrt{\mathcal{K}}$, $\theta = \sqrt{\mathcal{K}}\chi$, $\Omega_0 \mapsto \sqrt{\mathcal{K}}\Omega_0$, $\Gamma \mapsto \frac{H_0^2}{\sqrt{\mathcal{K}}}\Gamma$, $\Omega_1 \mapsto \frac{H_0^2}{\mathcal{K}}\Omega_1$, $\delta_n \mapsto \frac{H_0^2}{\mathcal{K}^{3/2}}\delta_n$). On closed de Sitter $S^3$, the exact $\mathcal{O}(\kappa^0)$ mode equation $y_n''(\theta) + (n^2 - 2\csc^2(-\theta))y_n(\theta) = 0$ has the exact closed-form fundamental solutions
$$y_n(\theta) = e^{in\theta}\bigl(n - i\cot(-\theta)\bigr), \qquad y_n^*(\theta) = e^{-in\theta}\bigl(n + i\cot(-\theta)\bigr), \tag{21}$$
with constant Wronskian $W(y_n, y_n^*) = y_n (y_n^*)' - y_n' y_n^* = -2i\,n(n^2-1)$. For $y_n(\theta)$, the $\mathcal{O}(\kappa^0)$ Gaussian covariance on the expanding branch is
$$\Omega_{n;0}^{\mathrm{S}^3}(a) = \frac{k(k^2 - \mathcal{K}) - i\,H_0^2 a^2\sqrt{H_0^2 a^2 - \mathcal{K}}}{k^2 + H_0^2 a^2 - \mathcal{K}}, \qquad (k = n\sqrt{\mathcal{K}}), \tag{22}$$
which is positive definite ($\operatorname{Re}\Omega_{n;0}^{\mathrm{S}^3} > 0$) for all $n \ge 2$ and reduces smoothly to Eq. (eq:BD-Omega) of `arXiv:2306.14948` as $\mathcal{K} \to 0^+$.

Introduce the holomorphic coordinate $z := e^{2i\theta}$. Its global geometry unifies all three prescriptions:
- **Lorentzian expanding branch** $\theta \in (-\frac{\pi}{2}, 0)$: lower unit circle $|z| = 1$, running from the turning point $z = -1$ to future infinity $z = +1$.
- **Hartle–Hawking Euclidean cap** ($\sigma_E = -1$, $\theta = -\frac{\pi}{2} + i\tau_E$, $\tau_E \in (0,\infty)$, $a(\tau_E) = \sqrt{\mathcal{K}}/(H_0\cosh\tau_E)$): real interval $z = -e^{-2\tau_E} \in (-1, 0)$ **inside the open unit disk**, with the smooth South Pole $a \to 0$ at **$z = 0$**. Along this contour, $y_n(z) = z^{n/2}\frac{(n-1)z-(n+1)}{z-1} \sim (n+1)z^{n/2} \propto e^{-n\tau_E}$, so the physical perturbation $h_n \propto y_n/a \sim e^{-(n-1)\tau_E} \to 0$ is smooth at the South Pole, uniquely selecting $y_n$.
- **Vilenkin dominant tunneling branch** ($\sigma_E = +1$, $\theta = -\frac{\pi}{2} - i\tau_E$, $\tau_E \in (0,\infty)$): real ray $z = -e^{+2\tau_E} \in (-\infty, -1)$ **outside the unit disk**, with $a \to 0$ at **$z = -\infty$**. Along this ray, $y_n(z) \sim (n-1)z^{n/2} \propto e^{+n\tau_E}$ grows while $y_n^*(z) \propto e^{-n\tau_E}$ vanishes.

In the $z$-coordinate ($\frac{\mathrm{d}}{\mathrm{d}\theta} = 2iz\frac{\mathrm{d}}{\mathrm{d}z}$), we find the exact rational identities:
$$y_n(z)^2\bigl(\Omega_{n;0}^2 - \omega_n^2\bigr) = \frac{8 z^{n+1}\bigl[(n-1)z^2 - (n+1)\bigr]}{(z-1)^4}, \qquad g(z) = \frac{(z-1)^4}{4z(z+1)^2},$$
so the $(z-1)^4$ poles cancel and Eq. (18a) reduces to a **pure rational differential equation** for $U_n(z) := y_n(z)^4\Gamma_n(z)$:
$$\frac{\mathrm{d}U_n}{\mathrm{d}z} = -4 z^{2n}\frac{\bigl[(n-1)z^2 - (n+1)\bigr]^2}{(z+1)^2(z-1)^4}. \tag{23a}$$
Using the Wronskian identity $\frac{1}{y_n(\theta)^2} = \frac{i}{2n(n^2-1)}\frac{\mathrm{d}}{\mathrm{d}\theta}\bigl(\frac{y_n^*}{y_n}\bigr)$ to integrate the $3i\,U_n/y_n^2$ term in Eq. (18b) by parts eliminates the nested integral completely! Since $U_n^{\mathrm{HH}}(z) = \mathcal{O}(z^{2n+1})$ and $y_n^*/y_n = \mathcal{O}(z^{-n})$ at $z = 0$, the South-Pole boundary term vanishes identically ($\mathcal{O}(z^{n+1}) \to 0$), yielding for $V_n(z) := y_n(z)^2\Omega_{n;1}(z)$:
$$V_n^{\mathrm{HH}}(z) = -\frac{3}{2n(n^2-1)}\frac{y_n^*(z)}{y_n(z)}\,U_n^{\mathrm{HH}}(z) + \int_0^z K_n(w)\,\mathrm{d}w, \tag{23b}$$
where $K_n(w) := \frac{3}{2n(n^2-1)}\frac{y_n^*(w)}{y_n(w)}\frac{\mathrm{d}U_n}{\mathrm{d}w} + \frac{3}{4w}g(w)\Omega_{n;0}(w)\,y_n^2(\Omega_{n;0}^2 - \omega_n^2)$. Remarkably, the apparent pole at the zero of $y_n$ ($w_0 = \frac{n+1}{n-1}$) **cancels identically**, leaving $K_n(w) = w^{n-1}Q_K(w)$ with poles *only* at $w = \pm 1$!

**Theorem 3 (Exact Closed-Form Elementary Evaluation & Harmonic-Number Theorem for All $n \ge 2$).**
*On the Hartle–Hawking no-boundary branch ($\sigma_E = -1$), demanding finite complex shape coefficients at the smooth Euclidean South Pole $z = 0$ uniquely fixes $C_\Gamma^{\mathrm{HH}} = C_\Omega^{\mathrm{HH}} = 0$ (since $y_n^{-4} \sim z^{-2n}$ and $y_n^{-2} \sim z^{-n}$ diverge at $z = 0$). Both $U_n^{\mathrm{HH}}(z)$ and $V_n^{\mathrm{HH}}(z)$ are **exact elementary functions** for every integer $n \ge 2$:*
1. *Exact partial-fraction decompositions (verified identically by exact rational algebra):*
   $$\frac{\mathrm{d}U_n}{\mathrm{d}w} = w^{2n}\!\left[-\frac{1}{(w+1)^2} - \frac{2n}{w+1} - \frac{4}{(w-1)^4} + \frac{4(2n-1)}{(w-1)^3} - \frac{4n^2 - 4n + 3}{(w-1)^2} + \frac{2n}{w-1}\right],$$
   $$K_n(w) = w^{n-1}\!\left[\frac{3}{2}n(n-1) + \alpha_2\left(\frac{1}{(w+1)^2} + \frac{n-1}{w+1}\right) + \sum_{k=1}^4\frac{\beta_k}{(w-1)^k}\right],$$
   *where $\alpha_2 = -\frac{3(2n^4-4n^2+1)}{2n(n^2-1)}$, $\beta_4 = \frac{6}{n(n^2-1)}$, $\beta_3 = -\frac{6(n-2)}{n(n^2-1)}$, $\beta_2 = -\frac{6n^2+18n-21}{2n(n^2-1)}$, and $\beta_1 = \frac{3(n-1)(2n^2-3)}{2n(n^2-1)}$.*
2. *The $(w+1)$ poles integrate in one line to pure rational functions with zero $\ln(1+z)$ term (realizing Theorem 2 explicitly):*
   $$-\int_0^z w^{2n}\!\left(\frac{1}{(w+1)^2} + \frac{2n}{w+1}\right)\mathrm{d}w = -\frac{z^{2n+1}}{z+1}, \qquad \int_0^z w^{n-1}\!\left(\frac{1}{(w+1)^2} + \frac{n-1}{w+1}\right)\mathrm{d}w = \frac{z^n}{z+1}.$$
   *The $(w-1)^{-k}$ poles integrate via the elementary recurrence $I_1(m; z) = \ln(1-z) + \sum_{j=1}^m z^j/j$ and $I_k(m; z) = -\frac{z^m}{(k-1)(z-1)^{k-1}} + \frac{m}{k-1}I_{k-1}(m-1; z)$.*
3. *At the two Euclidean South Poles, the regular solution is finite and positive-quartic:*
   $$\lim_{z\to 0^-}\Omega_{n;1}^{\mathrm{HH}}(z) = -\frac{3H_0^2}{2(n+1)\mathcal{K}}, \qquad \Gamma_n^{\mathrm{HH}}(z) \stackrel{z\to 0^-}{\simeq} \frac{4H_0^2 e^{-2\tau_E}}{(n+1)^2(2n+1)\sqrt{\mathcal{K}}} > 0,$$
   $$\lim_{z\to -\infty}\Omega_{n;1}^{\mathrm{HH}}(z) = +\frac{3H_0^2}{2(n-1)\mathcal{K}}, \qquad \Gamma_n^{\mathrm{HH}}(z) \stackrel{z\to -\infty}{\simeq} \frac{4H_0^2 e^{-2\tau_E}}{(n-1)^2(2n-1)\sqrt{\mathcal{K}}} > 0.$$
4. *In the late-time super-Hubble limit $\theta = \sqrt{\mathcal{K}}\chi \to 0^-$ (restoring $\mathcal{K}, H_0$), the exact real parts and relational power-spectrum correction for **every integer $n \ge 2$** are:*
   $$\operatorname{Re}\Gamma_n^{\mathrm{HH}}(\theta) \simeq \frac{H_0^2\,\theta^4}{3\sqrt{\mathcal{K}}}\left[n(n^2-1)\bigl(8H_{2n} - 18 + 8\ln(2|\theta|)\bigr) - 2(n^2 + 2n - 1)\right], \tag{24a}$$
   $$\operatorname{Re}\Omega_{n;1}^{\mathrm{HH}}(\theta) \simeq \frac{H_0^2}{\mathcal K}\,\theta^2\Bigl[5 - 4H_{2n} + 2H_n - 2\ln(2|\theta|)\Bigr], \tag{24b}$$
   $$\boxed{\delta_n^{\mathrm{HH}}(\theta) \simeq \frac{H_0^2}{\mathcal{K}^{3/2}\,n(n^2 - 1)}\left[4 - 2H_n + \frac{n^2 + 2n - 1}{n(n^2 - 1)} - 2\ln(2|\theta|)\right],} \tag{24c}$$
   *where $H_m := \sum_{j=1}^m j^{-1}$ is the $m$-th harmonic number.*

*Proof sketch of (4).* Expanding $z = e^{2i\theta} = 1 + t + \dots$ ($t = 2i\theta$) in $U_n^{\mathrm{HH}}(z)$ and $V_n^{\mathrm{HH}}(z)$, the $t^{-3}$ poles cancel identically in $V_n^{\mathrm{HH}}$ and the $t^{-2}$ poles vanish identically in both $U_n^{\mathrm{HH}}$ and $V_n^{\mathrm{HH}}$. Using $y_n(\theta) = \frac{i}{\theta}[1 + (\frac{n^2}{2}-\frac{1}{3})\theta^2 + \frac{i}{3}n(n^2-1)\theta^3 + \mathcal{O}(\theta^4)]$ and $I_1(m; e^t) = \ln(-t) + H_m + \mathcal{O}(t)$, the rational sums telescope cleanly to Eqs. (24a)–(24b). Substituting into Eq. (17) with $\operatorname{Re}\Omega_{n;0}^{\mathrm{S}^3}(\theta) \simeq \sqrt{\mathcal{K}}\,n(n^2-1)\theta^2$ cancels $H_{2n}$ identically: $-\bigl(-4H_{2n} + 2H_n\bigr) - \frac{3}{2}\cdot\frac{8}{3}H_{2n} = -2H_n$, yielding Eq. (24c). All rational identities are independently verified to exact zero remainder in arbitrary-precision rational arithmetic for $n = 2,\dots,20$ (`verify_all.py`, Module 5). $\square$


For the integral recurrence in Theorem 3 use the displayed reduction for $m>0$, with $I_j(0;z)=((z-1)^{1-j}-(-1)^{1-j})/(1-j)$ for $j>1$. The leading late-time formulas concern coefficient asymptotics only.

## Theorem 4. Fixed-clock flat limit

Convergence to the flat positive-frequency coefficient solution can be taken before the late-time expansion. Fix $\chi<0$, $k>0$ and set $h=k/n$. On $\xi=\chi+it$, $t\ge0$, normalize (21) by $n$ so that
$$Y=e^{ik\xi}(1+i h\cot(h\xi)/k)\ \longrightarrow\ e^{ik\xi}(1+i/(k\xi)).$$
Integrate (18) from $t=\infty$ down this line. The starting values of both products vanish by the cap condition, since $z\to0$. The vertical path remains inside the disk away from the poles. For all sufficiently large $n$, $|Y|$ lies between $e^{-kt}$ and $C e^{-kt}$, by $\operatorname{Im}\cot(h\xi)\le0$ and $|\sin(h\xi)|^2=\sin^2(h\chi)+\sinh^2(ht)$. The same identity bounds $\omega^2$ and $Y'/Y$ uniformly. From (10) and $|\sin w|\le |w|e^{|\operatorname{Im}w|}$ one gets $|g|\le C(1+t)^4 e^{4ht}$. Thus the first integral is dominated by $C(1+t)^4e^{-(4k-4h)t}$ and $|\Gamma|\le C(1+t)^4e^{4ht}$. The second integral has majorant $C(1+t)^4e^{-(2k-4h)t}$. Taking $h\le k/4$ allows dominated convergence in both equations. The limit is the unique flat solution with no growing homogeneous coefficients along the upper imaginary-time ray. Equivalently, integration of the flat sources on this ray selects the nonoscillatory early-time prescription of Sec. 4.7. In fact along a ray with large negative real part the flat rational source factors have power expansions in inverse clock time (allowing polynomial leading terms) beneath exponentially decaying integrands, and the other homogeneous terms add undamped oscillations. The leading late-time coefficient (24c) separately gives $k^3\delta/H_0^2\sim4-2\gamma_E-2\log(-2k\chi)$ in the flat limit by $H_n-\log n\to\gamma_E$.

## Theorem 5. What fixes the outgoing coefficients

In units $\mathcal K=H_0=1$ let $N=n(n^2-1)$, $r=y^*/y$ with the second solution in (21) analytically continued, and $r_*=(-1)^n$ its turning value. Put the reference point for the **differences** (19) at the turning point. Their integrands are regular there even when the particular coefficients have poles. By the Wronskian,
$$
 \Delta\Gamma=A/y^4,\qquad
 \Delta\Omega_1=[B-3A(r-r_*)/(2N)]/y^2 .
$$
The vanishing residues in Theorem 2 allow continuation with the same $A,B$ on both rays. They impose no equation on those constants. The two differences are bounded complex functions as $z\to0^-$ on the subdominant cap if and only if $A=B=0$. Indeed the quartic term first requires $A=0$ since $|y|\sim(n+1)|z|^{n/2}$, then the quadratic term requires $B=0$. Existence and boundedness of the particular solution follow from (23) and Theorem 3. One may even use the weaker conditions $\Delta\Gamma=o(|z|^{-2n})$, $\Delta\Omega_1=o(|z|^{-n})$.

This additional regularity ensures a finite coefficientwise expansion of the complex log shape $\log[\tilde\psi(v)/\tilde\psi(0)]$ on bounded field intervals at the cap, controlling phase gradients as well as probability. It is an optional perturbative boundary condition beyond the Gaussian discussion in [Vilenkin and Yamada, Sec. 2](https://arxiv.org/abs/1808.02032). Neither an outgoing background nor bounded modulus implies it. Indeed $r,y^2$ are real on both Euclidean rays, so imaginary $A,B$ are invisible in the modulus of each branch at first order. This argument concerns the branch shapes and does not impose interference conditions on a superposition.

## Which discrepancies can be measured?

For real $\theta$ on the expanding branch, $u=\operatorname{Re}\Omega_0=N/|y|^2$, and $|\tilde\psi(v)|^2 \propto \exp\bigl(-u v^2 - \kappa(\operatorname{Re}\Omega_1)v^2 - \frac{\kappa}{2}(\operatorname{Re}\Gamma)v^4\bigr) + O(\kappa^2)$. Using $\langle v^{2m}\rangle_0 = (2m-1)!!/(2u)^m$, first-order perturbation theory in $\epsilon = \frac{\kappa}{2}\operatorname{Re}\Gamma$ gives $\Delta\langle v^2\rangle = -\frac{3\epsilon}{2u^3}$ and $\Delta\langle v^4\rangle = -\frac{6\epsilon}{u^4}$, so the connected fourth cumulant is $\langle v^4\rangle_c = \langle v^4\rangle - 3\langle v^2\rangle^2 = -\frac{3\epsilon}{2u^4} + O(\kappa^2) = -\frac{3\kappa}{4u^4}\operatorname{Re}\Gamma + O(\kappa^2)$ (independent of the $O(\kappa)$ quadratic shift $\operatorname{Re}\Omega_1$). Substitution into (17) and this cumulant identity cancels the $r^2$ terms in $\Delta\delta$ and gives
$$
 \Delta\delta=-\frac1N\operatorname{Re}\big[(B+3r_*A/(2N))r\big],\qquad
 \Delta\langle v^4\rangle_c=-\frac{3\kappa}{4u^4}\operatorname{Re}(A/y^4)+O(\kappa^2).
$$
Since $(\arg r)'=-2u<0$, on any open real-clock interval the two-point data alone determine the indicated complex combination, leaving a one-complex-dimensional ambiguity. Equality of the fourth cumulants on that interval forces $A=0$ by the same rotating-phase argument, then equality of variances forces $B=0$. This gives an observable criterion equivalent to cap selection within this hierarchy. For $A=0,B=i$, $\Delta\delta=\operatorname{Im}r/N$ is generically nonzero at finite time despite identical Euclidean branch moduli.


## Scope of the conclusion

Conditional comparison in the reduced Wheeler–DeWitt equation, with the fixed-clock flat limit for the selected coefficients. This leaves selection by a full tunneling path integral, coupled perturbations and uniform endpoint control unresolved.

[Sources and reproduction](README.md)
