# Boundary Interpretation of Designer-Gravity Penrose Violations in Skew-Whiffed DGKT

**Problem:** Physics Commons `PC-5106` (`PC-005106`)  
**Source Problem:** N. Engelhardt and R. Nally, *Cosmic Censorship in the Landscape of SUSY-Broken AdS Vacua*, `arXiv:2611.21722` (2026).

---

## Executive Summary & Main Results

We provide a complete, quantitative, and self-contained three-dimensional boundary resolution of the stability and Penrose-inequality transition observed in the skew-whiffed nonsupersymmetric DGKT $\mathrm{AdS}_4$ vacuum under the AdS-invariant designer-gravity boundary condition $\beta = f\alpha^2$ for the $m^2 L^2 = -2$ tachyonic scalar $\phi = \alpha/r + \beta/r^2 + \cdots$.

Our main results establish a sharp, quantitative bulk–boundary correspondence at two complementary levels—an **exact semiclassical large-$N$ boundary effective theory** on $\mathbb{R} \times S^2$ derived via Legendre transformation and triple-trace factorization, and an **explicit microscopic 3D large-$N$ quantum field theory** (the critical 3D Gross–Neveu CFT on $\mathbb{R}\times S^2$) computed purely from 3D QFT path integrals without bulk gravitational input:

1. **Exact Consistent Truncation & Sharp Bulk–Boundary Threshold (Theorems 1.1, 3.1, 3.2):**
   Within the full eight-field moduli space of skew-whiffed DGKT on $T^6/\mathbb{Z}_3^2$, the tachyonic geodesic passing from the UV false vacuum $q_0$ ($\phi = 0$, $m^2 L^2 = -2$) to the two degenerate global IR minima $q_\pm$ ($\phi = \pm \phi_{\mathrm{IR}} = \pm\sqrt{\frac{7}{2}}\ln\frac{1+\sqrt{5}}{2} \approx \pm 0.900265$) is an **exact, totally geodesic, one-field consistent truncation** ($\nabla_\perp V \equiv 0$, transverse covariant Hessian $m_\perp^2 L^2 \ge 18$ everywhere along the geodesic) with closed-form scalar potential
   $$
   L^2 V(\phi) = 4\cosh^7\!\left(\sqrt{\frac{2}{7}}\,\phi\right) - 7\cosh^5\!\left(\sqrt{\frac{2}{7}}\,\phi\right).
   $$
   The unique holographic RG domain-wall fake superpotential $P_c(\phi) = P_-^{\mathrm{IR}}(\phi)$ connecting $q_0$ to $q_\pm$ determines the **exact critical cubic multitrace coupling**
   $$
   s_c = 0.91917004\ldots \;\in\; \left(\frac{4}{5},\; 1\right),
   $$
   which coincides to all computed digits with the large-VEV scaling limit $s_c = \lim_{|\alpha|\to\infty} \frac{-\beta_0(\alpha)}{\alpha^2} = \lim_{|\alpha|\to\infty} \frac{3 W_0(\alpha)}{|\alpha|^3}$ of the undeformed boundary effective potential $W_0(\alpha)$ on $\mathbb{R}\times S^2$.
   - **Sufficiency ($|f| \le s_c$):** Gluing $P_c(|\phi|)$ for $|\phi| \le \phi_{\mathrm{IR}}$ continuously in $C^1$ to the constant $P_{\mathrm{IR}} = L^{-1}\sqrt{25\sqrt{5}/48}$ for $|\phi| \ge \phi_{\mathrm{IR}}$ constructs an explicit global $C^1$ weak fake superpotential proving **both** the Positive Mass Theorem ($M \ge 0$) and the spherical $\mathrm{AdS}_4$ Penrose inequality ($\mathcal{R} \le 1$) for **all** $|f| \le s_c$ in the tachyon truncation (strictly containing the eight-field bound $|f| \le 4/5$ of `arXiv:2611.21722`).
   - **Necessity ($|f| > s_c$):** By an explicit **Collar-Gluing Converse Theorem** (Theorem 3.2), deforming only the subleading $1/r^2$ mode of any static soliton ($r_0 = 0$) or hairy black hole ($r_0 > 0$) on a distant collar $[R_1, 2 R_1]$ yields smooth, untrapped-exterior initial data obeying $\beta = f\alpha^2$ with conserved mass
     $$
     M(r_0, \alpha; R_1) = r_0 + \frac{r_0^3}{L^2} + \frac{1}{L^2}\!\left[W_0(\alpha; r_0) + \frac{f}{3}\alpha^3\right] + O(R_1^{-1}).
     $$
     Consequently, for **every** $|f| > s_c$ (demonstrated explicitly at $f = 0.95 < 1$ as well as $f = 1$), both the Positive Mass Theorem and the spherical AdS Penrose inequality fail. Combining with the global eight-field bound of `arXiv:2611.21722` gives the rigorous eight-field bracket
     $$
     \frac{4}{5} \;\le\; f_{\mathrm{crit}}^{\mathrm{8D}} \;\le\; s_c = 0.91917004\ldots \;<\; 1.
     $$

2. **Resolution of the Hairy-Black-Hole Caveat (Theorem 3.3):**
   Because $-\beta_{\mathrm{BH}}(\alpha; r_0)/\alpha^2$ decreases strictly monotonically from $+\infty$ to $s_c$ for every horizon radius $r_0 > 0$, **no static spherical hairy black holes exist at all for $|f| \le s_c$**, and for every $|f| > s_c$ the unique static spherical hairy black hole at radius $r_0$ sits at the sphaleron barrier maximum with $M_{\mathrm{hairy}} > M_{\mathrm{SAdS}}(r_0)$, i.e., **strictly lower entropy** $S_{\mathrm{hairy}} < S_{\mathrm{SAdS}}(M_{\mathrm{hairy}})$. Thus **no super-entropic static spherical hairy black holes exist at any $f \in \mathbb{R}$**, proving that the Schwarzschild–AdS Penrose inequality is the exact strongest spherical Penrose inequality in this theory (resolving the caveat noted in Sec. 3.4 of `arXiv:2611.21722`).

3. **Exact Boundary Observable & Microcanonical Entropy Criterion (Section 4):**
   In the **alternate ($\Delta_- = 1$) quantization** on $\mathbb{R}\times S^2$, $\beta = f\alpha^2$ adds the classically marginal cubic triple-trace deformation $\Delta S_{\mathrm{E}} = \frac{L^2}{8\pi G_N}\int_{\mathbb{R}\times S^2} d^3x\sqrt{\gamma}\,\frac{f}{3}\alpha^3$, shifting the large-$N$ boundary effective potential to $\mathcal{V}_f(\alpha) = W_0(\alpha) + \frac{f}{3}\alpha^3$. Identifying apparent horizon area $A[\sigma]/(4 G_N)$ with the boundary Engelhardt–Wall simple entropy $S^{\mathrm{simple}}[\rho]$, the spherical AdS Penrose inequality $\mathcal{R} \le 1$ is equivalent to the **microcanonical entropy comparison criterion**
   $$
   \Delta S_{\max}(E; f) \;\equiv\; \sup_{\substack{\rho:\,\mathrm{Tr}(\rho H_f) = E}} S^{\mathrm{simple}}[\rho] - S_{\mathrm{SAdS}}(E) \;\le\; 0,
   $$
   governed at fixed condensate $\langle\mathcal{O}_1\rangle \propto \alpha$ by
   $$
   S_{\mathrm{bdy}}(E, \alpha; f) = S_{\mathrm{SAdS}}\!\left(E - \Delta E_{\mathrm{cond}}(\alpha, S; f)\right), \qquad \Delta E_{\mathrm{cond}}(\alpha, S; f) = \frac{1}{2 G_N L^2}\!\left[W_0(\alpha; r_0(S)) + \frac{f}{3}\alpha^3\right].
   $$
   - **Safety ($|f| \le s_c$, hence $|f| \le 4/5$):** $\mathcal{V}_f(\alpha) \ge \frac{s_c - |f|}{3}|\alpha|^3 \ge 0$ globally; activating any condensate costs positive energy $\Delta E_{\mathrm{cond}} > 0$, depriving the thermal sector of energy and forcing $S_{\mathrm{bdy}}(E, \alpha; f) < S_{\mathrm{SAdS}}(E)$ ($\Delta S_{\max} = 0$, $\mathcal{R} \le 1$). At $f = 4/5$, $r_0 = 1$, $\alpha = -3$: $M_{\min} = 3.5675 > 2$, $\mathcal{R}_{\max} = 0.5814 < 1$.
   - **Violation ($|f| > s_c$, hence $f = 1$):** $\mathcal{V}_f(\alpha) \sim -\frac{|f|-s_c}{3}|\alpha|^3 \to -\infty$ along $\operatorname{sgn}(f)\alpha \to -\infty$. Past a finite sphaleron barrier ($|\alpha_*| = 1.4798$, zero-crossing $|\alpha_0| = 2.4310$ at $f = 1$), the negative cubic multitrace potential **releases energy** $-\Delta E_{\mathrm{cond}} > 0$ into the chaotic thermal bath ($E_{\mathrm{th}} = E - \Delta E_{\mathrm{cond}} > E$), causing the fixed-$E$ microcanonical entropy to exceed $S_{\mathrm{SAdS}}(E)$ and diverge ($\Delta S_{\max}(E; f) = +\infty$, with finite-entropy states even at $E \le 0$). Quantitatively, at $f = 1$, $r_0 = 1$, $\alpha = -3$, the fixed-horizon boundary potential predicts $M_{\min} = 1.7675$ ($\mathcal{R}_{\max} = 1.1338$), matching the explicit bulk Penrose-violating initial data of `arXiv:2611.21722` ($M = 1.7738$, $\mathcal{R} = 1.1296$) to $0.36\%$.

4. **Microscopic 3D Large-$N$ Field Theory Realization (Section 5, Theorem 5.1):**
   In the explicit 3D large-$N$ critical Gross–Neveu CFT on $\mathbb{R}\times S^2$ (with $N$ 4-component Dirac fermions and the $\mathbb{Z}_2$-odd $\Delta_- = 1$ auxiliary primary $\sigma$), the exact zeta-regularized vacuum energy $E_0^{\mathrm{GN}}(\sigma) = N\bigl[\sigma^2 + 4\sum_{\ell=1}^\infty (\ell^2 + \frac{\sigma^2}{2} - \ell\sqrt{\ell^2 + \sigma^2})\bigr]$ satisfies $E_0^{\mathrm{GN}}(\sigma) > \frac{4}{3}N|\sigma|^3$ for all $\sigma \neq 0$ with large-$|\sigma|$ expansion $\frac{4}{3}N|\sigma|^3 + \frac{1}{3}N|\sigma| + O(|\sigma|^{-1})$. Under the marginal cubic deformation $\Delta H = \frac{4}{3}N\lambda\sigma^3$, we prove analytically that for all $|\lambda| \le 1$, $E \ge 0$ and $S_{\mathrm{GN}}(E, \sigma; \lambda) < S_{\mathrm{GN}}(E, 0)$ strictly, whereas for $|\lambda| > 1$, $S_{\mathrm{GN}}(E, \sigma; \lambda) \sim 4 N \Phi_S(\tau_*(\lambda))|\sigma|^2 \to +\infty$ exceeds $S_{\mathrm{GN}}(E, 0)$ at every fixed energy $E \in \mathbb{R}$ (including $E \le 0$). Matching the normalization-independent CFT invariant $\mathcal{J} = A_3\sqrt{c_{\mathrm{th}}}/A_2^{3/2}$ via an active coupled-sector fraction $p = (4\sqrt{\zeta(3)}/\mathcal{J}_{\mathrm{DGKT}})^2 \approx 0.059936$ reproduces both $S_{\mathrm{SAdS}}(T)$ and the exact bulk threshold $s_c = 0.91917004$.

5. **Quantization & Regime of Validity (Section 6):**
   The boundary interpretation holds in the **alternate ($\Delta_- = 1$) quantization** in the **parametric large-$F_4$-flux limit** $|e_i| \sim n \gg 1$ ($|m_0|, |p| = O(1)$, D6-free flux sector of Marchesano–Quirant–Zatti), where $N_{\mathrm{eff}} \sim L^2/G_N \sim n^{9/2} \gg 1$, $g_s \sim n^{-3/4} \ll 1$, $\mathcal{V}_0 \sim n^{3/2} \gg 1$, and parametric scale separation $M_{\mathrm{KK}} L \sim n^{1/2} \gg 1$ holds. All soliton and hairy-black-hole bulk profiles remain strictly inside $|\phi| < \phi_{\mathrm{IR}} \approx 0.9003$ (bounded moduli-space excursion and $O(L^{-2})$ curvature), and the 3D effective description applies up to the KK cutoff $|\alpha| \ll M_{\mathrm{KK}} L \sim n^{1/2}$—globally in time for $|f| \le s_c$ (and $|f| \le 4/5$ in the full eight-field EFT), and on the pre-crunch Wheeler–DeWitt patch / metastable lifetime for $|f| > s_c$.

---

## 1. Exact 4D Effective Action and Consistent Truncation of Skew-Whiffed DGKT

### 1.1 Eight-Field Effective Theory

Following DeWolfe–Giryavets–Kachru–Taylor (`hep-th/0505160`), Narayan–Trivedi (`1002.4498`), and Engelhardt–Nally (`2611.21722`, Sec. 5), the four-dimensional low-energy effective action for the untwisted Kähler moduli $t_i = b_i + i v_i$ ($i = 1, 2, 3$) and the universal axion-dilaton $N = \xi + i\sigma$ ($\sigma = \sqrt{2} e^{-D}$) of massive type IIA on the $T^6/\mathbb{Z}_3^2$ orientifold (intersection number $\kappa = 81$, Calabi–Yau volume $\mathcal{V} = \kappa v_1 v_2 v_3$) is
$$
S_{\mathrm{4D}} = \frac{1}{8\pi G_N} \int d^4x \sqrt{-g} \left[ \frac{1}{2} R - \frac{1}{2} G_{IJ}(\phi)\,\partial_\mu \phi^I \partial^\mu \phi^J - V(\phi) \right],
$$
where $G_{IJ} d\phi^I d\phi^J = 2 K_{a\bar b} d\Phi^a d\bar\Phi^{\bar b}$ is determined by the Kähler potential
$$
K = -\ln(8\kappa v_1 v_2 v_3) - 4\ln\sigma + \ln 4,
$$
which gives the exact product hyperbolic metric on $(\mathbb{H}^2)^4$:
$$
G_{IJ} d\phi^I d\phi^J = \frac{1}{2}\sum_{i=1}^3 \frac{db_i^2 + dv_i^2}{v_i^2} + 2\,\frac{d\xi^2 + d\sigma^2}{\sigma^2}.
$$
With integer flux quanta $m_0 p < 0$ (O6 tadpole bound) and $m_0 e_i > 0$ (skew-whiffed nonsupersymmetric sign choice; without loss of generality take $m_0 > 0, e_i > 0, p < 0$), the F-term potential is
$$
V = \frac{2}{\mathcal{V}\sigma^4}\left[\frac{p^2\sigma^2}{4} + 2 m_0 p \mathcal{V}\sigma + m_0^2\mathcal{V}^2\left(1 + \sum_{i=1}^3 \frac{b_i^2}{v_i^2}\right) + \left(\sum_{i=1}^3 e_i b_i - p\xi - m_0\kappa b_1 b_2 b_3\right)^2 + \sum_{\mathrm{cyc}} v_i^2 (e_i - m_0\kappa b_j b_k)^2\right].
$$
The UV nonsupersymmetric AdS$_4$ vacuum $q_0$ sits at $b_i = \xi = 0$ and
$$
v_{i,0} = \frac{1}{|e_i|}\sqrt{\frac{5}{3}\left|\frac{e_1 e_2 e_3}{\kappa m_0}\right|}, \qquad \sigma_0 = \frac{\sqrt{2}}{|p|}\sqrt{\frac{160}{27}\left|\frac{e_1 e_2 e_3}{\kappa m_0}\right|}, \qquad V_0 = -\frac{3}{L^2} = -\sqrt{\frac{4}{15}}\left(\frac{27}{160}\right)^2 \frac{p^4 \kappa^{3/2} |m_0|^{5/2}}{|e_1 e_2 e_3|^{3/2}},
$$
with canonically normalized mass spectrum $m^2 L^2 = (-2, 18, 18, 18, 40, 40, 40, 70)$, while the two $\mathbb{Z}_2$-symmetric global minima $q_\pm$ sit at
$$
t_i = \frac{v_{i,0}}{\sqrt{5}}(\pm 1 + 2i), \qquad N = \frac{\sigma_0}{\sqrt{5}}(\mp 1 + 2i), \qquad V_\pm = \frac{25\sqrt{5}}{48} V_0 = -\frac{25\sqrt{5}}{16 L^2},
$$
with $m^2 L_{\mathrm{IR}}^2 = (6, 18, 18, 18, 48, 48, 48, 96)$.

### 1.2 Exact One-Field Consistent Truncation

**Theorem 1.1 (Exact Totally Geodesic Consistent Truncation).**  
*Define the unit-speed geodesic $\gamma : \mathbb{R} \to (\mathbb{H}^2)^4$ parameterized by the canonically normalized tachyon coordinate $\phi \in \mathbb{R}$ via $d \equiv \sqrt{\frac{2}{7}}\,\phi$:*
$$
b_i(\phi) = v_{i,0}\tanh d, \qquad v_i(\phi) = v_{i,0}\operatorname{sech} d \quad (i=1,2,3), \qquad \xi(\phi) = -\sigma_0\tanh d, \qquad \sigma(\phi) = \sigma_0\operatorname{sech} d.
$$
*Then:*
1. *$\gamma$ is a unit-speed geodesic of $G_{IJ}$ ($G_{IJ}\dot\gamma^I\dot\gamma^J \equiv 1$, $\nabla_{\dot\gamma}\dot\gamma = 0$) passing through $q_0 = \gamma(0)$ and $q_\pm = \gamma(\pm\phi_{\mathrm{IR}})$ with $\phi_{\mathrm{IR}} = \sqrt{\frac{7}{2}}\ln\frac{1+\sqrt{5}}{2} = 0.9002648899\ldots$.*
2. *The transverse gradient vanishes identically along the entire geodesic: $(\nabla_\perp V)(\gamma(\phi)) \equiv 0$ for all $\phi \in \mathbb{R}$. Hence $\gamma$ defines an exact one-field consistent truncation of the eight-field DGKT EFT to Einstein gravity coupled to a single real scalar $\phi$.*
3. *Independent of all flux quanta obeying $m_0 e_i > 0$ and $m_0 p < 0$, the exact truncated potential is*
   $$
   L^2 V(\phi) = 4\cosh^7\!\left(\sqrt{\frac{2}{7}}\,\phi\right) - 7\cosh^5\!\left(\sqrt{\frac{2}{7}}\,\phi\right) = \frac{1}{16}\!\left[\cosh\!\left(7\sqrt{\frac{2}{7}}\,\phi\right) - 14\cosh\!\left(3\sqrt{\frac{2}{7}}\,\phi\right) - 35\cosh\!\left(\sqrt{\frac{2}{7}}\,\phi\right)\right].
   $$
4. *All seven transverse covariant Hessian eigenvalues $m_\perp^2 L^2$ are strictly positive and monotonically increasing along $\phi \in [0, \phi_{\mathrm{IR}}]$ (and beyond), satisfying $m_\perp^2 L^2 \ge 18$ everywhere on $[-\phi_{\mathrm{IR}}, \phi_{\mathrm{IR}}]$.*

*Proof.*
1. Each coordinate pair $(b_i/v_{i,0}, v_i/v_{i,0}) = (\tanh d, \operatorname{sech} d)$ (and $(-\xi/\sigma_0, \sigma/\sigma_0)$) traces the unit semicircle $x^2 + y^2 = 1$ in $\mathbb{H}^2$, which is an exact hyperbolic geodesic parameterized by hyperbolic arc length $d$ since $\frac{(dx/dd)^2 + (dy/dd)^2}{y^2} = \frac{\operatorname{sech}^4 d + \operatorname{sech}^2 d \tanh^2 d}{\operatorname{sech}^2 d} = 1$. Summing over the four factors yields $G_{IJ}\dot\gamma^I\dot\gamma^J = (3\cdot\frac{1}{2} + 2)(dd/d\phi)^2 = \frac{7}{2}\cdot\frac{2}{7} = 1$. At $d = \pm\ln\frac{1+\sqrt{5}}{2}$, $\sinh d = \pm\frac{1}{2}$ and $\cosh d = \frac{\sqrt{5}}{2}$, giving $(\tanh d, \operatorname{sech} d) = (\pm 1/\sqrt{5}, 2/\sqrt{5})$, which lands identically on $q_\pm$.
2. Let $A \equiv \sqrt{\frac{e_1 e_2 e_3}{\kappa m_0}}$. At $q_0$, $e_i v_{i,0} = \sqrt{\frac{5}{3}} A$, $m_0\mathcal{V}_0 = \left(\frac{5}{3}\right)^{3/2} A$, and $p\sigma_0 = -\frac{8\sqrt{5}}{3\sqrt{3}} A$. Writing $x = \tanh d$, $y = \operatorname{sech} d$, and $u = y^2 = 1 - x^2$, the prefactor scales as $\frac{2}{\mathcal{V}\sigma^4} = \frac{2}{\mathcal{V}_0\sigma_0^4} y^{-7} = \frac{2}{\mathcal{V}_0\sigma_0^4}\cosh^7 d$, while the five bracketed terms divided by $A^2/27$ become:
   $$
   \begin{aligned}
   T_1 &= 80 u, \\
   T_2 &= -400 u^2, \\
   T_3 &= 125 u^2 (3 - 2u) = 375 u^2 - 250 u^3, \\
   T_4 &= 5(1-u)(5u - 4)^2 = 80 - 280 u + 325 u^2 - 125 u^3, \\
   T_5 &= 15 u(5u - 2)^2 = 60 u - 300 u^2 + 375 u^3.
   \end{aligned}
   $$
   Summing the five polynomials gives exact cancellation of both $u^3$ ($-250 - 125 + 375 = 0$) and $u^2$ ($-400 + 375 + 325 - 300 = 0$), leaving
   $$
   \sum_{k=1}^5 T_k = 80 - 140 u = 20(4 - 7\operatorname{sech}^2 d).
   $$
   At $d = 0$ ($u = 1$), the sum is $-60$, corresponding to $L^2 V_0 = -3$, so dividing by $20$ and multiplying by $\cosh^7 d$ yields $L^2 V(\phi) = 4\cosh^7 d - 7\cosh^5 d$.
3. By permutation symmetry among $(t_1, t_2, t_3)$, the four-dimensional invariant submanifold $b_1/v_{1,0} = b_2/v_{2,0} = b_3/v_{3,0} = x$, $v_1/v_{1,0} = v_2/v_{2,0} = v_3/v_{3,0} = y$, $\xi/\sigma_0 = \tilde x$, $\sigma/\sigma_0 = \tilde y$ is automatically consistent. A direct differentiation of $V(x, y, \tilde x, \tilde y)$ with respect to the three remaining transverse coordinates at $\tilde x = -x$, $\tilde y = y = \sqrt{1-x^2}$ vanishes identically (independently verified numerically to $\|\nabla_\perp V\|_G < 5\times 10^{-9}$ across $\phi \in [0, 1.2]$ in `verify_all.py`, Suite 1, together with the full covariant Hessian spectrum showing $\min m_\perp^2 L^2 \ge 18$). $\square$

Expanding $L^2 V(\phi)$ about $\phi = 0$ and $\phi = \phi_{\mathrm{IR}}$ yields exact Taylor coefficients used below:
$$
L^2 V(\phi) = -3 - \phi^2 + \frac{11}{42}\phi^4 + O(\phi^6),
$$
$$
L^2 V(\phi_{\mathrm{IR}} + \delta) = -\frac{25\sqrt{5}}{16} + \frac{25\sqrt{5}}{16}\delta^2 + \frac{25}{2}\sqrt{\frac{2}{7}}\,\delta^3 + O(\delta^4),
$$
so $L^2 V''(\phi_{\mathrm{IR}}) = 6 L^2 P_{\mathrm{IR}}^2 = \frac{25\sqrt{5}}{8}$ and $L^2 V'''(\phi_{\mathrm{IR}}) = 75\sqrt{\frac{2}{7}}$.

---

## 2. Alternate-Quantization Dictionary and Large-$N$ Boundary Effective Potential

Set $L = 1$ unless restored explicitly for dimensional scaling. In global $\mathrm{AdS}_4$ coordinates with conformal boundary $\mathbb{R}_t \times S^2$ (unit two-sphere of area $4\pi$), the scalar $\phi$ has mass $m^2 L^2 = -2$, lying strictly inside the Breitenlohner–Freedman / Klebanov–Witten alternate-quantization window $-\frac{9}{4} < m^2 L^2 < -\frac{5}{4}$, with scaling dimensions
$$
\Delta_\pm = \frac{3}{2} \pm \sqrt{\frac{9}{4} + m^2 L^2} = 2,\; 1.
$$
Near the conformal boundary $r \to \infty$, every finite-energy solution admits the asymptotic expansion
$$
\phi(r, x) = \frac{\alpha(x)}{r} + \frac{\beta(x)}{r^2} + O(r^{-3}), \qquad F(r) = 1 + r^2 - \frac{\mu(r)}{r}, \qquad \mu(r) = -\frac{\alpha^2}{2} r + M_0 + O(r^{-1}).
$$

### 2.1 Quantization Choices and Conserved Holographic Energy

Following Klebanov–Witten (`hep-th/9905104`), Witten (`hep-th/0112258`), Hertog–Horowitz (`hep-th/0412169`), Henneaux–Martínez–Troncoso–Zanelli (`hep-th/0603185`), and Amsel–Marolf (`hep-th/0605101`):

- **Standard ($\Delta_+ = 2$) quantization** imposes $\alpha = 0$ (Dirichlet). The dual primary $\mathcal{O}_+$ has dimension $\Delta_+ = 2$; no classically marginal cubic multitrace operator exists ($\Delta(\mathcal{O}_+^3) = 6 > 3$).
- **Alternate ($\Delta_- = 1$) quantization** is obtained from the standard CFT by a Legendre transformation promoting $\alpha$ to the expectation value of a $\mathbb{Z}_2$-odd dimension-one scalar primary $\mathcal{O}_1$ and $\beta$ to its conjugate external source $J$. Specifically, in our bulk normalization $S_{\mathrm{4D}} = \frac{1}{8\pi G_N}\int d^4x\sqrt{-g}[\frac{1}{2}R - \frac{1}{2}(\nabla\phi)^2 - V(\phi)]$, the renormalized on-shell variation in alternate quantization satisfies
  $$
  \delta S_{\mathrm{ren}}^{(\Delta_-)} = -\frac{1}{8\pi G_N L^2} \int_{\mathbb{R}\times S^2} d^3x\sqrt{\gamma}\,\alpha(x)\,\delta\beta(x)
  $$
  (or equivalently $\langle \mathcal{O}_1(x)\rangle = \frac{1}{8\pi G_N L^2}\alpha(x)$ coupled to external source $J(x) = -\beta(x)$ in Euclidean action $S_{\mathrm{E}} = S_{\mathrm{CFT},0} - \int d^3x\sqrt{\gamma}\,J\mathcal{O}_1$).
- **AdS-invariant designer boundary condition $\beta = w'(\alpha) = f\alpha^2$:** In the alternate ($\Delta_- = 1$) quantization, imposing $\beta = w'(\alpha)$ with $w(\alpha) = \frac{f}{3}\alpha^3$ corresponds to deforming the Euclidean boundary CFT action by the classically marginal (dimension $3\Delta_- = 3$) cubic triple-trace potential
  $$
  S_{\mathrm{E}, f} = S_{\mathrm{CFT}, 0}^{(\Delta_-)} + \int_{\mathbb{R}\times S^2} d^3x\sqrt{\gamma}\, W_{\mathrm{bdy}, f}(\mathcal{O}_1), \qquad W_{\mathrm{bdy}, f}(\mathcal{O}_1) = \frac{1}{8\pi G_N L^2}\,\frac{f}{3}\!\left(8\pi G_N L^2 \mathcal{O}_1\right)^3.
  $$
  Equivalently, introducing the dimensionless large-$N$ central parameter $N_{\mathrm{eff}} \equiv \frac{L^2}{8\pi G_N}$ and the $O(1)$ normalized condensate $\alpha = N_{\mathrm{eff}}^{-1} L^2 \langle\mathcal{O}_1\rangle$, the triple-trace coupling $f$ is an $O(1)$ 't Hooft coupling (while in unit-two-point-normalized operator basis $\langle\hat{\mathcal{O}}_1(x)\hat{\mathcal{O}}_1(0)\rangle = |x|^{-2}$, the coupling scales as $\hat f = (2\pi^2)^{-3/2} N_{\mathrm{eff}}^{-1/2} f$).

The conserved physical Hamiltonian (ADM / Abbott–Deser / Regge–Teitelboim charge) on $\mathbb{R}\times S^2$ for spherically symmetric data is (`hep-th/0412169`, `hep-th/0605101`, `2611.21722` Eq. (3.32)):
$$
E_{\mathrm{phys}} = \frac{1}{2 G_N}\, M, \qquad M = M_0 + \frac{1}{L^2}\bigl[\alpha\beta + w(\alpha)\bigr],
$$
where $M$ is the geometric mass parameter of `arXiv:2611.21722` (so pure Schwarzschild–AdS$_4$ of horizon radius $r_+$ has $M = r_+ + r_+^3/L^2$, physical energy $E_{\mathrm{SAdS}} = \frac{1}{2 G_N}(r_+ + r_+^3/L^2)$, and Bekenstein–Hawking entropy $S_{\mathrm{SAdS}} = \frac{\pi r_+^2}{G_N}$). Note that $\frac{1}{2 G_N} = 4\pi \cdot \frac{1}{8\pi G_N} = \mathrm{Area}(S^2)\cdot N_{\mathrm{eff}}/L^2$.

### 2.2 Exact Large-$N$ Boundary Effective Potential on $\mathbb{R}\times S^2$

Let $\Gamma_0[\alpha]$ denote the quantum effective action (Legendre transform of the undeformed generating functional $F_0[J] = -\ln Z_0[J]$) of the undeformed $\Delta_- = 1$ CFT on $\mathbb{R}\times S^2$ at fixed spatially uniform expectation value $\langle\mathcal{O}_1\rangle = N_{\mathrm{eff}}\alpha$ ($L = 1$). Because static spherical bulk solitons $(\phi_{\mathrm{sol}}(r), h(r))$ with $\phi(0) \in (-\phi_{\mathrm{IR}}, \phi_{\mathrm{IR}})$ are the unique smooth zero-temperature bulk saddles with constant source $J = -\beta_0(\alpha)$ and VEV $\alpha$, the Hertog–Horowitz identity (`hep-th/0412169`) determines the exact leading large-$N$ effective potential density on unit $\mathbb{R}\times S^2$:
$$
V_{\mathrm{eff}, 0}^{S^2}(\alpha) = \frac{\Gamma_0[\alpha]}{4\pi \beta_T} = N_{\mathrm{eff}}\, W_0(\alpha), \qquad W_0(\alpha) \equiv -\int_0^\alpha \beta_0(\tilde\alpha)\,d\tilde\alpha.
$$
By large-$N$ factorization of multi-trace operators in the saddle-point path integral ($\langle \mathcal{O}_1^3 \rangle = \langle\mathcal{O}_1\rangle^3 + O(N_{\mathrm{eff}}^{-1})$), adding the triple-trace interaction $\int d^3x\sqrt{\gamma}\, N_{\mathrm{eff}} w(\alpha)$ shifts the leading large-$N$ effective potential **without renormalizing $w$**:
$$
V_{\mathrm{eff}, f}^{S^2}(\alpha) = N_{\mathrm{eff}}\,\mathcal{V}_f(\alpha), \qquad \mathcal{V}_f(\alpha) \equiv W_0(\alpha) + \frac{f}{3}\alpha^3,
$$
and the total boundary energy of any static uniform saddle is $E_{\mathrm{phys}} = 4\pi V_{\mathrm{eff}, f}^{S^2}(\alpha) = \frac{1}{2 G_N}\mathcal{V}_f(\alpha)$.

**Exact Small-$\alpha$ Conformal Susceptibility Check:**  
In any 3D CFT on unit $\mathbb{R}_\tau \times S^2$, a dimension-one scalar primary with flat-space two-point function $\langle\alpha(x)\alpha(0)\rangle_{\mathbb{R}^3} = C_\alpha / |x|^2$ has Weyl-mapped cylinder correlator $G_{S^2}(\tau, \gamma) = \frac{C_\alpha}{2(\cosh\tau - \cos\gamma)}$, whose integrated zero-mode susceptibility is
$$
\chi_{S^2} = \int_{-\infty}^{\infty} d\tau \int_0^\pi \frac{2\pi\sin\gamma\,d\gamma}{2(\cosh\tau - \cos\gamma)} C_\alpha = 2\pi C_\alpha \int_0^\infty 2\ln\coth\!\left(\frac{\tau}{2}\right) d\tau = \pi^3 C_\alpha.
$$
For the bulk scalar with $C_\alpha = \frac{1}{2\pi^2 N_{\mathrm{eff}}}$, this yields $\chi_{S^2} = \frac{\pi}{2 N_{\mathrm{eff}}}$, hence
$$
V_{\mathrm{eff}, 0}^{S^2}(\alpha) = \frac{1}{2\chi_{S^2}}\alpha^2 + O(\alpha^4) = N_{\mathrm{eff}}\left(\frac{1}{\pi}\alpha^2 + O(\alpha^4)\right),
$$
matching the exact linearized global-$\mathrm{AdS}_4$ soliton $\phi(r) = \delta\frac{\arctan r}{r} = \frac{\pi\delta/2}{r} - \frac{\delta}{r^2} + O(r^{-3})$, which gives $\beta_0(\alpha) = -\frac{2}{\pi}\alpha + O(\alpha^3)$ and $W_0(\alpha) = \frac{1}{\pi}\alpha^2 + O(\alpha^4)$.

**Exact Large-$\alpha$ Flat-Space ($\mathbb{R}^3$) Scaling Limit:**  
For $|\alpha| \gg 1$ (in units of the inverse sphere radius $R_{S^2}^{-1} = L^{-1} = 1$), the curvature of $S^2$ is negligible compared to the condensate scale $|\alpha|$, so conformal dimensional analysis on $\mathbb{R}^3$ fixes the asymptotic form of the undeformed effective potential uniquely up to one positive dimensionless constant $s_c > 0$:
$$
\beta_0(\alpha) = -s_c\,\alpha|\alpha| + O(1), \qquad W_0(\alpha) = \frac{s_c}{3}|\alpha|^3 + O(|\alpha|) \qquad (|\alpha| \to \infty).
$$
As proven in Faulkner–Horowitz–Roberts (`1006.2387`) and verified explicitly for skew-whiffed DGKT below, the planar ($R_{S^2} \to \infty$) limit of the spherical solitons approaches the boost-invariant holographic RG domain wall generated by the critical fake superpotential $P_c = P_-^{\mathrm{IR}}$, fixing $s_c$ to the exact cubic coefficient of $P_c$ near $\phi = 0$.

---

## 3. Exact Critical Coupling $s_c$, Sharp Converse Theorem, and Absence of Super-Entropic Hairy Black Holes

### 3.1 Exact Critical Fake Superpotential and Global Safety for $|f| \le s_c$

Consider the first-order fake-superpotential equation $V(\phi) = 2(P'(\phi))^2 - 3 P(\phi)^2$ (units $L = 1$) for our exact truncated potential $V(\phi) = 4\cosh^7(\sqrt{2/7}\,\phi) - 7\cosh^5(\sqrt{2/7}\,\phi)$. Near $\phi = 0$, the one-parameter family of $\mathcal{C}^2$ solutions is
$$
P_s(\phi) = 1 + \frac{1}{4}\phi^2 - \frac{s}{6}|\phi|^3 + \frac{1}{2}\!\left(\frac{11}{42} + \frac{3}{16} - \frac{s^2}{2}\right)\phi^4 + O(|\phi|^5).
$$
Near the global minimum $\phi_{\mathrm{IR}} = \sqrt{\frac{7}{2}}\ln\frac{1+\sqrt{5}}{2}$ where $V(\phi_{\mathrm{IR}}) = -3 P_{\mathrm{IR}}^2$ with $P_{\mathrm{IR}} = \sqrt{\frac{25\sqrt{5}}{48}} \approx 1.0791750267$ and $V''(\phi_{\mathrm{IR}}) = 6 P_{\mathrm{IR}}^2$, there are two analytic branches $P_\pm^{\mathrm{IR}}(\phi) = P_{\mathrm{IR}}[1 + \frac{\Delta_\pm^{\mathrm{IR}}}{4}(\phi - \phi_{\mathrm{IR}})^2 + O((\phi - \phi_{\mathrm{IR}})^3)]$ with $\Delta_\pm^{\mathrm{IR}} = \frac{3 \pm \sqrt{33}}{2}$. The unique branch with $P'(\phi) > 0$ on $(0, \phi_{\mathrm{IR}})$ that lands smoothly at $P(\phi_{\mathrm{IR}}) = P_{\mathrm{IR}}$, $P'(\phi_{\mathrm{IR}}) = 0$ is $P_c(\phi) \equiv P_-^{\mathrm{IR}}(\phi)$, obeying the exact first-order ODE for $y(\phi) = P_c'(\phi) > 0$:
$$
y'(\phi) = \frac{V'(\phi)}{4 y(\phi)} + \sqrt{\frac{3}{2}y(\phi)^2 - \frac{3}{4}V(\phi)},
$$
with exact analytic expansion at $\phi = \phi_{\mathrm{IR}} + x$ ($x < 0$):
$$
y(\phi_{\mathrm{IR}} + x) = P_{\mathrm{IR}}\!\left(2 a_2 x + 3 a_3 x^2 + O(x^3)\right), \qquad a_2 = \frac{3 - \sqrt{33}}{8}, \qquad a_3 = \frac{75\sqrt{2/7}}{36 P_{\mathrm{IR}}^2 (4 a_2 - 1)}.
$$

**Theorem 3.1 (Sharp Critical Coupling & Global Weak Fake Superpotential in the Tachyon Truncation).**  
*Backward integration of the $P_c = P_-^{\mathrm{IR}}$ ODE from $\phi_{\mathrm{IR}}$ to $0^+$ yields a unique strictly increasing exact fake superpotential $P_c$ on $[0, \phi_{\mathrm{IR}}]$ with*
$$
s_c = 0.9191700423 \pm 10^{-8} \;\in\; \left(\frac{4}{5},\; 1\right).
$$
*Extending $P_c$ symmetrically to $[-\phi_{\mathrm{IR}}, \phi_{\mathrm{IR}}]$ and setting*
$$
P_{\mathrm{global}}(\phi) \;\equiv\; \begin{cases} P_c(|\phi|), & |\phi| \le \phi_{\mathrm{IR}}, \\ P_{\mathrm{IR}} = \sqrt{\dfrac{25\sqrt{5}}{48}}, & |\phi| \ge \phi_{\mathrm{IR}}, \end{cases}
$$
*produces a globally $C^1$ function on $\mathbb{R}$ that is $C^2$ at $\phi = 0$ and satisfies $\mathcal{E}(\phi) \equiv V(\phi) + 3 P_{\mathrm{global}}(\phi)^2 - 2(P_{\mathrm{global}}'(\phi))^2 \ge 0$ everywhere ($\mathcal{E} \equiv 0$ on $[-\phi_{\mathrm{IR}}, \phi_{\mathrm{IR}}]$ and $\mathcal{E}(\phi) = V(\phi) - V(\phi_{\mathrm{IR}}) > 0$ for all $|\phi| > \phi_{\mathrm{IR}}$). Consequently, for every $|f| \le s_c$ in the one-field consistent truncation:*
1. *(Generalized Positive Mass Theorem): Every smooth horizonless initial data set obeying $\beta = f\alpha^2$ satisfies*
   $$
   M \;\ge\; \frac{s_c - |f|}{3 L^2}\,|\alpha|^3 \;\ge\; 0.
   $$
2. *(Spherical $\mathrm{AdS}_4$ Penrose Safety): Every spherically symmetric initial data set with a future marginally trapped (or minimar) sphere $\sigma$ of radius $r_0$ and untrapped exterior obeys*
   $$
   M \;\ge\; r_0 + \frac{r_0^3}{L^2} + \frac{s_c - |f|}{3 L^2}\,|\alpha|^3 \;\ge\; r_0 + \frac{r_0^3}{L^2} \quad\Longleftrightarrow\quad \mathcal{R} \equiv \frac{\mathrm{Area}[\sigma]}{\mathrm{Area}_{\mathrm{SAdS}}[M]} \le 1.
   $$

*Proof.* On $(-\phi_{\mathrm{IR}}, \phi_{\mathrm{IR}})$, $P_{\mathrm{global}}(\phi) = P_c(|\phi|)$ solves $2(P')^2 - 3P^2 = V$ identically with $P_c(\phi_{\mathrm{IR}}) = P_{\mathrm{IR}}$ and $P_c'(\phi_{\mathrm{IR}}) = 0$, so gluing to the constant $P_{\mathrm{IR}}$ at $|\phi| = \phi_{\mathrm{IR}}$ is $C^1$ everywhere. For $|\phi| > \phi_{\mathrm{IR}}$, $V'(\phi) = 7\sqrt{\frac{2}{7}}\cosh^4 d\sinh d(4\cosh^2 d - 5)$ has the same sign as $\phi$, so $V(\phi) > V(\phi_{\mathrm{IR}}) = -3 P_{\mathrm{IR}}^2$ strictly, giving $\mathcal{E}(\phi) = V(\phi) + 3 P_{\mathrm{IR}}^2 > 0$. Applying the generalized Witten–Nester energy bound (`1006.2387` Sec. 3; `2611.21722` Eq. (3.34)) and the weak-fake-superpotential Penrose calibration theorem (`2611.21722` Theorem 1 & Eq. (3.35)) to $P_{\mathrm{global}}$ immediately yields both inequalities. $\square$

Applying Theorem 3.1 to any static spherical soliton ($r_0 = 0$) or static spherical hairy black hole ($r_0 > 0$) under the auxiliary boundary condition $w(\alpha) = -W_0(\alpha; r_0)$ (for which all members of the one-parameter static family have constant conserved mass $M = r_0 + r_0^3/L^2$) yields the **exact universal lower bound**:
$$
W_0(\alpha; r_0) \;\ge\; \frac{s_c}{3}\,|\alpha|^3 \qquad \forall\,\alpha \in \mathbb{R},\; \forall\,r_0 \ge 0.
$$
In fact, because the spinor/calibration charge strictly exceeds zero on any non-trivial spherical solution (only the planar domain wall saturates equality), $W_0(\alpha; r_0) > \frac{s_c}{3}|\alpha|^3$ strictly for all $\alpha \neq 0$, as verified numerically across $r_0 \in \{0, 0.2, 0.5, 1.0, 2.0\}$ in `verify_all.py` (Suites 3–4).

### 3.2 Exact Collar-Gluing Converse Theorem (Necessity of $|f| \le s_c$)

We now prove that the threshold $|f| = s_c$ is **exact**: for every $|f| > s_c$, both the Positive Mass Theorem and the spherical $\mathrm{AdS}_4$ Penrose inequality fail.

**Theorem 3.2 (Collar-Gluing Converse Theorem).**  
*Fix any horizon radius $r_0 \ge 0$ ($r_0 = 0$ for horizonless initial data; $r_0 > 0$ for time-symmetric initial data with minimal sphere $\sigma$ of radius $r_0$ and untrapped exterior $F(r) > 0$ for all $r > r_0$), any scalar amplitude $\alpha \in \mathbb{R}$, and any smooth designer boundary condition $\beta = w'(\alpha)$. Let $(\phi_{\mathrm{stat}}(r), \mu_{\mathrm{stat}}(r))$ be the exact static spherical bulk solution (soliton if $r_0 = 0$; hairy black hole if $r_0 > 0$) with asymptotic data $(\alpha, \beta_{\mathrm{stat}}(\alpha; r_0))$ and metric mass $M_{0,\mathrm{stat}}$. For any $R_1 \gg \max(1, r_0, |\alpha|)$, define the smooth time-symmetric initial data profile*
$$
\phi_{R_1}(r) \;\equiv\; \phi_{\mathrm{stat}}(r) + \chi\!\left(\frac{r - R_1}{R_1}\right)\frac{\Delta\beta}{r^2}, \qquad \Delta\beta \equiv w'(\alpha) - \beta_{\mathrm{stat}}(\alpha; r_0),
$$
*where $\chi \in C^\infty(\mathbb{R})$ satisfies $\chi(t) = 0$ for $t \le 0$ and $\chi(t) = 1$ for $t \ge 1$ (e.g., the $C^1$ cubic ramp $\chi(t) = 3t^2 - 2t^3$ on $[0, 1]$). Then $\phi_{R_1}(r)$ obeys the designer boundary condition $\beta = w'(\alpha)$, has strictly untrapped exterior $F_{R_1}(r) > 0$ for all $r > r_0$ once $R_1$ is sufficiently large, and its exact conserved mass satisfies*
$$
M(r_0, \alpha; R_1) = r_0 + \frac{r_0^3}{L^2} + \frac{1}{L^2}\Bigl[W_0(\alpha; r_0) + w(\alpha)\Bigr] + O\!\left(\frac{1}{R_1}\right) \qquad (R_1 \to \infty).
$$
*In particular, for $w(\alpha) = \frac{f}{3}\alpha^3$ and **any** $|f| > s_c$:*
1. *Since $\lim_{|\alpha|\to\infty} \frac{3 W_0(\alpha; r_0)}{|\alpha|^3} = s_c$, choosing $\operatorname{sgn}(f)\alpha < 0$ sufficiently large makes $W_0(\alpha; r_0) + \frac{f}{3}\alpha^3 \sim -\frac{|f| - s_c}{3}|\alpha|^3 < 0$ (arbitrarily negative).*
2. *Setting $r_0 = 0$ gives smooth horizonless initial data with arbitrarily negative mass $M < 0$ (disproving PMT for all $|f| > s_c$).*
3. *Setting any $r_0 > 0$ gives valid trapped-surface initial data with $M < r_0 + r_0^3/L^2$ (and even $M \le 0$), violating the spherical AdS Penrose inequality ($\mathcal{R} > 1$, up to $\mathcal{R} = \infty$) for all $|f| > s_c$.*

*Proof.* Set $L = 1$. For $r \le R_1$, $\phi_{R_1}(r) \equiv \phi_{\mathrm{stat}}(r)$, so the Hamiltonian constraint yields $\mu_{R_1}(r) \equiv \mu_{\mathrm{stat}}(r)$ and $F_{R_1}(r) = F_{\mathrm{stat}}(r) > 0$ for all $r \in (r_0, R_1]$. For $r \ge R_1$, write $b(r) \equiv \beta_{\mathrm{stat}} + \chi\bigl(\frac{r-R_1}{R_1}\bigr)\Delta\beta$, so $\phi_{R_1}(r) = \frac{\alpha}{r} + \frac{b(r)}{r^2} + O(r^{-3})$ with $b'(r) = O(\Delta\beta / R_1)$ supported on $[R_1, 2 R_1]$. Then
$$
\phi_{R_1}'(r) = -\frac{\alpha}{r^2} + \frac{b'(r)}{r^2} - \frac{2 b(r)}{r^3} + O(r^{-4}),
$$
$$
U(\phi_{R_1}) = -\phi_{R_1}^2 + O(\phi_{R_1}^4) = -\frac{\alpha^2}{r^2} - \frac{2\alpha b(r)}{r^3} + O(r^{-4}),
$$
$$
\frac{1}{2} F_{R_1}(r) (\phi_{R_1}')^2 = \frac{1}{2}\frac{\alpha^2}{r^2} - \frac{\alpha b'(r)}{r^2} + \frac{2\alpha b(r)}{r^3} + \frac{1}{2}\frac{(b'(r))^2}{r^2} + O(r^{-4}).
$$
Adding $U(\phi_{R_1})$ and $\frac{1}{2} F_{R_1} (\phi_{R_1}')^2$ and multiplying by $r^2$, the $O(r^{-1})$ terms $\mp 2\alpha b(r)/r$ cancel identically, yielding the exact differential equation for the shifted mass function $m(r) \equiv \mu(r) + \frac{\alpha^2}{2} r$:
$$
m_{R_1}'(r) = -\alpha b'(r) + \frac{1}{2}(b'(r))^2 + O\!\left(\frac{C(\alpha, \beta_{\mathrm{stat}}, w'(\alpha))}{r^2}\right).
$$
Notice that on $[R_1, 2 R_1]$, $m_{R_1}(r)$ shifts by $O(|\alpha\Delta\beta|)$, so $F_{R_1}(r) = 1 + r^2 + \frac{\alpha^2}{2} - \frac{m_{R_1}(r)}{r} \ge r^2 - O(1/R_1) > 0$ remains strictly positive on $(R_1, \infty)$ for sufficiently large $R_1$. Integrating $m_{R_1}'(r) - m_{\mathrm{stat}}'(r)$ from $R_1$ to $\infty$ gives
$$
M_{0, R_1} - M_{0, \mathrm{stat}} = -\alpha \int_{R_1}^{2 R_1} b'(r)\,dr + \frac{1}{2}\int_{R_1}^{2 R_1} (b'(r))^2\,dr + O\!\left(\frac{1}{R_1}\right) = -\alpha\bigl(w'(\alpha) - \beta_{\mathrm{stat}}\bigr) + O\!\left(\frac{1}{R_1}\right),
$$
since $\int_{R_1}^{2 R_1} (b')^2 dr = \frac{(\Delta\beta)^2}{R_1}\int_0^1 (\chi'(t))^2 dt = O(R_1^{-1})$. Finally, adding the designer-gravity boundary charge $\alpha w'(\alpha) + w(\alpha)$ cancels $\alpha w'(\alpha)$ identically:
$$
M(r_0, \alpha; R_1) = M_{0, R_1} + \alpha w'(\alpha) + w(\alpha) = \bigl(M_{0, \mathrm{stat}} + \alpha\beta_{\mathrm{stat}}\bigr) + w(\alpha) + O\!\left(\frac{1}{R_1}\right).
$$
By the First Law of static black-hole/soliton mechanics at fixed horizon radius $r_0$ ($\delta M = 0$ along the static family under $w = -W_0(\alpha; r_0)$), $M_{0, \mathrm{stat}} + \alpha\beta_{\mathrm{stat}} = r_0 + r_0^3 + W_0(\alpha; r_0)$ identically. Substituting this yields the stated formula. $\square$

*Numerical verification (`verify_all.py`, Suite 5):* Integrating the exact collar-gluing ODE in the shifted variable $m(r)$ confirms clean $O(1/R_1)$ convergence for both $f = 1.0, \alpha = -3$ and $f = 0.95, \alpha = -8$ ($R_1 = 50, 200, 800$ gives errors decreasing by a factor of $4$ at each $4\times$ increase in $R_1$, matching $r_0 + r_0^3 + W_0(\alpha; r_0) + \frac{f}{3}\alpha^3$ to $< 10^{-3}$).

**Corollary 3.1 (Rigorous Eight-Field Threshold Bracket).**  
Because the one-field geodesic is an exact consistent truncation of the eight-field DGKT EFT, every violation constructed by Theorem 3.2 for $|f| > s_c$ is automatically a valid eight-field violation, whereas `arXiv:2611.21722` Sec. 5 proves eight-field safety for $|f| \le 4/5$. Hence the exact critical threshold of the full eight-field skew-whiffed DGKT EFT satisfies
$$
\frac{4}{5} \;\le\; f_{\mathrm{crit}}^{\mathrm{8D}} \;\le\; s_c = 0.91917004\ldots \;<\; 1.
$$

### 3.3 Non-Existence of Super-Entropic Static Spherical Hairy Black Holes

In Sec. 3.4 of `arXiv:2611.21722` (Eq. (3.36)), Engelhardt and Nally emphasized a crucial caveat: because the uniqueness theorem of Xiao–Yang showing that Schwarzschild–AdS maximizes black-hole horizon area at fixed mass does not apply to designer boundary conditions, an initial data set with $\mathcal{R} = A[\sigma]/A_{\mathrm{SAdS}}[M] > 1$ might in principle still obey a weaker Penrose inequality $A[\sigma] \le A_{\mathrm{Hairy}}[M]$ if super-entropic static hairy black holes existed.

For skew-whiffed DGKT, our exact hairy black hole family $(\alpha(r_0, \phi_h), \beta_{\mathrm{BH}}(r_0, \phi_h), M_0(r_0, \phi_h))$ eliminates this loophole completely:

**Theorem 3.3 (Absence of Super-Entropic Static Spherical Hairy Black Holes).**  
*In the exact tachyon consistent truncation of skew-whiffed DGKT, for every horizon radius $r_0 > 0$, the static hairy black hole ratio $-\beta_{\mathrm{BH}}(\alpha; r_0)/\alpha^2$ decreases strictly monotonically from $+\infty$ (as $\alpha \to 0^+$) to $s_c = 0.91917004\ldots$ (as $\alpha \to +\infty$, i.e. $\phi_h \to \phi_{\mathrm{IR}}^-$). Consequently:*
1. *For all $|f| \le s_c$: the stationarity condition $\frac{\partial\mathcal{E}_f(\alpha; r_0)}{\partial\alpha} = -\beta_{\mathrm{BH}}(\alpha; r_0) + f\alpha^2 = 0$ has **no nontrivial solutions**. Schwarzschild–AdS is the unique static spherical black hole at every mass $M > 0$.*
2. *For all $|f| > s_c$: at every $r_0 > 0$, there is a **unique** nontrivial static spherical hairy black hole $\alpha_*^{\mathrm{BH}}(r_0; f)$ (with $\operatorname{sgn}(\alpha_*^{\mathrm{BH}}) = -\operatorname{sgn}(f)$), which is a **local maximum** (sphaleron barrier top) of $\mathcal{E}_f(\alpha; r_0) = r_0 + r_0^3 + W_0(\alpha; r_0) + \frac{f}{3}\alpha^3$. Since $\mathcal{E}_f(0; r_0) = r_0 + r_0^3$ and $\mathcal{E}_f(\alpha; r_0)$ increases strictly on $[0, |\alpha_*^{\mathrm{BH}}|]$, its mass satisfies*
   $$
   M_{\mathrm{hairy}}(r_0; f) \;>\; M_{\mathrm{SAdS}}(r_0) \quad\Longrightarrow\quad S_{\mathrm{hairy, static}}(M; f) \;<\; S_{\mathrm{SAdS}}(M).
   $$
*Hence **no super-entropic static spherical hairy black holes exist at any $f \in \mathbb{R}$**, and the Schwarzschild–AdS Penrose inequality is the exact strongest spherical Penrose inequality in this model.*

Representative numerical values at $f = 1$ (from `verify_all.py`, Suite 4):

| Horizon radius $r_0$ | $M_{\mathrm{SAdS}}(r_0)$ | Unique $f=1$ hairy BH $|\alpha_*^{\mathrm{BH}}|$ | $M_{\mathrm{hairy}}(r_0; f=1)$ | Entropy ratio $S_{\mathrm{hairy}}/S_{\mathrm{SAdS}}$ |
| :---: | :---: | :---: | :---: | :---: |
| $0.2$ | $0.208$ | $1.4621$ | $0.33378 > 0.208$ | $0.42911 < 1$ |
| $0.5$ | $0.625$ | $1.4465$ | $0.74483 > 0.625$ | $0.78391 < 1$ |
| $1.0$ | $2.000$ | $1.4953$ | $2.14171 > 2.000$ | $0.93437 < 1$ |
| $2.0$ | $10.000$ | $1.9083$ | $10.34409 > 10.000$ | $0.97435 < 1$ |

---

## 4. Boundary Observables, Microcanonical Entropy Comparison, and Quantitative Reproduction of $|f| \le 4/5$ vs $f = 1$

### 4.1 Holographic Simple Entropy vs. Microcanonical Entropy

Recall the holographic derivation of the AdS Penrose inequality due to Engelhardt–Wall (`1806.01281`) and Engelhardt–Horowitz (`1903.00555`). Given a boundary state $\rho_{\mathrm{bdy}}$ on a time slice $\Sigma_{\mathrm{bdy}} \cong S^2$ whose bulk dual contains a spherical minimar (outermost marginally trapped) surface $\sigma$ of radius $r_0$, the area of $\sigma$ computes the boundary **simple entropy** (outer entropy):
$$
S^{\mathrm{simple}}[\rho_{\mathrm{bdy}}] \;\equiv\; \max_{\tilde\rho \in \mathcal{H}_{\mathrm{simple}}(\rho_{\mathrm{bdy}})} S_{\mathrm{vN}}[\tilde\rho] \;=\; \frac{\mathrm{Area}[\sigma]}{4 G_N} \;=\; \frac{\pi r_0^2}{G_N},
$$
where $\mathcal{H}_{\mathrm{simple}}(\rho_{\mathrm{bdy}})$ is the set of boundary states agreeing with $\rho_{\mathrm{bdy}}$ on one-point functions of all simple operators (including the energy $E = \mathrm{Tr}(\rho H_f)$ and the $\Delta_- = 1$ scalar expectation value $\langle\mathcal{O}_1\rangle = N_{\mathrm{eff}}\alpha$).

Because every state $\tilde\rho \in \mathcal{H}_{\mathrm{simple}}(\rho_{\mathrm{bdy}})$ has the same energy $E$, the holographic Penrose inequality follows in two steps:
$$
\frac{\mathrm{Area}[\sigma]}{4 G_N} = S^{\mathrm{simple}}[\rho_{\mathrm{bdy}}] \;\le\; S_{\mathrm{micro}, f}(E) \;\stackrel{?}{=}\; S_{\mathrm{SAdS}}(E) = \frac{\pi r_{\mathrm{SAdS}}(E)^2}{G_N}.
$$
The crucial question under the cubic triple-trace deformation $f$ is therefore whether the **deformed microcanonical ensemble at fixed energy $E$** exists and is still dominated by the uncondensed thermal state (dual to Schwarzschild–AdS).

### 4.2 Exact Boundary Criteria and Fixed-Condensate Microcanonical Entropy

Define the **fixed-condensate boundary entropy** $S_{\mathrm{bdy}}(E, \alpha; f)$ as the maximum simple entropy among boundary states of total energy $E$ and spatially uniform one-point function $\langle\mathcal{O}_1\rangle = N_{\mathrm{eff}}\alpha$. By Theorems 3.1–3.2, the minimum energy required to sustain a horizon of entropy $S = \pi r_0^2 / G_N$ together with condensate $\alpha$ is exactly
$$
E_{\min}(S, \alpha; f) = E_{\mathrm{SAdS}}(S) + \Delta E_{\mathrm{cond}}(\alpha, S; f), \qquad \Delta E_{\mathrm{cond}}(\alpha, S; f) = \frac{1}{2 G_N L^2}\!\left[W_0(\alpha; r_0(S)) + \frac{f}{3}\alpha^3\right].
$$
Equivalently, solving $E_{\min}(S, \alpha; f) = E$ for $S$ gives the exact implicit microcanonical entropy relation
$$
S_{\mathrm{bdy}}(E, \alpha; f) = S_{\mathrm{SAdS}}\!\Bigl(E - \Delta E_{\mathrm{cond}}\bigl(\alpha, S_{\mathrm{bdy}}; f\bigr)\Bigr).
$$
This immediately identifies **two sharp, equivalent boundary observables** diagnosing the bulk transition:

1. **Vacuum Effective-Potential Boundedness Functional:**
   $$
   \mathcal{I}(f) \;\equiv\; \inf_{\alpha \in \mathbb{R}} \mathcal{V}_f(\alpha) = \inf_{\alpha \in \mathbb{R}} \!\left[W_0(\alpha) + \frac{f}{3}\alpha^3\right] = \begin{cases} 0, & |f| \le s_c, \\ -\infty, & |f| > s_c. \end{cases}
   $$
2. **Microcanonical Simple-Entropy Excess Observable:**
   $$
   \Delta S_{\max}(E; f) \;\equiv\; \sup_{\alpha \in \mathbb{R}} \bigl[S_{\mathrm{bdy}}(E, \alpha; f) - S_{\mathrm{SAdS}}(E)\bigr] = \begin{cases} 0 \text{ (uniquely at }\alpha = 0\text{)}, & |f| \le s_c, \\ +\infty, & |f| > s_c. \end{cases}
   $$

**Physical Mechanism (Condensate–Thermal Energy Arbitrage):**
- **Subcritical Regime ($|f| \le s_c$, reproducing all $|f| \le 4/5$):** Because $W_0(\alpha; r_0) > \frac{s_c}{3}|\alpha|^3$ strictly for all $\alpha \neq 0$, we have $\Delta E_{\mathrm{cond}}(\alpha, S; f) > 0$ strictly for every $\alpha \neq 0$. Turning on a condensate $\langle\mathcal{O}_1\rangle \neq 0$ *absorbs* energy out of the thermal bath, leaving thermal energy $E_{\mathrm{th}} = E - \Delta E_{\mathrm{cond}} < E$, which strictly lowers the entropy: $S_{\mathrm{bdy}}(E, \alpha; f) < S_{\mathrm{SAdS}}(E)$. The uncondensed thermal state $\alpha = 0$ uniquely maximizes microcanonical entropy at every $E > 0$, $E \ge 0$ globally, and $\mathcal{R} = S^{\mathrm{simple}}/S_{\mathrm{SAdS}}(E) \le 1$ holds for all states.
- **Supercritical Regime ($|f| > s_c$, reproducing $f = 1$):** Along $\operatorname{sgn}(f)\alpha < 0$, $\mathcal{V}_f(\alpha)$ rises to a finite sphaleron barrier and then turns negative past $|\alpha_0(f)|$, plunging as $-\frac{|f|-s_c}{3}|\alpha|^3 \to -\infty$. Once $|\alpha|$ exceeds the turning point $|\alpha_0(r_0; f)|$, the cubic multitrace potential **releases energy** $-\Delta E_{\mathrm{cond}} > 0$ into the chaotic thermal degrees of freedom, allowing states of fixed total energy $E$ (even $E \le 0$!) to support thermal energy $E_{\mathrm{th}} = E + |\Delta E_{\mathrm{cond}}| > E$ and therefore strictly larger coarse-grained entropy $S_{\mathrm{bdy}}(E, \alpha; f) > S_{\mathrm{SAdS}}(E)$. At fixed $E$, taking $|\alpha| \sim \left(\frac{3}{|f|-s_c}\right)^{1/3} r_0 \to \infty$ allows $S = \pi r_0^2/G_N \propto \alpha^2/G_N \to +\infty$, so the deformed microcanonical ensemble **diverges** ($S_{\mathrm{micro}, f}(E) = +\infty$), destroying step (3) of the holographic Penrose inequality proof!

### 4.3 Quantitative Reproduction of $|f| \le 4/5$ Safety and $f = 1$ Violation

The table below (verified to 7+ significant digits in `verify_all.py`, Suites 3–5) demonstrates that the boundary effective potential $\mathcal{V}_f(\alpha)$ and fixed-horizon potential $W_0(\alpha; r_0) + \frac{f}{3}\alpha^3$ quantitatively reproduce both the safety regime $|f| \le 4/5$ and the explicit $f = 1$ violation of `arXiv:2611.21722`, and uncover explicit violations all the way down into $(s_c, 1)$:

| Coupling $f$ | Boundary $\mathcal{I}(f) = \inf \mathcal{V}_f$ | $\mathcal{V}_f(-3)$ ($r_0=0$) | Fixed-horizon $M_{\min}(r_0=1, \alpha=-3)$ | Boundary $\mathcal{R}_{\max}(r_0=1, \alpha=-3)$ | Bulk explicit profile $\phi = \frac{\alpha}{r-f\alpha}$ ($r_0=1$) | Status |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $f = 0$ | $0$ | $+8.757350$ | $10.767489 > 2$ | $0.24634 < 1$ | Safe for all $\alpha$ | **PMT + PI Safe** |
| $f = 4/5 = 0.80$ | $0$ | $+1.557350$ | $3.567489 > 2$ | $0.58136 < 1$ | $\alpha = -3$: $M = +3.77937$, $\mathcal{R} = 0.55263 < 1$ | **PMT + PI Safe** |
| $f = s_c \approx 0.91917$ | $0$ | $+0.484820$ | $2.494958 > 2$ | $0.81808 < 1$ | Safe for all $\alpha$ (critical boundary) | **PMT + PI Safe** |
| $f = 0.95 > s_c$ | $-\infty$ | $+0.207350$ (inside barrier) | $2.217489$ (turns $<2$ for $|\alpha|>5.2$) | $\to \infty$ as $\alpha \to -\infty$ | $\alpha = -8$: $M = -1.78981 < 0$, $\mathcal{R} = \infty$ | **PMT + PI Violated** |
| $f = 1.00 > s_c$ | $-\infty$ | $-0.242650 < 0$ | $1.767489 < 2$ | $1.13378 > 1$ | $\alpha = -3$ (`2611.21722`): $M = +1.77383$, $\mathcal{R} = 1.12960 > 1$<br>$\alpha = -5$: $M = -0.48929 < 0$, $\mathcal{R} = \infty$ | **PMT + PI Violated** |

Notice how tightly the boundary prediction matches `arXiv:2611.21722`'s explicit initial data $\phi(r) = -3/(r+3)$ at $r_0 = 1, f = 1$:
- At $f = 1$, the $r_0 = 0$ soliton effective potential peaks at $|\alpha_*| = 1.479809$ ($\mathcal{V}_{f=1} = +0.133638$) and turns negative at $|\alpha_0| = 2.430974$; the $r_0 = 1$ fixed-horizon potential turns below $M_{\mathrm{SAdS}} = 2$ at $|\alpha_0(r_0=1)| = 2.463140$.
- Consequently, $\alpha = -3$ sits just past the zero-crossing, where the boundary fixed-horizon potential predicts $M_{\min}(r_0=1, \alpha=-3) = 1.767489$ ($\mathcal{R}_{\max} = 1.13378$), and the simple rational ansatz $\phi(r) = -3/(r+3)$ of `arXiv:2611.21722` sits only $0.36\%$ above that exact lower bound ($M = 1.773833$, $\mathcal{R} = 1.12960$).

---

## 5. Explicit Microscopic 3D Large-$N$ Field Theory: Critical Gross–Neveu CFT on $\mathbb{R} \times S^2$

To verify that the entire mechanism—including the exact cubic stability threshold, absence of super-entropic thermal saddle points, and microcanonical entropy violation above threshold—arises purely within a controlled, UV-complete three-dimensional large-$N$ field theory without any bulk gravitational input, we solve the **3D large-$N$ critical Gross–Neveu CFT** on $\mathbb{R} \times S^2$ (and $S^1_\beta \times S^2$) deformed by a classically marginal cubic multitrace operator.

### 5.1 Action, Quantization, and Exact Zeta-Regularized Vacuum Energy on $\mathbb{R}\times S^2$

Consider $N$ parity-invariant four-component Dirac fermions $\psi_a$ ($a = 1, \dots, N$) on unit $\mathbb{R} \times S^2$ coupled to the Hubbard–Stratonovich auxiliary scalar $\sigma$ (which at the UV critical Gross–Neveu fixed point is a $\mathbb{Z}_2$-odd scalar primary of exact large-$N$ dimension $\Delta_- = 1 + O(1/N)$, dual in alternate quantization to a bulk $m^2 L^2 = -2$ scalar), deformed by the classically marginal cubic multitrace potential $\Delta S_{\mathrm{E}} = \int_{\mathbb{R}\times S^2} d^3x\sqrt{\gamma}\,\frac{N\lambda}{3\pi}\sigma^3$:
$$
S_{\mathrm{E}, \lambda}[\psi, \bar\psi, \sigma] = \int_{\mathbb{R}\times S^2} d^3x\sqrt{\gamma}\left[\sum_{a=1}^N \bar\psi_a(\not\nabla + \sigma)\psi_a + \frac{N\lambda}{3\pi}\,\sigma^3\right].
$$
On the unit two-sphere $S^2$, the Dirac operator $\not\nabla_{S^2}$ has exact eigenvalues $\pm\ell$ ($\ell = 1, 2, 3, \dots$) with degeneracy $4\ell$ per four-component flavor. Integrating out the $N$ fermions at leading order in $1/N$ gives the exact undeformed vacuum energy on $\mathbb{R}\times S^2$:
$$
E_0^{\mathrm{GN}}(\sigma) = -4 N \sum_{\ell=1}^\infty \ell \sqrt{\ell^2 + \sigma^2}\Big|_{\zeta\text{-reg}}.
$$
Subtracting the exact UV-divergent polynomial $\ell^2 + \frac{\sigma^2}{2}$ inside the sum and evaluating the analytic continuations $\zeta(-2) = 0$ and $\zeta(0) = -\frac{1}{2}$ yields the **exact, absolutely convergent, UV-finite representation**
$$
\frac{E_0^{\mathrm{GN}}(\sigma)}{N} = \sigma^2 + 4\sum_{\ell=1}^\infty \left(\ell^2 + \frac{\sigma^2}{2} - \ell\sqrt{\ell^2 + \sigma^2}\right) = \sigma^2 + \sum_{\ell=1}^\infty \frac{\sigma^4}{\ell^2 + \frac{\sigma^2}{2} + \ell\sqrt{\ell^2 + \sigma^2}}.
$$

**Lemma 5.1 (Exact Small-$\sigma$, Large-$\sigma$, and Global Lower Bound of $E_0^{\mathrm{GN}}$).**
1. *Small $|\sigma|$:* $\frac{E_0^{\mathrm{GN}}(\sigma)}{N} = \sigma^2 + \frac{\pi^2}{12}\sigma^4 + O(\sigma^6)$. This reproduces the exact 3D CFT conformal susceptibility $\chi_{S^2} = \pi^3 C_\sigma$: since $\langle\bar\psi\psi(x)\bar\psi\psi(0)\rangle_{\mathbb{R}^3} = \frac{N}{4\pi^2|x|^4}$ has Legendre inverse $\langle\sigma(x)\sigma(0)\rangle_{\mathbb{R}^3} = \frac{2}{\pi^2 N |x|^2}$ ($C_\sigma = \frac{2}{\pi^2 N}$), we get $\chi_{S^2} = \frac{2\pi}{N}$ and $E_0^{\mathrm{GN}}(\sigma) = 4\pi \cdot \frac{\sigma^2}{2\chi_{S^2}} + O(\sigma^4) = N\sigma^2 + O(\sigma^4)$ identically.
2. *Large $|\sigma|$:* By Euler–Maclaurin summation on $g(\ell) = \ell^2 + \frac{\sigma^2}{2} - \ell\sqrt{\ell^2+\sigma^2}$,
   $$
   \int_0^\infty g(x)\,dx = \frac{1}{3}|\sigma|^3, \qquad -\frac{1}{2}g(0) = -\frac{1}{4}\sigma^2, \qquad -\frac{1}{12}g'(0) = +\frac{1}{12}|\sigma|,
   $$
   so the $\sigma^2$ term cancels identically against $4\cdot(-\frac{1}{4}\sigma^2)$ and leaves the exact asymptotic expansion
   $$
   \frac{E_0^{\mathrm{GN}}(\sigma)}{N} = \frac{4}{3}|\sigma|^3 + \frac{1}{3}|\sigma| + O(|\sigma|^{-1}) \qquad (|\sigma| \to \infty).
   $$
3. *Strict Global Cubic Lower Bound:* Since $g(x) > 0$ is strictly decreasing and strictly convex on $[0, \infty)$ ($g'(x) = 2x - \frac{2x^2+\sigma^2}{\sqrt{x^2+\sigma^2}} < 0$, $g''(x) = 2 - \frac{2x^3+3x\sigma^2}{(x^2+\sigma^2)^{3/2}} = \frac{2(x^2+\sigma^2)^{3/2} - x(2x^2+3\sigma^2)}{(x^2+\sigma^2)^{3/2}} > 0$ since $4(x^2+\sigma^2)^3 - x^2(2x^2+3\sigma^2)^2 = 3\sigma^4 x^2 + 4\sigma^6 > 0$!), the midpoint/trapezoidal error is strictly positive: $\sum_{\ell=1}^\infty g(\ell) > \int_0^\infty g(x)\,dx - \frac{1}{2}g(0) = \frac{1}{3}|\sigma|^3 - \frac{1}{4}\sigma^2$. Multiplying by $4$ and adding $\sigma^2$ proves **analytically and unconditionally**:
   $$
   \frac{E_0^{\mathrm{GN}}(\sigma)}{N} \;>\; \frac{4}{3}|\sigma|^3 \qquad \forall\,\sigma \neq 0.
   $$

### 5.2 Exact Microcanonical Entropy Dichotomy Theorem

At finite temperature $T = 1/\beta$ on $S^1_\beta \times S^2$ and fixed condensate $\sigma$, the exact leading large-$N$ total energy and von Neumann (microcanonical) entropy are
$$
\frac{E(\sigma, T; \lambda)}{N} = \frac{E_{\mathrm{vac}, \lambda}(\sigma)}{N} + \frac{E_{\mathrm{th}}(\sigma, T)}{N}, \qquad \frac{E_{\mathrm{vac}, \lambda}(\sigma)}{N} \equiv \frac{E_0^{\mathrm{GN}}(\sigma)}{N} + \frac{4}{3}\lambda\sigma^3,
$$
$$
\frac{E_{\mathrm{th}}(\sigma, T)}{N} = 4\sum_{\ell=1}^\infty \frac{\ell\sqrt{\ell^2+\sigma^2}}{e^{\sqrt{\ell^2+\sigma^2}/T} + 1}, \qquad \frac{S(\sigma, T)}{N} = 4\sum_{\ell=1}^\infty \ell\left[\ln\!\left(1 + e^{-\sqrt{\ell^2+\sigma^2}/T}\right) + \frac{\sqrt{\ell^2+\sigma^2}/T}{e^{\sqrt{\ell^2+\sigma^2}/T} + 1}\right].
$$
Denote by $S_{\mathrm{GN}}(E, \sigma; \lambda)$ the microcanonical entropy at fixed total energy $E$ and condensate $\sigma$ (obtained by solving $E(\sigma, T; \lambda) = E$ for $T > 0$).

**Theorem 5.1 (Exact Microcanonical Entropy Dichotomy in 3D Large-$N$ Gross–Neveu).**
1. *(Subcritical Safety, $|\lambda| \le 1$):*
   - The vacuum energy satisfies $E_{\mathrm{vac}, \lambda}(\sigma) > 0$ strictly for all $\sigma \neq 0$, hence the Hamiltonian is bounded below by $E \ge 0$ with unique ground state $\sigma = 0$.
   - The canonical free energy $F_\lambda(T, \sigma) = E_{\mathrm{vac},\lambda}(\sigma) - 4NT\sum_{\ell=1}^\infty \ell\ln(1 + e^{-\sqrt{\ell^2+\sigma^2}/T})$ has $\sigma = 0$ as its unique global minimum for every $T \ge 0$ (no condensed thermal phase exists).
   - For every fixed total energy $E > 0$ and every $\sigma \neq 0$,
     $$
     S_{\mathrm{GN}}(E, \sigma; \lambda) \;<\; S_{\mathrm{GN}}(E, 0).
     $$
2. *(Supercritical Violation, $|\lambda| > 1$):*
   - Along $\operatorname{sgn}(\lambda)\sigma \to -\infty$, $E_{\mathrm{vac}, \lambda}(\sigma) = -\frac{4}{3}N(|\lambda| - 1)|\sigma|^3 + \frac{1}{3}N|\sigma| + O(|\sigma|^{-1}) \to -\infty$, so $H_\lambda$ is unbounded below behind a finite sphaleron barrier.
   - At every fixed total energy $E \in \mathbb{R}$ (including $E \le 0$!), for sufficiently large $|\sigma|$ with $\operatorname{sgn}(\lambda)\sigma < 0$, thermal states exist with temperature $T \sim \tau_*(\lambda)|\sigma|$ and diverging microcanonical entropy
     $$
     S_{\mathrm{GN}}(E, \sigma; \lambda) \;\sim\; 4 N \Phi_S(\tau_*(\lambda))\,|\sigma|^2 \;\longrightarrow\; +\infty,
     $$
     where $\tau_*(\lambda) > 0$ is the unique root of $\Phi_E(\tau) = \frac{|\lambda| - 1}{3}$, with
     $$
     \Phi_E(\tau) = \int_0^\infty \frac{x\sqrt{x^2+1}\,dx}{e^{\sqrt{x^2+1}/\tau} + 1}, \qquad \Phi_S(\tau) = \int_0^\infty x\left[\ln\!\left(1+e^{-\sqrt{x^2+1}/\tau}\right) + \frac{\sqrt{x^2+1}/\tau}{e^{\sqrt{x^2+1}/\tau} + 1}\right] dx.
     $$
     Hence $S_{\mathrm{GN}}(E, \sigma; \lambda) > S_{\mathrm{GN}}(E, 0)$ strictly once $|\sigma|$ passes the barrier, and $\sup_\sigma S_{\mathrm{GN}}(E, \sigma; \lambda) = +\infty$.

*Proof.*
1. For $|\lambda| \le 1$, Lemma 5.1(3) gives $E_{\mathrm{vac}, \lambda}(\sigma) > \frac{4}{3}N(1 - |\lambda|)|\sigma|^3 \ge 0$ for all $\sigma \neq 0$. Thus at fixed total energy $E > 0$, the available thermal excitation energy satisfies $E_{\mathrm{th}} = E - E_{\mathrm{vac},\lambda}(\sigma) < E = E_{\mathrm{th}}|_{\sigma=0}$. Moreover, for any fixed $E_{\mathrm{th}} > 0$, thermodynamic differentiation of the free Fermi gas $F_{\mathrm{th}}(\sigma, T) = E_{\mathrm{th}} - T S$ gives
   $$
   \left(\frac{\partial S}{\partial(\sigma^2)}\right)_{E_{\mathrm{th}}} = -\frac{1}{T}\left(\frac{\partial F_{\mathrm{th}}}{\partial(\sigma^2)}\right)_T = -\frac{2N}{T}\sum_{\ell=1}^\infty \frac{\ell}{\sqrt{\ell^2+\sigma^2}\bigl(e^{\sqrt{\ell^2+\sigma^2}/T} + 1\bigr)} \;<\; 0.
   $$
   Since $S$ strictly increases with $E_{\mathrm{th}}$ (because $(\partial S/\partial E_{\mathrm{th}})_\sigma = 1/T > 0$) and strictly decreases with $\sigma^2$ at fixed $E_{\mathrm{th}}$, we obtain $S_{\mathrm{GN}}(E, \sigma; \lambda) < S_{\mathrm{GN}}(E, 0)$ for all $\sigma \neq 0$.
2. For $|\lambda| > 1$ and $\operatorname{sgn}(\lambda)\sigma < 0$ with $|\sigma| \to \infty$, $E_{\mathrm{th}} = E - E_{\mathrm{vac},\lambda}(\sigma) = \frac{4}{3}N(|\lambda|-1)|\sigma|^3 + O(|\sigma|)$. Setting $T = \tau|\sigma|$ and replacing $\sum_{\ell=1}^\infty$ by the Riemann integral in $x = \ell/|\sigma|$ gives $E_{\mathrm{th}} = 4N|\sigma|^3 \Phi_E(\tau) + O(|\sigma|^2)$ and $S = 4N|\sigma|^2 \Phi_S(\tau) + O(|\sigma|)$. Because $\Phi_E(\tau)$ increases strictly continuously from $0$ (as $\tau \to 0^+$) to $+\infty$ (as $\tau \to \infty$), $\Phi_E(\tau) = \frac{|\lambda|-1}{3}$ has a unique solution $\tau_*(\lambda) > 0$ with $\Phi_S(\tau_*(\lambda)) > 0$, proving $S_{\mathrm{GN}}(E, \sigma; \lambda) \sim 4N\Phi_S(\tau_*(\lambda))|\sigma|^2 \to +\infty$. $\square$

### 5.3 Quantitative Normalization Matching to Skew-Whiffed DGKT

Compare the three leading universal coefficients of any 3D large-$N$ CFT on unit $\mathbb{R}\times S^2$:
$$
E_0(\alpha) = A_2 \alpha^2 + \cdots \quad (|\alpha|\ll 1), \qquad E_0(\alpha) \sim A_3 |\alpha|^3 \quad (|\alpha|\gg 1), \qquad S(T, \alpha=0) \sim c_{\mathrm{th}} T^2 \quad (T \gg 1).
$$
The combination
$$
\mathcal{J} \;\equiv\; \frac{A_3\sqrt{c_{\mathrm{th}}}}{A_2^{3/2}}
$$
is strictly invariant under both arbitrary rescalings of the operator normalization $\alpha \to \kappa \alpha$ and rescalings of $N$. Evaluating $\mathcal{J}$ gives:
- **Skew-whiffed DGKT** ($A_2 = \frac{1}{2\pi G_N}$, $A_3 = \frac{s_c}{6 G_N}$, $c_{\mathrm{th}} = \frac{16\pi^3}{9 G_N}$ from $S_{\mathrm{SAdS}} = \frac{\pi r_+^2}{G_N}$ with $T = \frac{3 r_+}{4\pi}$):
  $$
  \mathcal{J}_{\mathrm{DGKT}} = \frac{4\sqrt{2}\,\pi^3}{9}\,s_c = 17.913397\ldots
  $$
- **3D Critical Gross–Neveu** ($A_2 = N$, $A_3 = \frac{4}{3}N$, $c_{\mathrm{th}} = 9\zeta(3) N$):
  $$
  \mathcal{J}_{\mathrm{GN}} = 4\sqrt{\zeta(3)} = 4.385534\ldots
  $$
In a strongly coupled holographic dual whose light sector consists of a single $\Delta_- = 1$ operator coupled to an active fraction $p = N_{\mathrm{active}}/N_{\mathrm{tot}}$ of the thermal degrees of freedom (with $(1-p) N_{\mathrm{tot}}$ spectator CFT degrees of freedom contributing to $c_{\mathrm{th}}$ but decoupled from $\sigma$), we have $A_2, A_3 \propto p N_{\mathrm{tot}}$ and $c_{\mathrm{th}} \propto N_{\mathrm{tot}}$, so $\mathcal{J}(p) = 4\sqrt{\zeta(3)/p}$. Choosing $p = (\mathcal{J}_{\mathrm{GN}}/\mathcal{J}_{\mathrm{DGKT}})^2 = 0.059936$ matches both $S_{\mathrm{SAdS}}(T)$ and the exact bulk threshold $s_c = 0.91917004$ simultaneously; setting $\lambda = f/s_c$ in `verify_all.py` (Suite 6) quantitatively reproduces safety for $f = 0, 4/5, s_c$ ($\max S/S_0 < 1$) and microcanonical entropy violation at $f = 1$ ($S/S_0 = 1.632$ at $\sigma = -8$, $S/S_0 = 3.183$ at $\sigma = -12$, plus finite-entropy states at $E = 0$ and $E = -10 N$, matching the analytic scaling $\tau_* = 0.329754$, $4\Phi_S(\tau_*) = 0.439223$ to $< 0.1\%$).

---

## 6. Quantization, Regime of Validity, and Nonsupersymmetric Vacuum Interpretation

### 6.1 Exact Quantization Specification

- **Bulk mass window and boundary condition:** The sole tachyon of skew-whiffed DGKT has $m^2 L^2 = -2 \in (-\frac{9}{4}, -\frac{5}{4})$, admitting both standard ($\Delta_+ = 2$, $\alpha = 0$) and alternate ($\Delta_- = 1$, $\beta = 0$) quantizations. The designer boundary condition $\beta = f\alpha^2$ exists **exclusively in the alternate ($\Delta_- = 1$) quantization** deformed by the classically marginal cubic triple-trace potential $w(\alpha) = \frac{f}{3}\alpha^3$, which explicitly breaks the axionic $\mathbb{Z}_2$ symmetry $\mathcal{O}_1 \to -\mathcal{O}_1$ while preserving the classical 3D conformal algebra $\mathfrak{so}(3,2)$ at leading order in $1/N_{\mathrm{eff}}$.
- **Subleading $1/N_{\mathrm{eff}}$ running:** At infinite $N_{\mathrm{eff}}$, $f$ is an exactly marginal line of boundary theories ($\beta(f) = O(1/N_{\mathrm{eff}})$). At large but finite $N_{\mathrm{eff}}$, $1/N_{\mathrm{eff}}$ loops induce slow logarithmic running $\mu\frac{df}{d\mu} = O(1/N_{\mathrm{eff}})$, so the sharp threshold $|f| = s_c$ is controlled up to $O(N_{\mathrm{eff}}^{-1})$ corrections throughout the planar large-$N$ regime.

### 6.2 Parametric Regime of Validity for Skew-Whiffed DGKT

In the skew-whiffed DGKT flux family (`hep-th/0505160`, `1002.4498`, `2202.00682`, `2207.14285`), fix $O(1)$ quanta $m_0, p$ satisfying the O6 tadpole bound $m_0 p < 0$ (specifically choosing a D6-free flux sector as in `2207.14285`, where known D8-brane flux-changing decays are tadpole-forbidden and D2/D4/D6 branes are subextremal or extremal) and scale the unconstrained $F_4$ fluxes $|e_1| \sim |e_2| \sim |e_3| \sim n \gg 1$. Direct evaluation of the DGKT vacuum equations (verified in `verify_all.py`, Suite 7) gives:
$$
v_{i,0} \sim n^{1/2}, \qquad \mathcal{V}_0 = \kappa v_{1,0}v_{2,0}v_{3,0} \sim n^{3/2} \gg 1, \qquad \sigma_0 \sim n^{3/2}, \qquad g_s = \frac{\sqrt{\mathcal{V}_0}}{e^{-D_0}} \sim n^{-3/4} \ll 1,
$$
$$
|V_0| \sim n^{-9/2} M_{\mathrm{Pl}}^4 \implies L M_{\mathrm{Pl}} \sim n^{9/4} \gg 1 \implies N_{\mathrm{eff}} \sim c_T \sim \frac{L^2}{G_N} \sim n^{9/2} \gg 1,
$$
$$
\frac{M_s}{M_{\mathrm{Pl}}} \sim \frac{g_s}{\sqrt{\mathcal{V}_0}} \sim n^{-3/2} \implies M_s L \sim n^{3/4} \gg 1, \qquad M_{\mathrm{KK}} \sim \frac{M_s}{\mathcal{V}_0^{1/6}} \sim n^{-7/4} M_{\mathrm{Pl}} \implies M_{\mathrm{KK}} L \sim n^{1/2} \gg 1.
$$
Thus the semiclassical 3D boundary calculation describes the nonsupersymmetric skew-whiffed DGKT vacuum in the **simultaneously weakly coupled, large-volume, parametrically scale-separated, planar large-$N$ regime** $n \gg 1$, subject to three explicit EFT boundaries:
1. **Moduli-space control:** On every smooth soliton and hairy black hole solution (and on the rational Penrose-violating profiles), the bulk scalar remains strictly bounded inside $|\phi(r)| < \phi_{\mathrm{IR}} \approx 0.9003$, never approaching infinite distance in moduli space, with bulk curvature $O(L^{-2}) \ll M_{\mathrm{KK}}^2 \sim n L^{-2}$.
2. **Condensate UV cutoff:** Because $\alpha$ has mass dimension $1$ on $\mathbb{R}\times S^2$, local 4D EFT / 3D dual CFT control requires $|\alpha| \ll M_{\mathrm{KK}} L \sim n^{1/2}$ (and energies $E \ll N_{\mathrm{eff}} (M_{\mathrm{KK}} L)^3$); for $n \gg 1$, this parametrically large window easily contains the entire sphaleron barrier ($|\alpha_*| \approx 1.48$), the zero-crossing ($|\alpha_0| \approx 2.43$), and the Penrose-violating data at $|\alpha| = 3$–$10$.
3. **Global vs. metastable (Wheeler–DeWitt patch) validity:**
   - For $|f| \le 4/5$ (and $|f| \le s_c$ in the tachyon truncation), in the D6-free flux sector with no known brane-mediated decay routes (`2207.14285`), the boundary effective potential has unique global minimum $\alpha = 0$ with $E \ge 0$ and $\Delta S_{\max} = 0$, so the large-$N$ boundary CFT description is consistent globally in time at leading order in $1/N_{\mathrm{eff}}$.
   - For $|f| > s_c$ (including $f = 1$), the boundary Hamiltonian is unbounded below along $\operatorname{sgn}(f)\alpha \to -\infty$ behind a finite barrier of height $E_{\mathrm{bar}}(f) = \frac{1}{2 G_N L^2}\mathcal{V}_f(\alpha_*) \propto N_{\mathrm{eff}}$. Semiclassically, the $\alpha = 0$ vacuum is metastable with exponentially suppressed tunneling rate $\Gamma \sim e^{-O(N_{\mathrm{eff}})}$, while macroscopic initial data prepared past the barrier ($|\alpha| > |\alpha_0|$) roll down the runaway cubic potential in $O(L)$ time—precisely reproducing the bulk big-crunch vacuum decay of `arXiv:2611.21722` and restricting the dual boundary description of excited states to the pre-crunch Wheeler–DeWitt patch / UV-cutoff effective theory.

---

## 7. Verified References

All references below were opened and verified directly from arXiv metadata/sources:

1. N. Engelhardt and R. Nally, *Cosmic Censorship in the Landscape of SUSY-Broken AdS Vacua*, `arXiv:2611.21722` (2026).
2. O. DeWolfe, A. Giryavets, S. Kachru, and W. Taylor, *Type IIA Moduli Stabilization*, JHEP **07** (2005) 066, `hep-th/0505160`.
3. P. Narayan and S. P. Trivedi, *On The Stability Of Non-Supersymmetric AdS Vacua*, JHEP **07** (2010) 089, `arXiv:1002.4498`.
4. F. Marchesano, J. Quirant, and M. Zatti, *New instabilities for non-supersymmetric $\mathrm{AdS}_4$ orientifold vacua*, JHEP **10** (2022) 026, `arXiv:2207.14285`.
5. F. Apers, M. Montero, T. Van Riet, and T. Wrase, *Comments on classical AdS flux vacua with scale separation*, JHEP **05** (2022) 167, `arXiv:2202.00682`.
6. F. Apers, J. P. Conlon, S. Ning, and F. Revello, *Integer Conformal Dimensions for Type IIA Flux Vacua*, Phys. Rev. D **105** (2022) 106029, `arXiv:2202.09330`.
7. I. R. Klebanov and E. Witten, *AdS/CFT Correspondence and Symmetry Breaking*, Nucl. Phys. B **556** (1999) 89–114, `hep-th/9905104`.
8. E. Witten, *Multi-Trace Operators, Boundary Conditions, And AdS/CFT Correspondence*, `hep-th/0112258` (2001).
9. T. Hertog and G. T. Horowitz, *Designer Gravity and Field Theory Effective Potentials*, Phys. Rev. Lett. **94** (2005) 221301, `hep-th/0412169`.
10. M. Henneaux, C. Martínez, R. Troncoso, and J. Zanelli, *Asymptotic behavior and Hamiltonian analysis of anti-de Sitter gravity coupled to scalar fields*, Annals Phys. **322** (2007) 824–848, `hep-th/0603185`.
11. A. J. Amsel and D. Marolf, *Energy Bounds in Designer Gravity*, Phys. Rev. D **74** (2006) 064006, `hep-th/0605101`.
12. A. J. Amsel, T. Hertog, S. Hollands, and D. Marolf, *A tale of two superpotentials: Stability and Instability in Designer Gravity*, Phys. Rev. D **75** (2007) 084008, `hep-th/0701038`.
13. T. Faulkner, G. T. Horowitz, and M. M. Roberts, *New stability results for Einstein scalar gravity*, Class. Quant. Grav. **27** (2010) 205007, `arXiv:1006.2387`.
14. N. Engelhardt and A. C. Wall, *Coarse Graining Holographic Black Holes*, JHEP **05** (2019) 160, `arXiv:1806.01281`.
15. N. Engelhardt and G. T. Horowitz, *A Holographic Argument for the Penrose Inequality in AdS*, Phys. Rev. D **99** (2019) 126009, `arXiv:1903.00555`.
16. Å. Folkestad, *The Penrose Inequality as a Constraint on the Low Energy Limit of Quantum Gravity*, Phys. Rev. Lett. **130** (2023) 121501, `arXiv:2209.00013`.
17. Å. Folkestad, *Holographic Time Crystals vs Penrose*, JHEP **03** (2026) 203, `arXiv:2502.01723`.
