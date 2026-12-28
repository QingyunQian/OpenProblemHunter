# Exact Resolution of PC-4587: Obstruction to Obtaining the Genus-One Orientable JT Spectral Correlator $Z_{1,2}(\beta_1,\beta_2)$ from Periodic Geodesics of a Single Hyperbolic Manifold Beyond the Universal Late-Time Limit

**Problem:** PC-004587 (`PC-4587`)  
**Verdict:** **Negative beyond the universal late-time ($\tau$-scaling) approximation** (sharp characterization of what periodic-orbit correlations reproduce vs. why and how every single-system protocol fails at general $(\beta_1, \beta_2)$).

---

## Executive Summary and Main Determination

We consider a quantum particle moving on a single compact $f$-dimensional hyperbolic manifold $\mathcal{K} = \mathbb{H}^f/\Gamma$ of constant sectional curvature $-1$ and volume $\mathcal{V}_f = \operatorname{Vol}(\mathcal{K})$, threaded by generic $U(1)$ Aharonov–Bohm fluxes $\chi : \pi_1(\mathcal{K}) \to U(1)$ ($\chi_\gamma \neq \pm 1$) that break time-reversal symmetry ($\kappa = 1$, unitary/GUE symmetry class matching orientable Jackiw–Teitelboim gravity) and eliminate the constant $\lambda_0 = 0$ mode. Following Haneder, Urbina, Moreno, Weber, and Richter (`arXiv:2410.02270`), the exact Selberg trace formula for the shifted Hamiltonian $\hat{H} = \frac{1}{4}(-\Delta_\chi - \rho_f^2)$ with $\rho_f = (f-1)/2$ reproduces in the large-dimension limit ($f \to \infty$ with $e^{S_0} = 4\mathcal{V}_f \mathcal{N}_f \gg 1$) the exact JT disk density $\bar\rho_E(E) = e^{S_0}\frac{\sinh(2\pi\sqrt{E})}{4\pi^2}$ and, under the prescribed finite-resolution length-spectrum coarse graining of uncorrelated primitive geodesics, the exact orientable double-trumpet correlator $Z_{0,2}^{\mathrm{JT}}(\beta_1, \beta_2) = \frac{\sqrt{\beta_1\beta_2}}{2\pi(\beta_1+\beta_2)}$.

The exact next term in the orientable JT gravity topological expansion is uniquely fixed by Weil–Petersson geometry / Eynard–Orantin topological recursion (`arXiv:1903.11115`):
$$Z_{1,2}^{\mathrm{JT}}(\beta_1, \beta_2) = \frac{\sqrt{\beta_1\beta_2}}{12\pi}\Big[2\big(\beta_1^2 + \beta_1\beta_2 + \beta_2^2\big) + 4\pi^2(\beta_1 + \beta_2) + 3\pi^4\Big].$$

**Main Determination:**
1. **In the universal late-time ($\tau$-scaling) limit** ($\beta_1 = \beta + i t$, $\beta_2 = \beta - i t$ with $t = \tau e^{S_0} \to \infty$ at fixed $\beta > 0$, after $f \to \infty$ with $e^{S_0} \gg 1$, under local energy-window smoothing $\bar\rho(E)^{-1} \ll \Delta E \ll \min(E, \beta^{-1})$ and non-perturbative Riemann–Siegel / Selberg-zeta periodic-orbit resummation), periodic-geodesic correlations of a single time-reversal-broken hyperbolic manifold **do** reproduce the leading late-time genus-one coefficient:
   $$Z_{1,2}^{\mathrm{PO, RS}}(\beta + it, \beta - it) = -\frac{|t|^3}{6\pi} = \lim_{t\to\infty}\frac{Z_{1,2}^{\mathrm{JT}}(\beta + it, \beta - it)}{1} \qquad (\text{leading } \mathcal{O}(t^3) \text{ term only}).$$
2. **Beyond the universal late-time approximation** — as a function of two general inverse temperatures $(\beta_1, \beta_2)$ (at finite real $\beta_1, \beta_2 > 0$, asymmetric complex $(\beta_1, \beta_2)$, or subleading $\mathcal{O}(t), \mathcal{O}(t^{-1})$ orders along $\beta \pm it$) — **NO**: $Z_{1,2}^{\mathrm{JT}}(\beta_1, \beta_2)$ **cannot** be obtained from correlations between periodic geodesics of an individual compact hyperbolic manifold under **any** of the four single-system periodic-orbit smoothing or coarse-graining protocols:
   - **Standard perturbative periodic-orbit encounter theory with semiclassical smoothing** ($\langle \cdot \rangle_{\mathrm{sc}}$): exact GUE cancellation of the $(2)^2$ and $(3)^1$ encounters in every dimension $f \ge 2$ gives $Z_{1,2}^{\mathrm{PO, enc}}(\beta_1, \beta_2) \equiv 0$ identically (Theorem 2a).
   - **Geometric encounter correlations under the prescribed finite-resolution length coarse graining** ($\langle \cdot \rangle_{\mathrm{cg}}$ of `arXiv:2410.02270` Sec. V): without rapid oscillatory phase cancellation, the exact $f$-dimensional $(2)^2$ and $(3)^1$ encounter weights do not cancel, depend explicitly on the arbitrary phase-space linearization cutoff as $c^{4(f-1)}$, produce spurious poles $(\beta_1+\beta_2)^{-5/2}$ and $(\beta_1+\beta_2)^{-2}$ absent from $Z_{1,2}^{\mathrm{JT}}$, and suffer a **super-exponential classical-vs-quantum phase-space catastrophe** as $f \to \infty$ because $\operatorname{Vol}(S\mathcal{K})/e^{S_0} = \operatorname{Vol}(S^{f-1})/(4\mathcal{N}_f) \sim (4\pi e/f)^f \to 0$ (Theorem 2b–c).
   - **Non-perturbative Riemann–Siegel / Selberg-zeta action-correlation kernel $F_{\mathrm{RS}}(\bar{L}, \delta L)$** substituted into the finite-resolution coarse-graining integral: exhibits a sharp crossover at $t_{\mathrm{cross}}(\beta, S_0) = \beta^{1/4} e^{S_0/2}$ governed by an exact parameter-free scaling function $\Psi_{\mathrm{RS}}(u)$. For $u = t/(\beta^{1/4}e^{S_0/2}) \gg 1$ it recovers $-\frac{e^{-2S_0} t^3}{6\pi}$ with **zero** $\mathcal{O}(e^{-2S_0} t)$ subleading term ($\Psi_{\mathrm{RS}}(u) = \frac{u^3}{6\pi} + 0\cdot u + \frac{1}{4\pi u} + \mathcal{O}(u^{-3})$), while for $u \ll 1$ (all finite $t$ and all real Euclidean $\beta_1, \beta_2 > 0$) it produces $-e^{-S_0/2}\mathcal{I}(\beta_1, \beta_2)$ (with $\mathcal{I}(\beta, \beta) = c_{\mathrm{RS}}\beta^{3/4}$, $c_{\mathrm{RS}}^{\mathrm{pos}} \approx 0.04971230$ on $L_1, L_2 \ge 0$ and $c_{\mathrm{RS}}^{\mathrm{unr}} = \frac{2^{1/4}\Gamma(1/4)}{12\pi^{3/2}} \approx 0.06452567$ for unrestricted $\delta L$) — the wrong topological power ($e^{-S_0/2}$ instead of $e^{-2S_0}$), wrong sign (negative vs. positive), and wrong temperature scaling ($\beta^{3/4}$ vs. $\beta^3, \beta^2, \beta$). Likewise, restricting the bulk sine kernel directly to $E_1, E_2 \ge 0$ diverges logarithmically as $\frac{S_0}{3\pi^2} + \mathcal{O}(1)$ at real $\beta_1 = \beta_2$ (Theorem 3).
   - **Idealized Airy-edge completion, finite-$f$ matrix-model recursion, and exact single-manifold short-orbit / flux obstructions**: Even an assumed RMT Airy soft edge yields only $Z_{1,2}^{\mathrm{Airy}}(\beta_1,\beta_2) = \frac{\sqrt{\beta_1\beta_2}}{6\pi}(\beta_1^2+\beta_1\beta_2+\beta_2^2)$, missing both Weil–Petersson terms $\frac{\pi}{3}\sqrt{\beta_1\beta_2}(\beta_1+\beta_2)$ and $\frac{\pi^3}{4}\sqrt{\beta_1\beta_2}$ (giving $98.4\%$ error at $\beta_1 = \beta_2 = 1$ and shifting the SFF zero-crossing from $t_*^{\mathrm{JT}}(1) \approx 13.733$ to $t_*^{\mathrm{Airy}}(1) = \sqrt{3} \approx 1.732$). Meanwhile, any fixed manifold $\mathcal{K}$ has $Z_{1,1}^{\mathrm{PO}}(\beta) \equiv 0$ (violating the topological recursion coupling $W_{1,1} W_{0,2} \to W_{1,2}$), an exact high-temperature systole suppression $\mathcal{O}((\beta_1\beta_2)^{-1/2} e^{-l_0^2(1/\beta_1+1/\beta_2)})$ incompatible with JT's algebraic $\frac{\pi^3}{4}\sqrt{\beta_1\beta_2}$, an exact $\mathrm{SO}(f-1)$ Haar stability-factor deviation $(1-e^{-2l})^{-3} \neq 1$ for all $f \ge 4$ (and purely hyperbolic blowup $(1-e^{-l})^{-2(f-1)} \to \infty$), and an exponential homology-sector explosion $e^{+\rho_f^2(\beta_1+\beta_2)/4}$ under single-manifold Aharonov–Bohm flux averaging (Theorems 1, 4, 5).

---

## 1. Exact Setup, Normalization Audit, and Target JT Amplitude $Z_{1,2}^{\mathrm{JT}}(\beta_1, \beta_2)$

### 1.1 Exact Selberg Trace Formula on $\mathcal{K} = \mathbb{H}^f/\Gamma$ and Normalization Resolution

Let $\mathcal{K} = \mathbb{H}^f / \Gamma$ be a compact oriented $f$-dimensional Riemannian manifold of constant sectional curvature $-1$ and volume $\mathcal{V}_f = \operatorname{Vol}(\mathcal{K})$, equipped with a flat unitary line bundle defined by a generic character $\chi : \pi_1(\mathcal{K}) \to U(1)$ ($\chi_\gamma \neq \pm 1$ on generating homology cycles) to break time-reversal symmetry ($\kappa = 1$, corresponding to orientable JT gravity / GUE). On $\mathbb{H}^f$, the bottom of the $L^2$-spectrum of $-\Delta$ is $\rho_f^2 = \frac{(f-1)^2}{4}$ (note that `arXiv:2410.02270` Eq. (3.1) prints $(f-1)/4$, which coincides with $(f-1)^2/4$ at $f=2$; the exact shift for all $f \ge 2$ is $\rho_f^2 = (f-1)^2/4$). Parameterizing eigenvalues of the twisted Laplacian $-\Delta_\chi$ as $\lambda_n = p_n^2 + \rho_f^2$ and defining the shifted Hamiltonian
$$\hat{H} = \frac{1}{4}\big(-\Delta_\chi - \rho_f^2\big), \qquad E_n = \frac{p_n^2}{4},$$
the non-trivial character $\chi \not\equiv 1$ removes the constant eigenfunction $\lambda_0 = 0$. (Any finitely many exceptional small eigenvalues $\lambda_n \in (0, \rho_f^2)$ have $p_n = i\nu_n$, $E_n = -\nu_n^2/4 < 0$, and are manifold-specific; we discuss their impact in Section 6.)

For the heat-kernel test function $h(p) = e^{-\beta p^2/4}$ ($\operatorname{Re}\beta > 0$, analytically continued to $\beta = \beta_R + it$ with $\beta_R > 0$), whose Fourier transform is $g(l) = \frac{1}{2\pi}\int_{-\infty}^\infty h(p) e^{-ipl}\,dp = \frac{e^{-l^2/\beta}}{\sqrt{\pi\beta}} \equiv Z_{\mathrm{Sch}}^{\mathrm{t}}(\beta, l)$, the exact Selberg trace formula decomposes $Z(\beta) = \operatorname{Tr}(e^{-\beta\hat{H}}) = Z_{\mathrm{Weyl}}(\beta) + Z_{\mathrm{PO}}(\beta)$:
$$Z_{\mathrm{Weyl}}(\beta) = \mathcal{V}_f \int_0^\infty dp\,\Phi_f(p)\, e^{-\beta p^2/4}, \qquad Z_{\mathrm{PO}}(\beta) = \sum_{\gamma \in \Gamma_{\mathrm{prim}}} \sum_{m=1}^\infty \frac{\chi_\gamma^m\, l_\gamma}{S_f(m, l_\gamma)}\, Z_{\mathrm{Sch}}^{\mathrm{t}}(\beta, m l_\gamma), \tag{1.1}$$
where $\Gamma_{\mathrm{prim}}$ runs over oriented primitive closed geodesics of length $l_\gamma$ (each unoriented geodesic appearing with both orientations $\gamma, \gamma^{-1}$, where $l_{\gamma^{-1}} = l_\gamma$ and $\chi_{\gamma^{-1}} = \chi_\gamma^*$), the exact Selberg stability denominator for a loxodromic element with transverse holonomy $R_\gamma \in \mathrm{SO}(f-1)$ (eigenvalues $e^{\pm i\theta_{\gamma,j}}$) is
$$S_f(m, l_\gamma) = e^{(f-1)m l_\gamma/2}\big|\det(I_{f-1} - e^{-m l_\gamma} R_\gamma^m)\big| = \prod_{j=1}^{f-1}\left|2\sinh\!\left(\frac{m}{2}(l_\gamma + i\theta_{\gamma,j})\right)\right|, \tag{1.2}$$
and the exact Plancherel measure on $\mathbb{H}^f$ is (`arXiv:2410.02270` Eq. (3.9)):
$$\Phi_f(p) = \frac{f}{(4\pi)^{f/2}\Gamma\!\left(\frac{f+2}{2}\right)} \frac{\left|\Gamma\!\left(ip + \frac{f-1}{2}\right)\right|^2}{|\Gamma(ip)|^2} = \begin{cases} \mathcal{N}_{f,\mathrm{odd}}\,\dfrac{p}{2\pi^2}\,(\pi p)\displaystyle\prod_{k=1}^{(f-3)/2}\!\left(1+\frac{p^2}{k^2}\right), & f \text{ odd}, \\[12pt] \mathcal{N}_{f,\mathrm{even}}\,\dfrac{p}{2\pi^2}\,\tanh(\pi p)\displaystyle\prod_{k=0}^{(f-4)/2}\!\left(1+\frac{p^2}{(k+1/2)^2}\right), & f \text{ even}, \end{cases} \tag{1.3}$$
with
$$\mathcal{N}_{f,\mathrm{odd}} = \frac{2\left(\frac{f-1}{2}\right)!\left(\left(\frac{f-3}{2}\right)!\right)^2}{\pi^{(f-1)/2}(f-1)!}, \qquad \mathcal{N}_{f,\mathrm{even}} = \frac{\Gamma\!\left(\frac{f-1}{2}\right)^2}{(2\pi)^{(f-2)/2}(f-2)!!}. \tag{1.4}$$

**Exact Factor-of-4 Normalization Audit.** Changing variables $E = p^2/4$ gives $p\,dp = 2\,dE$, so
$$\int_0^\infty \frac{p\,dp}{2\pi^2}\,\sinh(\pi p)\, e^{-\beta p^2/4} = \int_0^\infty \frac{dE}{\pi^2}\,\sinh(2\pi\sqrt{E})\, e^{-\beta E} = 4 \int_0^\infty dE\,\frac{\sinh(2\pi\sqrt{E})}{4\pi^2}\, e^{-\beta E} = 4\,Z_{0,1}^{\mathrm{JT}}(\beta). \tag{1.5}$$
(In `arXiv:2410.02270` Eq. (4.3) a factor of $4$ is implicitly absorbed into $\mathcal{V}$.) Tracking this exact factor is essential at genus one because $e^{-2S_0} Z_{1,2}^{\mathrm{JT}}$ scales as $e^{-2S_0} = (4\mathcal{V}_f\mathcal{N}_f)^{-2}$, a factor of $16$ difference if dropped. Thus the exact entropy parameter and mean densities in $E$- and $p$-space are:
$$e^{S_0} \equiv 4\,\mathcal{V}_f \mathcal{N}_f, \qquad \bar\rho_E(E) = e^{S_0}\,\rho_0(E) = e^{S_0}\,\frac{\sinh(2\pi\sqrt{E})}{4\pi^2}, \qquad \bar\rho_p(p) = \frac{p}{2}\bar\rho_E\!\left(\frac{p^2}{4}\right) = e^{S_0}\,\frac{p}{8\pi^2}\sinh(\pi p). \tag{1.6}$$
In the $f \to \infty$ limit (for both odd and even $f$), truncating the infinite products for $\sinh(\pi p)$ and $\cosh(\pi p)$ gives the exact $1/f$ expansion:
$$\mathcal{V}_f \Phi_f(p) = \bar\rho_p(p)\left(1 - \frac{2p^2}{f} + \mathcal{O}(f^{-2})\right) \qquad \text{(uniformly on compact } p\text{-sets)}. \tag{1.7}$$

### 1.2 Exact Orientable JT Gravity Amplitudes and General Topological Recursion

With $\rho_0(E) = \frac{\sinh(2\pi\sqrt{E})}{4\pi^2}$ and $Z_{0,2}^{\mathrm{JT}}(\beta_1, \beta_2) = \frac{\sqrt{\beta_1\beta_2}}{2\pi(\beta_1+\beta_2)}$, the Saad–Shenker–Stanford (`arXiv:1903.11115`) parameters are uniquely fixed to $\gamma = \frac{1}{2}$, $\alpha = 1$, with spectral curve $y_{\mathrm{JT}}(z) = \frac{\sin(2\pi z)}{4\pi}$. Under the geodesic length rescaling $b_i = 2 l_i$,
$$b_i\,db_i\,Z_{\mathrm{Sch}}^{\mathrm{trumpet, SSS}}(\beta_i, b_i) = (4 l_i\,dl_i)\,\frac{e^{-l_i^2/\beta_i}}{2\sqrt{\pi\beta_i}} = 2\, l_i\,dl_i\,Z_{\mathrm{Sch}}^{\mathrm{t}}(\beta_i, l_i).$$
Therefore:
- **Double trumpet ($g=0, n=2$):**
  $$Z_{0,2}^{\mathrm{JT}}(\beta_1, \beta_2) = \int_0^\infty l\,dl\,Z_{\mathrm{Sch}}^{\mathrm{t}}(\beta_1, l)\,Z_{\mathrm{Sch}}^{\mathrm{t}}(\beta_2, l) = \frac{\sqrt{\beta_1\beta_2}}{2\pi(\beta_1 + \beta_2)}. \tag{1.8}$$
- **Genus-one tadpole ($g=1, n=1$):** Using $\widetilde{V}_{1,1}(b) = \frac{1}{48}(b^2 + 4\pi^2)$,
  $$Z_{1,1}^{\mathrm{JT}}(\beta) = \int_0^\infty b\,db\,\widetilde{V}_{1,1}(b)\,\frac{e^{-b^2/(4\beta)}}{\sqrt{4\pi\beta}} = \frac{\beta^{3/2}}{12\sqrt{\pi}} + \frac{\pi^{3/2}\beta^{1/2}}{12}. \tag{1.9}$$
- **Genus-one two-boundary amplitude ($g=1, n=2$):** Using the exact Weil–Petersson volume $V_{1,2}(b_1, b_2) = \frac{1}{192}(4\pi^2 + b_1^2 + b_2^2)(12\pi^2 + b_1^2 + b_2^2)$, the rescaled geodesic-length kernel is
  $$\widetilde{V}_{1,2}(l_1, l_2) \equiv 4\,V_{1,2}(2l_1, 2l_2) = \frac{1}{3}\big(\pi^2 + l_1^2 + l_2^2\big)\big(3\pi^2 + l_1^2 + l_2^2\big) = \frac{1}{3}(l_1^2 + l_2^2)^2 + \frac{4\pi^2}{3}(l_1^2 + l_2^2) + \pi^4, \tag{1.10}$$
  and exact Gaussian integration gives:
  $$Z_{1,2}^{\mathrm{JT}}(\beta_1, \beta_2) = \int_0^\infty l_1\,dl_1 \int_0^\infty l_2\,dl_2\,\widetilde{V}_{1,2}(l_1, l_2)\,Z_{\mathrm{Sch}}^{\mathrm{t}}(\beta_1, l_1)\,Z_{\mathrm{Sch}}^{\mathrm{t}}(\beta_2, l_2) = \frac{\sqrt{\beta_1\beta_2}}{12\pi}\Big[2\big(\beta_1^2 + \beta_1\beta_2 + \beta_2^2\big) + 4\pi^2(\beta_1 + \beta_2) + 3\pi^4\Big]. \tag{1.11}$$

**General One-Cut Topological Recursion Formula.** For any double-scaled Hermitian matrix integral with spectral curve $y(z) = c_1 z + c_3 z^3 + c_5 z^5 + \mathcal{O}(z^7)$ (corresponding to $\rho_0(E) = \frac{1}{\pi}(c_1 E^{1/2} - c_3 E^{3/2} + c_5 E^{5/2} - \cdots)$), Eynard–Orantin recursion (`arXiv:1903.11115` Eq. (432)) gives:
$$W_{0,3}(z_1, z_2, z_3) = \frac{1}{2 c_1 z_1^2 z_2^2 z_3^2}, \qquad W_{1,1}(z_1) = \frac{c_1 - c_3 z_1^2}{16 c_1^2 z_1^4},$$
and $W_{1,2}(z_1, z_2) = W_{1,2}^{(A)}(z_1, z_2) + W_{1,2}^{(B)}(z_1, z_2)$, where $(A)$ comes from $W_{0,3}(z,-z,z_2)$ and $(B)$ comes from $W_{1,1}(z)W_{0,2}(-z,z_2) + W_{1,1}(-z)W_{0,2}(z,z_2)$:
$$W_{1,2}(z_1, z_2) = \frac{5 c_1^2 (z_1^4 + z_2^4) + 3 c_1^2 z_1^2 z_2^2 - 6 c_1 c_3 (z_1^4 z_2^2 + z_1^2 z_2^4) + (6 c_3^2 - 5 c_1 c_5) z_1^4 z_2^4}{32 c_1^4 z_1^6 z_2^6}. \tag{1.12}$$
Inverting $W_{1,2}(z_1, z_2) = 4 z_1 z_2 \int_0^\infty d\beta_1 d\beta_2\,e^{-\beta_1 z_1^2 - \beta_2 z_2^2} Z_{1,2}(\beta_1, \beta_2)$ gives the exact general formula:
$$Z_{1,2}^{\mathrm{TR}}(\beta_1, \beta_2) = \frac{\sqrt{\beta_1\beta_2}}{\pi}\left[\frac{\beta_1^2 + \beta_1\beta_2 + \beta_2^2}{24 c_1^2} - \frac{c_3}{8 c_1^3}(\beta_1 + \beta_2) + \frac{6 c_3^2 - 5 c_1 c_5}{32 c_1^4}\right]. \tag{1.13}$$
For JT gravity, $(c_1, c_3, c_5) = (\frac{1}{2}, -\frac{\pi^2}{3}, \frac{\pi^4}{15})$ reproduces (1.11) identically. Notably, the $W_{1,1} W_{0,2}$ loop-equation term contributes
$$Z_{1,2}^{(B)}(\beta_1, \beta_2) = \sqrt{\beta_1\beta_2}\left(\frac{\beta_1^2}{30\pi} + \frac{\beta_1\beta_2}{6\pi} + \frac{\beta_2^2}{6\pi} + \frac{\pi\beta_1}{9} + \frac{\pi\beta_2}{3} + \frac{17\pi^3}{180}\right),$$
showing that the non-vanishing genus-one tadpole $W_{1,1}$ is algebraically inseparable from $Z_{1,2}^{\mathrm{JT}}(\beta_1, \beta_2)$.

Along the spectral-form-factor (SFF) slice $\beta_1 = \beta + it$, $\beta_2 = \beta - it$ ($\beta > 0$, $t \ge 0$), Eq. (1.11) reads:
$$Z_{1,2}^{\mathrm{JT}}(\beta + it, \beta - it) = \frac{\sqrt{\beta^2 + t^2}}{12\pi}\big(-2 t^2 + 6\beta^2 + 8\pi^2\beta + 3\pi^4\big)$$
$$= -\frac{t^3}{6\pi} + \left(\frac{5\beta^2}{12\pi} + \frac{2\pi\beta}{3} + \frac{\pi^3}{4}\right) t + \left(\frac{13\beta^4}{48\pi} + \frac{\pi\beta^3}{3} + \frac{\pi^3\beta^2}{8}\right)\frac{1}{t} + \mathcal{O}(t^{-3}). \tag{1.14}$$
It is strictly positive for $0 \le t < t_*^{\mathrm{JT}}(\beta)$ and crosses zero at
$$t_*^{\mathrm{JT}}(\beta) = \sqrt{3\beta^2 + 4\pi^2\beta + \frac{3}{2}\pi^4}, \tag{1.15}$$
whereas the Airy limit $Z_{1,2}^{\mathrm{Airy}}(\beta_1, \beta_2) = \frac{\sqrt{\beta_1\beta_2}}{6\pi}(\beta_1^2 + \beta_1\beta_2 + \beta_2^2)$ crosses zero at $t_*^{\mathrm{Airy}}(\beta) = \sqrt{3}\beta$, and the $\tau$-scaled universal limit $-\frac{t^3}{6\pi}$ is negative for all $t > 0$.

---

## 2. Explicit Statement of Smoothing and Scaling Limits

For a single fixed compact hyperbolic manifold $\mathcal{K} = \mathbb{H}^f/\Gamma$, $Z(\beta) = \operatorname{Tr}(e^{-\beta\hat{H}})$ is deterministic, so $Z(\beta_1)Z(\beta_2) - Z(\beta_1)Z(\beta_2) \equiv 0$ identically without smoothing or coarse graining. To obtain connected spectral correlators from periodic geodesics of one system, one must specify both the **dimension/entropy scaling limit** and the **single-system smoothing/averaging protocol**.

### 2.1 Dimension and Entropy Scaling Limits

1. **Large-dimension Schwarzian limit (for $Z_{0,1}$):** Take $f \to \infty$ along a sequence of compact hyperbolic $f$-manifolds $\mathcal{K}_f$ with volumes $\mathcal{V}_f$ chosen so that $e^{S_0} = 4\mathcal{V}_f \mathcal{N}_f \gg 1$ (achievable at any $f$ via finite-sheeted covers). By Eq. (1.7), controlling the $1/f$ Plancherel error below the genus-one scale $e^{-2S_0}$ across energies $E \lesssim \max(\beta_1^{-1}, \beta_2^{-1})$ requires:
   $$f \gg \max\!\left(\frac{1}{\beta_1},\, \frac{1}{\beta_2},\, e^{2S_0}\right). \tag{2.1}$$
2. **Short-orbit / systole and stability scaling (for $Z_{0,2}$):** Let $l_0(\mathcal{K}_f) = \min_{\gamma \in \Gamma_{\mathrm{prim}}} l_\gamma > 0$ be the systole. Approximating the primitive geodesic sum by an integral down to $l = 0$ with $\bar\eta(l) l / S_f(1, l)^2 \to 1$ requires:
   $$l_0(\mathcal{K}_f) \ll \min\!\big(\sqrt{|\beta_1|},\, \sqrt{|\beta_2|}\big), \qquad \text{and } l \gg 1 \text{ (or } l \gg \ln(2f) \text{ for purely hyperbolic geodesics)}. \tag{2.2}$$

### 2.2 The Four Single-System Smoothing / Averaging Protocols

| Protocol | Operational Definition | Window / Scale Hierarchy | Result for $e^{-2S_0} Z_{1,2}$ |
| :--- | :--- | :--- | :--- |
| **(I) Semiclassical energy/time smoothing** $\langle \cdot \rangle_{\mathrm{sc}}$ (perturbative encounters) | Running average over energy window $\Delta E$ (or time window $\Delta t$ at $\beta_{1,2}=\beta\pm it$) | $\bar\rho(E)^{-1} \ll \Delta E \ll \min(E, \beta^{-1})$; $t_E \ll t \ll T_H(E)$ | **Identically $0$** in unitary class ($\kappa=1$) for all $f \ge 2$ (exact cancellation of $(2)^2$ and $(3)^1$) |
| **(II) Finite-resolution length coarse graining** $\langle \cdot \rangle_{\mathrm{cg}}$ (`2410.02270` Sec. V) on geometric encounters | Coarse-grained PSS length distribution $P^{\mathrm{cg}}(\mathbf{l})$ with encounter density $w_L^{(2)^2}, w_L^{(3)^1}$ | $l e^{-(f-1)l} \ll \delta l_{\mathrm{cg}} \ll \min(\sqrt{\beta_i}, l_0)$; no oscillatory $\delta l$-cancellation | **Fails catastrophically:** non-cancelling, cutoff-dependent ($c^{4(f-1)}$), poles $(\beta_1+\beta_2)^{-5/2}, (\beta_1+\beta_2)^{-2}$, super-exponential $\operatorname{Vol}(S\mathcal{K})^{-2}$ blowup |
| **(III) Non-perturbative Riemann–Siegel / Selberg-zeta action correlation** | Selberg-zeta functional equation / pseudo-orbit resummation yielding $K_p(\bar{L}) = \min(\frac{\bar{L}}{2\pi}, \bar\rho_p(p))$ and kernel $F_{\mathrm{RS}}(\bar{L}, \delta L)$ | $\tau$-scaling: $t = \tau e^{S_0} \gg t_{\mathrm{cross}} = \beta^{1/4} e^{S_0/2}$ vs. finite $(\beta_1, \beta_2)$: $t \ll t_{\mathrm{cross}}$ | **Matches ONLY** $-\frac{e^{-2S_0} t^3}{6\pi}$ for $t \gg t_{\mathrm{cross}}$ (zero $\mathcal{O}(e^{-2S_0} t)$); gives **wrong** $-e^{-S_0/2}\mathcal{I}(\beta_1,\beta_2)$ for $t \ll t_{\mathrm{cross}}$ and real $\beta_{1,2} > 0$ |
| **(IV) Single-manifold Aharonov–Bohm flux average** $\langle \cdot \rangle_{\vec{\varphi}}$ | Uniform average over $U(1)$ fluxes $\vec{\varphi} \in [0, 2\pi)^{b_1(\mathcal{K})}$ at fixed $\mathcal{K}$ | Fixed $\mathcal{K}$, $b_1(\mathcal{K}) \ge 1$ | Projects onto $[\gamma'] = -[\gamma] \neq 0$; **explodes** as $e^{+\rho_f^2(\beta_1+\beta_2)/4}$ at real $\beta_{1,2} > 0$ |

---

## 3. Theorem 1: 2D Laplace Uniqueness, Regularity on the Diagonal, and the $Z_{1,1} = 0$ Obstruction

Define the weighted periodic-orbit length distribution of $\mathcal{K}$ (retaining all repetitions $m \ge 1$):
$$\mu(L) \equiv \sum_{\gamma \in \Gamma_{\mathrm{prim}}} \sum_{m=1}^\infty \frac{\chi_\gamma^m\, l_\gamma}{S_f(m, l_\gamma)}\,\delta(L - m l_\gamma). \tag{3.1}$$
Then the exact Selberg trace formula (1.1) reads identically (for all $\operatorname{Re}\beta > 0$ and all $p > 0$):
$$Z_{\mathrm{PO}}(\beta) = \int_0^\infty dL\,\mu(L)\,Z_{\mathrm{Sch}}^{\mathrm{t}}(\beta, L), \qquad \rho_{\mathrm{PO}}(p) = \frac{1}{\pi}\int_0^\infty dL\,\mu(L)\,\cos(pL). \tag{3.2}$$
For **any** linear averaging or coarse-graining operation $\langle \cdot \rangle$, changing variables to $x_i = L_i^2 \ge 0$ and $s_i = 1/\beta_i$ ($\operatorname{Re} s_i > 0$) yields a two-dimensional Laplace transform:
$$\pi\sqrt{\beta_1\beta_2}\,\langle Z_{\mathrm{PO}}(\beta_1) Z_{\mathrm{PO}}(\beta_2) \rangle^{\mathrm{c}} = \int_0^\infty dx_1 \int_0^\infty dx_2\,\frac{\langle \mu(\sqrt{x_1})\mu(\sqrt{x_2})\rangle^{\mathrm{c}}}{4\sqrt{x_1 x_2}}\, e^{-s_1 x_1 - s_2 x_2}. \tag{3.3}$$

**Theorem 1 (Unique Target Length Kernel, Energy Correlator, and Tadpole Obstruction).**
1. *(2D Laplace Uniqueness)* By Lerch's uniqueness theorem for the multivariate Laplace transform, an $\mathcal{O}(e^{-2S_0})$ periodic-orbit correlation reproduces $Z_{1,2}^{\mathrm{JT}}(\beta_1, \beta_2)$ on any open subset of $\{\operatorname{Re}\beta_1 > 0, \operatorname{Re}\beta_2 > 0\}$ **if and only if** the connected length-pair correlation kernel at order $e^{-2S_0}$ equals
   $$\langle \mu(L_1)\mu(L_2)\rangle_{1,2}^{\mathrm{JT, c}} = e^{-2S_0}\,L_1 L_2\left[\frac{1}{3}(L_1^2 + L_2^2)^2 + \frac{4\pi^2}{3}(L_1^2 + L_2^2) + \pi^4\right] > 0 \qquad (\text{a.e. } L_1, L_2 > 0). \tag{3.4}$$
   In particular, the target kernel is strictly positive for all $L_1, L_2 > 0$, grows polynomially as $L_1^5 L_2$ even when $L_1 \gg L_2$ (zero localization to the diagonal $L_1 = L_2$), and approaches $e^{-2S_0}\pi^4 L_1 L_2$ as $L_1, L_2 \to 0^+$.
2. *(Exact Energy-Space Correlator)* Taking the double discontinuity of $R_{1,2}(E_1, E_2) = W_{1,2}(\sqrt{-E_1}, \sqrt{-E_2})/(4\sqrt{-E_1}\sqrt{-E_2})$ across $E_1, E_2 > 0$ yields the exact genus-one spectral density correlator (verified symbolically in `verify_all.py`):
   $$\rho_{1,2}^{\mathrm{JT}}(E_1, E_2) = \frac{\pi^2}{16 E_1^{3/2} E_2^{3/2}} - \frac{1}{8}\!\left(\frac{1}{E_1^{3/2} E_2^{5/2}} + \frac{1}{E_1^{5/2} E_2^{3/2}}\right) + \frac{5}{32\pi^2}\!\left(\frac{1}{E_1^{3/2} E_2^{7/2}} + \frac{1}{E_1^{7/2} E_2^{3/2}}\right) + \frac{3}{32\pi^2 E_1^{5/2} E_2^{5/2}}, \tag{3.5}$$
   whose Hadamard-regularized double Laplace transform ($\int_0^\infty dE\,e^{-\beta E}\,\mathrm{Pf}(E^{-j-3/2}) = \Gamma(-j-\frac{1}{2})\beta^{j+1/2}$) reproduces $Z_{1,2}^{\mathrm{JT}}(\beta_1, \beta_2)$ identically. Crucially, $\rho_{1,2}^{\mathrm{JT}}(E_1, E_2)$ is **smooth and regular along the diagonal $E_1 = E_2 > 0$** (no $(E_1 - E_2)^{-2}$ pole and no rapid oscillations at the level-spacing scale $e^{-S_0}$), and is a finite sum of separated edge singularities supported at $E_1 = 0$ and $E_2 = 0$.
3. *(Tadpole $Z_{1,1} = 0$ Obstruction)* Under any single-system smoothing or coarse graining satisfying $\langle Z_{\mathrm{PO}}(\beta)\rangle = 0$ (`arXiv:2410.02270` Eq. (4.6), and automatically for $\langle \chi_\gamma^m \rangle = 0$ in the unitary class), the one-point partition function receives **zero** $e^{-S_0}$ genus-one correction: $Z_{1,1}^{\mathrm{PO}}(\beta) \equiv 0$, in direct contradiction to $Z_{1,1}^{\mathrm{JT}}(\beta) = \frac{\beta^{3/2}}{12\sqrt{\pi}} + \frac{\pi^{3/2}\beta^{1/2}}{12} \neq 0$. Nor can the $1/f$ Weyl corrections replicate $Z_{1,1}^{\mathrm{JT}}(\beta)$: from Eq. (1.7),
   $$\delta_{1/f} Z_{\mathrm{Weyl}}(\beta) = -\frac{8 e^{S_0}}{f}\int_0^\infty dE\,E\,\rho_0(E)\,e^{-\beta E} = \frac{8 e^{S_0}}{f}\partial_\beta Z_{0,1}^{\mathrm{JT}}(\beta) = -\frac{2 e^{S_0}}{\sqrt{\pi}\,f}\,e^{\pi^2/\beta}\left(\frac{\pi^2}{\beta^{7/2}} + \frac{3}{2\beta^{5/2}}\right), \tag{3.6}$$
   which retains the essential singularity $e^{\pi^2/\beta}$ as $\beta \to 0^+$ (absent in $Z_{1,1}^{\mathrm{JT}}$) and is deterministic (cancelling out of connected two-point functions). Because $W_{1,1}$ enters Eynard–Orantin recursion directly into $W_{1,2}$ (Section 1.2), the Selberg trace formula on an individual manifold does not obey the Hermitian matrix-model loop equations beyond universal nearby-level correlations. $\square$

---

## 4. Theorem 2: Exact Breakdown of Periodic-Orbit Encounter Theory in Dimension $f$ and $f \to \infty$

On $\mathcal{K} = \mathbb{H}^f/\Gamma$ of constant sectional curvature $-1$, the geodesic flow on the $(2f-1)$-dimensional unit tangent bundle $S\mathcal{K}$ is uniformly hyperbolic (Anosov) with all $f-1$ positive geometric Lyapunov exponents equal to $\lambda_{\mathrm{geom}} = 1$, and Liouville volume
$$\Omega_{\mathrm{geom}} \equiv \operatorname{Vol}(S\mathcal{K}) = \operatorname{Vol}(S^{f-1})\,\mathcal{V}_f = \frac{2\pi^{f/2}}{\Gamma(f/2)}\,\mathcal{V}_f. \tag{4.1}$$
In the unitary symmetry class ($\kappa = 1$), the genus-one ($L - V = 2$, order $\Omega_{\mathrm{geom}}^{-2}$) periodic-orbit encounter structures consist exclusively of two parallel topologies (`arXiv:nlin/0503052` Sec. III.A & VIII.B; `arXiv:nlin/0409012`):
- **Two parallel 2-encounters $(2)^2$:** $V = 2$, $L = 4$, $N(2^2) = 1$, with two independent $(f-1)$-dimensional transverse offset pairs $(\mathbf{s}_1, \mathbf{u}_1), (\mathbf{s}_2, \mathbf{u}_2) \in [-c, c]^{2(f-1)}$, individual encounter durations $l_{\mathrm{enc}}^{(r)} = \min_{k}\ln(c/|s_{rk}|) + \min_{k}\ln(c/|u_{rk}|)$, geometric length difference $\delta l = \sum_{r=1}^2 \mathbf{s}_r \cdot \mathbf{u}_r$, and ergodic weight
  $$w_{\bar{L}}^{(2)^2}(\mathbf{s}, \mathbf{u}) = \frac{\bar{L}\big(\bar{L} - 2 l_{\mathrm{enc}}^{(1)} - 2 l_{\mathrm{enc}}^{(2)}\big)^3}{24\,\Omega_{\mathrm{geom}}^2\, l_{\mathrm{enc}}^{(1)}\, l_{\mathrm{enc}}^{(2)}}\,\Theta\!\big(\bar{L} - 2 l_{\mathrm{enc}}^{(1)} - 2 l_{\mathrm{enc}}^{(2)}\big). \tag{4.2}$$
- **One parallel 3-encounter $(3)^1$:** $V = 1$, $L = 3$, $N(3^1) = 1$, with encounter duration $l_{\mathrm{enc}}^{(3)} = \min_{r,k}\ln(c/|s_{rk}|) + \min_{r,k}\ln(c/|u_{rk}|)$ and ergodic weight
  $$w_{\bar{L}}^{(3)^1}(\mathbf{s}, \mathbf{u}) = \frac{\bar{L}\big(\bar{L} - 3 l_{\mathrm{enc}}^{(3)}\big)^2}{6\,\Omega_{\mathrm{geom}}^2\, l_{\mathrm{enc}}^{(3)}}\,\Theta\!\big(\bar{L} - 3 l_{\mathrm{enc}}^{(3)}\big). \tag{4.3}$$

**Theorem 2 (Three-Fold Failure of Geometric Encounter Theory at Genus One).**
1. *(Exact GUE Cancellation under Semiclassical Smoothing $\langle\cdot\rangle_{\mathrm{sc}}$)* At fixed energy $E = p^2/4 > 0$ in the semiclassical regime $p c^2 \gg 1$, integrating (4.2)–(4.3) against the rapidly oscillating phase $e^{i p \delta l} = \prod_{r=1}^2 \prod_{k=1}^{f-1} e^{i p s_{rk} u_{rk}}$ eliminates all terms containing uncancelled $1/l_{\mathrm{enc}}$ factors (by stationary phase / Riemann–Lebesgue), leaving only the $l_{\mathrm{enc}}$-independent multinomial terms:
   $$h(2^2) = \frac{(-1)^2 \cdot 2^2}{4 \cdot 1!} = +1, \qquad h(3^1) = \frac{(-1)^1 \cdot 3^1}{3 \cdot 1!} = -1 \quad \Longrightarrow \quad K_E^{(2)^2}(t) + K_E^{(3)^1}(t) = (+1 - 1)\frac{t^3}{(2\pi)^3 \bar\rho_E(E)^2} = 0. \tag{4.4}$$
   This holds in **every** dimension $f \ge 2$, yielding $Z_{1,2}^{\mathrm{PO, enc}}(\beta_1, \beta_2) \equiv 0$.
2. *(Exact Non-Cancellation, Cutoff Dependence, and $(\beta_1+\beta_2)$ Poles under `2410.02270` Length Coarse Graining $\langle\cdot\rangle_{\mathrm{cg}}$)* If instead one substitutes (4.2)–(4.3) directly into the finite-resolution coarse-graining integral (3.3) at real inverse temperatures $\beta_1, \beta_2 > 0$, the Gaussian trumpet product $\exp(-L_1^2/\beta_1 - L_2^2/\beta_2)$ is strictly positive and non-oscillatory. Setting $|s_{rk}| = c e^{-a_{rk}}$, $|u_{rk}| = c e^{-b_{rk}}$ with $a_{rk}, b_{rk} \stackrel{\mathrm{i.i.d.}}{\sim} \mathrm{Exp}(1)$ gives $A_2 = \min_{1\le k\le f-1} a_k \sim \mathrm{Exp}(f-1)$, so $l_{\mathrm{enc}}^{(2)} = A_2 + B_2 \sim \mathrm{Gamma}(2, f-1)$ and $l_{\mathrm{enc}}^{(3)} \sim \mathrm{Gamma}(2, 2(f-1))$. Evaluating $\mathbb{E}[1/\mathrm{Gamma}(2, \alpha)] = \int_0^\infty \alpha^2 s e^{-\alpha s} \frac{ds}{s} = \alpha$ yields exact closed-form $f$-dimensional integrals for every $f \ge 2$:
   $$\int_{[-c,c]^{2(f-1)}} \frac{d^{f-1}\mathbf{s}\,d^{f-1}\mathbf{u}}{l_{\mathrm{enc}}^{(2)}(\mathbf{s},\mathbf{u})} = (f-1)(2c)^{2(f-1)}, \qquad \int_{[-c,c]^{4(f-1)}} \frac{d^{2(f-1)}\mathbf{s}\,d^{2(f-1)}\mathbf{u}}{l_{\mathrm{enc}}^{(3)}(\mathbf{s},\mathbf{u})} = 2(f-1)(2c)^{4(f-1)}. \tag{4.5}$$
   Therefore, at large $\bar{L}$, the leading real-$\beta$ encounter weights are **both strictly positive** (no cancellation) and depend explicitly on the arbitrary linearization scale $c$:
   $$W_{(2)^2}^{\mathrm{geom, lead}}(\bar{L}) = \frac{(f-1)^2 (2c)^{4(f-1)}}{24\,\Omega_{\mathrm{geom}}^2}\,\bar{L}^4, \qquad W_{(3)^1}^{\mathrm{geom, lead}}(\bar{L}) = \frac{(f-1)(2c)^{4(f-1)}}{3\,\Omega_{\mathrm{geom}}^2}\,\bar{L}^3. \tag{4.6}$$
   Moreover, because encounter pairs satisfy $|\delta l| \le 2(f-1)c^2$, integrating any diagonal-localized kernel $\bar{L}^\alpha F(L_1 - L_2)$ against $Z_{\mathrm{Sch}}^{\mathrm{t}}(\beta_1, L_1) Z_{\mathrm{Sch}}^{\mathrm{t}}(\beta_2, L_2)$ gives
   $$\int_0^\infty \frac{\bar{L}^\alpha\,d\bar{L}}{\pi\sqrt{\beta_1\beta_2}}\, e^{-\bar{L}^2(\beta_1^{-1} + \beta_2^{-1})} = \frac{\Gamma\!\left(\frac{\alpha+1}{2}\right)}{2\pi\sqrt{\beta_1\beta_2}}\left(\frac{\beta_1\beta_2}{\beta_1 + \beta_2}\right)^{(\alpha+1)/2}, \tag{4.7}$$
   which produces poles $(\beta_1 + \beta_2)^{-5/2}$ ($\alpha = 4$) and $(\beta_1 + \beta_2)^{-2}$ ($\alpha = 3$). In contrast, $Z_{1,2}^{\mathrm{JT}}(\beta_1, \beta_2)$ in (1.11) has **no pole at $\beta_1 + \beta_2 = 0$** (it remains finite at $\beta = 0$, $Z_{1,2}^{\mathrm{JT}}(it, -it) = -\frac{|t|^3}{6\pi} + \frac{\pi^3}{4}|t|$).
3. *(Super-Exponential Classical-vs-Quantum Phase-Space Catastrophe as $f \to \infty$)* Unlike $Z_{0,2}$ (order $e^{0\cdot S_0}$, independent of phase-space volume), genus one is the first topology proportional to $e^{-2S_0}$. Classical ergodic encounter counting weights genus-one encounters by $\Omega_{\mathrm{geom}}^{-2}$ (or, after $(f-1)$ transverse oscillatory integrals $\int ds_k du_k e^{i p s_k u_k} = 2\pi/p$, by $[\rho_f^{\mathrm{TF}}(p)]^{-2}$, where $\rho_f^{\mathrm{TF}}(p) = \frac{\Omega_{\mathrm{geom}}}{(2\pi)^f} p^{f-1}$). Yet the Schwarzian regime $p = \mathcal{O}(1)$ with $f \to \infty$ lies **deep inside the quantum curvature regime** ($p \ll \rho_f = (f-1)/2$), where the exact Plancherel density $\mathcal{V}_f \Phi_f(p)$ differs super-exponentially from both classical Thomas–Fermi densities:
   $$\frac{\mathcal{V}_f \Phi_f(p)}{\rho_f^{\mathrm{TF}}(p)} = \prod_{k=1}^{(f-3)/2}\!\left(1 + \frac{k^2}{p^2}\right) \sim \left(\frac{f}{2 e p}\right)^{f-3} \xrightarrow{f\to\infty} +\infty \qquad (f \text{ odd, fixed } p > 0), \tag{4.8}$$
   $$\frac{\rho_f^{\mathrm{TF},\,-\Delta}(\sqrt{p^2+\rho_f^2})}{\mathcal{V}_f \Phi_f(p)} = \frac{(p^2 + \rho_f^2)^{(f-3)/2}}{\prod_{k=1}^{(f-3)/2}(p^2 + k^2)} \sim \frac{e^{f-3}}{\pi f} \xrightarrow{f\to\infty} +\infty, \tag{4.9}$$
   and the geometric-to-JT volume ratio vanishes super-exponentially:
   $$\frac{\operatorname{Vol}(S\mathcal{K})}{e^{S_0}} = \frac{\operatorname{Vol}(S^{f-1})}{4\,\mathcal{N}_f} \sim \left(\frac{4\pi e}{f}\right)^f \xrightarrow{f\to\infty} 0. \tag{4.10}$$
   At $f = 101$ and $p = 1$, $\Phi_{101}(1)/\Phi_{101}^{\mathrm{TF}}(1) = 1.333 \times 10^{126}$, $\Phi_{101}^{\mathrm{TF}}(\sqrt{1+\rho_{101}^2})/\Phi_{101}(1) = 1.207 \times 10^{42}$, and $\operatorname{Vol}(S\mathcal{K})/e^{S_0} = 4.443 \times 10^{-47}$. Thus classical encounter theory cannot even supply the correct $e^{-2S_0}$ normalization in the $f \to \infty$ Schwarzian limit. $\square$

---

## 5. Theorem 3: Exact Non-Perturbative Riemann–Siegel / Selberg-Zeta Action-Correlation Kernel and Crossover at $t_{\mathrm{cross}} = \beta^{1/4} e^{S_0/2}$

Unlike perturbative classical encounters, non-perturbative periodic-orbit resummation via the Riemann–Siegel lookalike / functional equation of the Selberg zeta function (`arXiv:0906.1960`) automatically incorporates the **exact quantum** Plancherel density $\bar\rho_p(p) = \mathcal{V}_f \Phi_f(p) \to e^{S_0}\frac{p}{8\pi^2}\sinh(\pi p)$, because the Selberg functional equation phase is $\bar{N}_f(p) = \mathcal{V}_f \int_0^p \Phi_f(p')\,dp'$. Under local momentum-window averaging ($\bar\rho_p(p)^{-1} \ll \Delta p \ll p$) in the unitary symmetry class ($\kappa = 1$), this yields the universal GUE microcanonical form factor:
$$K_p(\bar{L}) \equiv \int_{-\infty}^\infty dq\,e^{-iq\bar{L}}\,\langle \rho_{\mathrm{PO}}(p + q/2)\rho_{\mathrm{PO}}(p - q/2)\rangle_{\Delta p}^{\mathrm{c}} = \min\!\left(\frac{\bar{L}}{2\pi},\, \bar\rho_p(p)\right) \qquad (\bar{L} > 0). \tag{5.1}$$
Inverting the cosine relation $K_p(\bar{L}) = \frac{1}{\pi}\int_{-\infty}^\infty d(\delta L)\,\langle \mu(\bar{L}+\frac{\delta L}{2})\mu(\bar{L}-\frac{\delta L}{2})\rangle_{\mathrm{RS}}^{\mathrm{c}}\cos(p\,\delta L)$ gives the exact non-perturbative periodic-orbit length-pair correlation kernel:
$$\langle \mu(\bar{L}+\tfrac{\delta L}{2})\mu(\bar{L}-\tfrac{\delta L}{2})\rangle_{\mathrm{RS}}^{\mathrm{c}} = \bar{L}\,\delta(\delta L) + F_{\mathrm{RS}}(\bar{L}, \delta L), \tag{5.2}$$
where the off-diagonal correlation kernel is
$$F_{\mathrm{RS}}(\bar{L}, \delta L) = -2\int_0^{p_*(\bar{L})} dp\,\left(\frac{\bar{L}}{2\pi} - \bar\rho_p(p)\right)\cos(p\,\delta L), \qquad \bar\rho_p\big(p_*(\bar{L})\big) = \frac{\bar{L}}{2\pi}. \tag{5.3}$$
The contact term $\bar{L}\,\delta(\delta L)$ reproduces the exact double trumpet $Z_{0,2}^{\mathrm{JT}}(\beta_1, \beta_2)$ for all $(\beta_1, \beta_2)$. Substituting $F_{\mathrm{RS}}(\bar{L}, \delta L)$ into the finite-resolution coarse-graining integral (3.3) gives the exact off-diagonal periodic-orbit contribution:
$$\Delta Z^{\mathrm{RS}}(\beta_1, \beta_2) = \int_0^\infty dL_1 \int_0^\infty dL_2\,F_{\mathrm{RS}}\!\left(\frac{L_1 + L_2}{2},\, L_1 - L_2\right) Z_{\mathrm{Sch}}^{\mathrm{t}}(\beta_1, L_1)\,Z_{\mathrm{Sch}}^{\mathrm{t}}(\beta_2, L_2). \tag{5.4}$$

**Theorem 3 (Exact Finite-$(\beta_1, \beta_2)$ Failure, Exact Crossover Scaling Function $\Psi_{\mathrm{RS}}(u)$, and Bulk Sine-Kernel Divergence).**
1. *(Finite $(\beta_1, \beta_2)$ Failure: Wrong Power $e^{-S_0/2}$, Wrong Sign, Wrong Temperature Degree)* For any fixed real $\beta_1, \beta_2 > 0$ as $S_0 \to \infty$, the trumpets localize $L_1, L_2 = \mathcal{O}(\sqrt{\beta_i})$, so $p_*(\bar{L}) = 2\sqrt{\bar{L}}\,e^{-S_0/2} + \mathcal{O}(e^{-3S_0/2}) \ll 1$ and $\cos(p\,\delta L) = 1 + \mathcal{O}(e^{-S_0})$. Hence
   $$F_{\mathrm{RS}}(\bar{L}, \delta L) = -\frac{4}{3\pi}\,e^{-S_0/2}\,\bar{L}^{3/2} + \mathcal{O}(e^{-3S_0/2}), \tag{5.5}$$
   yielding an asymptotic series in **half-integer** powers $e^{-(k+1/2)S_0}$ with **no $e^{-2S_0}$ term at all**:
   $$\Delta Z^{\mathrm{RS}}(\beta_1, \beta_2) = -e^{-S_0/2}\,\mathcal{I}_{\mathrm{pos}}(\beta_1, \beta_2) + \mathcal{O}(e^{-3S_0/2}), \tag{5.6}$$
   where $\mathcal{I}_{\mathrm{pos}}(\beta_1, \beta_2) = \frac{4}{3\pi^2\sqrt{\beta_1\beta_2}}\int_0^\infty dL_1\int_0^\infty dL_2\left(\frac{L_1+L_2}{2}\right)^{3/2} e^{-L_1^2/\beta_1 - L_2^2/\beta_2} > 0$ is homogeneous of degree $3/4$. On the diagonal $\beta_1 = \beta_2 = \beta > 0$:
   $$\mathcal{I}_{\mathrm{pos}}(\beta, \beta) = c_{\mathrm{RS}}^{\mathrm{pos}}\,\beta^{3/4}, \qquad c_{\mathrm{RS}}^{\mathrm{pos}} = \frac{2\,\Gamma(7/4)}{3\pi^2}\int_0^{\pi/2}\!\left(\frac{\cos\theta + \sin\theta}{2}\right)^{3/2} d\theta \approx 0.0497123031. \tag{5.7}$$
   Compared to $+e^{-2S_0} Z_{1,2}^{\mathrm{JT}}(\beta, \beta) = +e^{-2S_0}\big(\frac{\beta^3}{2\pi} + \frac{2\pi\beta^2}{3} + \frac{\pi^3\beta}{4}\big)$, Eq. (5.6) has the opposite sign, a non-genus scaling $e^{-S_0/2}$ (larger by $e^{+3S_0/2}$), and fractional temperature scaling $\beta^{3/4}$.
2. *(Exact Complex-Time Crossover at $t_{\mathrm{cross}} = \beta^{1/4} e^{S_0/2}$ and Missing $\mathcal{O}(e^{-2S_0} t)$ Term)* Along $\beta_1 = \beta + it$, $\beta_2 = \beta - it$, changing variables to $(\bar{L}, \delta L)$ gives the exact exponent identity
   $$-\frac{L_1^2}{\beta + it} - \frac{L_2^2}{\beta - it} = -\frac{2\beta}{\beta^2+t^2}\bar{L}^2 - \frac{\beta}{2(\beta^2+t^2)}\delta L^2 + i\frac{2t\bar{L}}{\beta^2+t^2}\delta L.$$
   Evaluating the unrestricted Gaussian $\delta L \in (-\infty, \infty)$ integral (which becomes asymptotically exact for $t \gg \beta$) produces the exact identity
   $$-\frac{2\beta\bar{L}^2}{\beta^2+t^2} - \frac{\beta^2+t^2}{2\beta}\left(\frac{2t\bar{L}}{\beta^2+t^2} \mp p\right)^2 = -\frac{2}{\beta}\left(\bar{L} \mp \frac{t p}{2}\right)^2 - \frac{\beta p^2}{2}, \tag{5.8}$$
   and integrating $\bar{L} \in [2\pi\bar\rho_p(p), \infty)$ in closed form yields a sharp crossover at $t_{\mathrm{cross}}(\beta, S_0) = \beta^{1/4} e^{S_0/2}$. Setting $u \equiv t / (\beta^{1/4} e^{S_0/2})$ fixed as $S_0 \to \infty$ gives
   $$\Delta Z_{\mathrm{RS}}^{(\mathrm{unr})}(\beta + it, \beta - it) = -e^{-S_0/2}\,\beta^{3/4}\,\Psi_{\mathrm{RS}}(u)\,\big[1 + \mathcal{O}(e^{-S_0})\big], \tag{5.9}$$
   with the exact parameter-free scaling function
   $$\Psi_{\mathrm{RS}}(u) = \frac{2^{1/4}}{2\pi^{3/2}}\int_0^\infty dx \sum_{\sigma = \pm 1}\left[\frac{1}{2}e^{-(x^2 - \sigma 2^{1/4} u x)^2} - \frac{\sqrt{\pi}}{2}\big(x^2 - \sigma 2^{1/4} u x\big)\operatorname{erfc}\!\big(x^2 - \sigma 2^{1/4} u x\big)\right]. \tag{5.10}$$
   Its two exact asymptotic limits are:
   - **$u \to 0^+$ ($t \ll \beta^{1/4} e^{S_0/2}$):** $\Psi_{\mathrm{RS}}(0) = c_{\mathrm{RS}}^{\mathrm{unr}} = \frac{2^{1/4}\Gamma(1/4)}{12\pi^{3/2}} \approx 0.0645256694$, reproducing the $-e^{-S_0/2}\beta^{3/4}$ failure;
   - **$u \to +\infty$ ($t \gg \beta^{1/4} e^{S_0/2}$, connecting smoothly to $\tau$-scaling $t = \tau e^{S_0}$):**
     $$\Psi_{\mathrm{RS}}(u) = \frac{u^3}{6\pi} + 0\cdot u + \frac{1}{4\pi u} + \mathcal{O}(u^{-3}). \tag{5.11}$$
     Substituting $u = t/(\beta^{1/4} e^{S_0/2})$ into (5.9) gives $-e^{-2S_0}\frac{t^3}{6\pi} - \frac{\beta}{4\pi t} + \cdots$: the leading term reproduces the exact universal $\tau$-scaled genus-one term $-\frac{e^{-2S_0} t^3}{6\pi}$ (and for $t = \tau e^{S_0}$ Eq. (5.8) reproduces the full $\tau$-scaled JT SFF of `arXiv:2210.11565` Eq. (2.10)), while the $\mathcal{O}(e^{-2S_0} t)$ coefficient is **identically zero** — completely missing $+\left(\frac{5\beta^2}{12\pi} + \frac{2\pi\beta}{3} + \frac{\pi^3}{4}\right) e^{-2S_0} t$ in (1.14)!
3. *(Logarithmic Divergence of the Bulk Sine Kernel on $E_1, E_2 \ge 0$)* If instead one integrates the universal GUE bulk sine kernel $\bar\rho_E(\bar{E})\delta(\omega) - \frac{\sin^2(\pi\bar\rho_E(\bar{E})\omega)}{\pi^2\omega^2}$ directly over $E_1, E_2 \ge 0$ ($|\omega| \le 2\bar{E}$) at real $\beta_1 = \beta_2 = \beta > 0$:
   $$Z_{\mathrm{sine, cut}}(\beta, \beta) = \int_0^\infty d\bar{E}\,e^{-2\beta\bar{E}}\,\frac{2\bar\rho_E(\bar{E})}{\pi}\int_{2\pi\bar\rho_E(\bar{E})\bar{E}}^\infty \frac{\sin^2 x}{x^2}\,dx = \frac{S_0}{3\pi^2} + \mathcal{O}(1) \xrightarrow{S_0\to\infty} +\infty, \tag{5.12}$$
   because the bulk sine kernel lacks the $\frac{E_1+E_2}{2\sqrt{E_1 E_2}}$ square-root edge factor of $R_{0,2}(E_1, E_2)$, causing a logarithmic UV/IR edge divergence down to $\bar{E} \sim e^{-2S_0/3}$ even at genus zero. (Meanwhile, for $\operatorname{Re}(\beta_1 - \beta_2) \neq 0$, extending $\omega \in (-\infty,\infty)$ diverges exponentially.) $\square$

---

## 6. Theorems 4 & 5: Airy-Edge, Finite-$f$ Matrix Model, Short-Orbit/Systole, Holonomy, and Flux-Averaging Obstructions

**Theorem 4 (Insufficiency of the Airy Soft Edge and $1/f$ Matrix-Model Deviations).**
1. *(Airy Edge vs. JT Gravity)* Even if one bypasses bulk periodic-orbit theory and postulates an exact RMT Airy soft-edge kernel near $E = 0$ (which is not derivable from semiclassical encounters because $S = p L \sim 1$ at $E \sim e^{-2S_0/3}$ and is generally disrupted on a fixed manifold $\mathcal{K}$ by topology-dependent small eigenvalues $\lambda_n \in (0, \rho_f^2)$), it yields only $Z_{1,2}^{\mathrm{Airy}}(\beta_1, \beta_2) = \frac{\sqrt{\beta_1\beta_2}}{6\pi}(\beta_1^2 + \beta_1\beta_2 + \beta_2^2)$. Its ratio to the exact JT result is
   $$\frac{Z_{1,2}^{\mathrm{Airy}}(\beta_1, \beta_2)}{Z_{1,2}^{\mathrm{JT}}(\beta_1, \beta_2)} = \frac{2\big(\beta_1^2 + \beta_1\beta_2 + \beta_2^2\big)}{2\big(\beta_1^2 + \beta_1\beta_2 + \beta_2^2\big) + 4\pi^2(\beta_1 + \beta_2) + 3\pi^4}, \tag{6.1}$$
   which vanishes as $\mathcal{O}(\beta^2)$ for $\beta_1, \beta_2 \to 0^+$, equals only $0.01591$ ($98.4\%$ error) at $\beta_1 = \beta_2 = 1$, and misses the JT SFF zero-crossing by a factor of $7.93$ at $\beta = 1$ ($t_*^{\mathrm{Airy}}(1) = 1.732051$ vs. $t_*^{\mathrm{JT}}(1) = 13.732882$). This reflects the fact from Eq. (1.13) that $Z_{1,2}^{\mathrm{Airy}}$ sees only $c_1$, whereas $Z_{1,2}^{\mathrm{JT}}$ depends explicitly on the higher spectral-curve Taylor coefficients $c_3 = -\frac{\pi^2}{3}$ and $c_5 = \frac{\pi^4}{15}$.
2. *(Finite-$f$ Matrix-Model Topological Recursion)* Even in a hypothetical double-scaled Hermitian matrix ensemble with the finite-$f$ Plancherel spectral curve $y_f(z)$, substituting $c_1^{(f)} = \frac{1}{2}$, $c_3^{(f)} = -\frac{\pi^2}{3} + \frac{4}{f} + \mathcal{O}(f^{-2})$, and $c_5^{(f)} = \frac{\pi^4}{15} - \frac{8\pi^2}{3f} + \mathcal{O}(f^{-2})$ (valid for both odd and even $f$) into Eq. (1.13) gives:
   $$Z_{1,2}^{\mathrm{TR}, (f)}(\beta_1, \beta_2) = Z_{1,2}^{\mathrm{JT}}(\beta_1, \beta_2) - \frac{\sqrt{\beta_1\beta_2}}{f}\left[\frac{4}{\pi}(\beta_1 + \beta_2) + \frac{14\pi}{3}\right] + \mathcal{O}(f^{-2}). \tag{6.2}$$
   (Note that at $f = 3$, $y_3(z) = z/2$ gives $Z_{1,2}^{\mathrm{TR}, (3)} = Z_{1,2}^{\mathrm{Airy}}$, while at $f = 2$, $c_3^{(2)} = +\frac{2\pi^2}{3}$ gives $A_1^{(2)} = -\frac{2\pi}{3} < 0$, opposite in sign to JT's $+\frac{\pi}{3}$.) $\square$

**Theorem 5 (Exact Manifold-Specific High-Temperature, Holonomy, and Flux-Averaging Obstructions).**
1. *(Systole Upper Bound at High Temperature)* On any fixed compact hyperbolic manifold $\mathcal{K}$ with systole $l_0 > 0$, the exact periodic-orbit sum obeys $|Z_{\mathrm{PO}}(\beta)| \le C(\mathcal{K})\beta^{-1/2} e^{-l_0^2/\beta}$ as $\beta \to 0^+$. Hence for any single-system average respecting the systole gap,
   $$\big|\langle Z_{\mathrm{PO}}(\beta_1) Z_{\mathrm{PO}}(\beta_2) \rangle^{\mathrm{c}}\big| \le \frac{C'(\mathcal{K})}{\sqrt{\beta_1\beta_2}}\, e^{-l_0^2(\beta_1^{-1} + \beta_2^{-1})} \qquad (\beta_1, \beta_2 \to 0^+), \tag{6.3}$$
   vanishing exponentially, in stark contradiction to JT gravity's algebraic high-temperature behavior $e^{-2S_0} Z_{1,2}^{\mathrm{JT}}(\beta_1, \beta_2) \sim e^{-2S_0}\frac{\pi^3}{4}\sqrt{\beta_1\beta_2}$. Moreover, distinct compact hyperbolic manifolds of identical volume $\mathcal{V}_f$ (and identical $Z_{0,1}$) have completely different short-geodesic length spectra, proving non-universality at finite $\beta_1, \beta_2 = \mathcal{O}(1)$.
2. *(Exact $\mathrm{SO}(f-1)$ Holonomy Stability-Factor Deviation and Purely Hyperbolic Blowup)* Even if one ignores the systole cutoff, the exact Selberg stability factor $S_f(1, l) = e^{(f-1)l/2}|\det(I_{f-1} - e^{-l}R_\gamma)|$ deviates from $e^{(f-1)l/2}$ at all finite $l = \mathcal{O}(1)$:
   - For purely hyperbolic geodesics ($R_\gamma = I_{f-1}$, as written in `arXiv:2410.02270`), $\frac{\bar\eta(l) l}{S_f(1, l)^2} = \frac{1 - e^{-2(f-1)l}}{(1 - e^{-l})^{2(f-1)}}$ diverges exponentially in $f$ for every fixed $l = \mathcal{O}(1)$ (requiring $l \gg \ln(2f)$).
   - For generic loxodromic geodesics with Haar-equidistributed holonomies $R_\gamma \in \mathrm{SO}(f-1)$, the Cauchy–Littlewood identity stabilizes at $f - 1 \ge 3$ and gives the exact formula:
     $$\mathbb{E}_{R \in \mathrm{SO}(f-1)}\!\left[\frac{e^{(f-1)l}}{S_f(1, l)^2}\right] = \mathbb{E}_{R \in \mathrm{SO}(f-1)}\!\left[\frac{1}{|\det(I_{f-1} - e^{-l}R)|^2}\right] = \frac{1}{(1 - e^{-2l})^3} \qquad (\forall\, f \ge 4,\; l > 0), \tag{6.4}$$
     (with $(1 - e^{-l})^{-2}$ at $f=2$ and $\frac{1+e^{-2l}}{(1-e^{-2l})^3}$ at $f=3$), introducing $\mathcal{O}(e^{-2l})$ short-orbit deviations at all finite $\beta_1, \beta_2 = \mathcal{O}(1)$.
3. *(Homology-Sector Explosion under Aharonov–Bohm Flux Averaging)* Averaging $\langle Z_{\mathrm{PO}}(\beta_1) Z_{\mathrm{PO}}(\beta_2) \rangle_{\vec{\varphi}}^{\mathrm{c}}$ uniformly over all $U(1)$ fluxes $\vec{\varphi} \in [0, 2\pi)^{b_1(\mathcal{K})}$ on a single fixed manifold $\mathcal{K}$ imposes $\langle \chi_\gamma^m \chi_{\gamma'}^{m'}\rangle_{\vec{\varphi}} = \delta_{m[\gamma] + m'[\gamma'],\,0 \in H_1(\mathcal{K}, \mathbb{Z})}$, yielding at real $\beta_1, \beta_2 > 0$:
   $$\langle Z_{\mathrm{PO}}(\beta_1) Z_{\mathrm{PO}}(\beta_2)\rangle_{\vec{\varphi}}^{\mathrm{c}} = \sum_{\substack{h \in H_1(\mathcal{K}, \mathbb{Z}) \\ h \neq 0}} \left(\sum_{[\gamma]=h} \frac{l_\gamma Z_{\mathrm{Sch}}^{\mathrm{t}}(\beta_1, l_\gamma)}{S_f(1, l_\gamma)}\right)\!\left(\sum_{[\gamma']=-h} \frac{l_{\gamma'} Z_{\mathrm{Sch}}^{\mathrm{t}}(\beta_2, l_{\gamma'})}{S_f(1, l_{\gamma'})}\right) + (\text{repetitions}). \tag{6.5}$$
   By homology equidistribution, $\bar\eta(l, h)/S_f(1, l) \sim l^{-1 - b_1/2} e^{+\rho_f l - \|h\|^2/(2Dl)}$, so each factor grows as $\int_0^\infty dl\,e^{\rho_f l - l^2/\beta}/\sqrt{\pi\beta} \sim e^{+\rho_f^2 \beta / 4}$, causing (6.5) to explode exponentially as $e^{+\frac{(f-1)^2}{16}(\beta_1 + \beta_2)}$ as $f \to \infty$ (the missing destructive interference between homology sectors that cancels the $\lambda_0 = 0$ mode). $\square$

---

## 7. Quantitative Comparison Across Inverse-Temperature Regimes

All numerical values below are independently verified to machine / 30-digit precision in `verify_all.py` (results recorded verbatim in `verification_output.txt`).

### 7.1 Real Euclidean Inverse Temperatures $(\beta_1, \beta_2 > 0)$

| $(\beta_1, \beta_2)$ | $Z_{1,2}^{\mathrm{JT}}(\beta_1, \beta_2)$ | $Z_{1,2}^{\mathrm{Airy}}(\beta_1, \beta_2)$ | Ratio $Z_{1,2}^{\mathrm{Airy}} / Z_{1,2}^{\mathrm{JT}}$ | $Z_{1,2}^{\mathrm{PO, enc}}$ | $e^{2S_0}\Delta Z_{\mathrm{RS}}$ (finite $S_0 \gg 1$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $(0.1, 0.1)$ | $+0.79626$ | $+0.00016$ | $0.00020$ | $0$ | $-0.00884\, e^{+3S_0/2}$ |
| $(0.5, 1.5)$ | $+8.67617$ | $+0.14932$ | $0.01721$ | $0$ | $-\mathcal{O}(e^{+3S_0/2}) < 0$ |
| $(1.0, 1.0)$ | $+10.00512$ | $+0.15915$ | $0.01591$ | $0$ | $-0.04971\, e^{+3S_0/2}$ |
| $(2.0, 5.0)$ | $+54.23612$ | $+6.54280$ | $0.12064$ | $0$ | $-\mathcal{O}(e^{+3S_0/2}) < 0$ |
| $(10.0, 10.0)$ | $+446.11015$ | $+159.15494$ | $0.35676$ | $0$ | $-0.27955\, e^{+3S_0/2}$ |
| $(50.0, 50.0)$ | $+25517.93410$ | $+19894.36789$ | $0.77962$ | $0$ | $-0.93474\, e^{+3S_0/2}$ |

### 7.2 Complex SFF Slice $\beta_1 = \beta + it$, $\beta_2 = \beta - it$ at $\beta = 1.0$

Exact zero crossings: $t_*^{\mathrm{JT}}(1) = \sqrt{3 + 4\pi^2 + \frac{3}{2}\pi^4} \approx 13.732882$, whereas $t_*^{\mathrm{Airy}}(1) = \sqrt{3} \approx 1.732051$, and the $\tau$-scaled universal periodic-orbit term $-t^3/(6\pi)$ has no positive zero.

| $t$ | $Z_{1,2}^{\mathrm{JT}}(1+it, 1-it)$ | $Z_{1,2}^{\mathrm{Airy}}(1+it, 1-it)$ | $-t^3/(6\pi)$ (universal RS) | $(-t^3/6\pi) / Z_{1,2}^{\mathrm{JT}}$ |
| ---: | ---: | ---: | ---: | ---: |
| $0.000$ | $+10.00512$ | $+0.15915$ | $0.00000$ | $0.00000$ |
| $1.000$ | $+14.07435$ | $+0.15005$ | $-0.05305$ | $-0.00377$ |
| $5.000$ | $+44.25351$ | $-5.95125$ | $-6.63146$ | $-0.14985$ |
| $10.000$ | $+47.23396$ | $-51.71676$ | $-53.05165$ | $-1.12317$ |
| $13.733$ | $0.00000$ | $-135.57148$ | $-137.39912$ | $\pm\infty$ |
| $15.000$ | $-29.03683$ | $-177.05413$ | $-179.04931$ | $+6.16628$ |
| $30.000$ | $-1132.86976$ | $-1428.41274$ | $-1432.39449$ | $+1.26439$ |
| $100.000$ | $-52053.73827$ | $-53038.38392$ | $-53051.64770$ | $+1.01917$ |

Furthermore, for $\Delta Z_{\mathrm{RS}}^{(\mathrm{unr})}(1+it, 1-it)$ at $S_0 = 20$ ($t_{\mathrm{cross}} = e^{10} \approx 22026.5$), the exact crossover matches $-e^{-S_0/2}\Psi_{\mathrm{RS}}(t e^{-S_0/2})$ to relative error $< 10^{-5}$ across $u \in [0, 20]$, transitioning from $-6.4526\times 10^{-2} e^{-S_0/2}$ at $u = 0$ to $-e^{-2S_0} t^3/(6\pi)$ at $u \gg 1$.

---

## 8. Independent Verification Summary

All symbolic derivations and numerical computations are independently verified in [`verify_all.py`](verify_all.py) (with full log in [`verification_output.txt`](verification_output.txt)):
- **Block 1:** Symbolic + 30-digit `mpmath` quadrature verification of $Z_{0,2}, Z_{1,1}, Z_{1,2}^{\mathrm{JT}}, Z_{1,2}^{\mathrm{Airy}}$ (rel. err. $< 10^{-24}$), general Eynard–Orantin recursion for $y(z) = c_1 z + c_3 z^3 + c_5 z^5$, exact Hadamard double-Laplace check of $\rho_{1,2}^{\mathrm{JT}}(E_1, E_2)$, and SFF large-$t$ series.
- **Block 2:** Exact factor-of-4 normalization check ($e^{S_0} = 4\mathcal{V}_f\mathcal{N}_f$), 30-digit Gamma-vs-product verification of $\Phi_f(p)$ for odd/even $f$ (rel. err. $< 10^{-26}$), and exact $1/f$ asymptotics of $A_1^{(f)}$ and $A_0^{(f)}$ through $f = 1001$.
- **Block 3:** 30-digit verification of the super-exponential classical-vs-quantum phase-space volume catastrophe through $f = 201$.
- **Block 4:** Exact GUE encounter cancellation $+1 - 1 = 0$, Monte Carlo verification ($N = 200{,}000$) of the closed-form $f$-dimensional encounter integrals $(f-1)(2c)^{2(f-1)}$ and $2(f-1)(2c)^{4(f-1)}$ for $f = 2, 3, 4, 5$, and symbolic proof of the $(\beta_1 + \beta_2)$ poles.
- **Block 5:** Independent 2D Gauss–Legendre quadrature verification of $c_{\mathrm{RS}}^{\mathrm{pos}}$ and $c_{\mathrm{RS}}^{\mathrm{unr}}$, verification of the exact crossover function $\Psi_{\mathrm{RS}}(u)$ to $< 10^{-5}$ relative error at $S_0 = 20$ and its large-$u$ subleading coefficient $\frac{1}{4\pi u}$ (with zero $\mathcal{O}(u)$ term), and verification of the $\frac{S_0}{3\pi^2}$ bulk sine-kernel divergence.
- **Block 6:** Exact Weyl-integral verification to $< 10^{-18}$ ($f = 3, 4, 5$) and Monte Carlo verification ($f = 9, 17$) of $\mathbb{E}_{\mathrm{SO}(f-1)}[|\det(I - e^{-l}R)|^{-2}] = (1-e^{-2l})^{-3}$, purely hyperbolic blowup check, high-$T$ systole bound, and homology-sector $e^{\rho_f^2\beta/4}$ check.
- **Block 7:** Complete quantitative comparison tables and zero-crossing assertions.

---

## References (All Opened and Verified)

1. F. Haneder, J. D. Urbina, C. Moreno, T. Weber, and K. Richter, *Beyond the ensemble paradigm in low-dimensional quantum gravity: Schwarzian density, quantum chaos and wormhole contributions*, Phys. Rev. D **111**, 126015 (2025), https://arxiv.org/abs/2410.02270
2. J.-D. Urbina and K. Richter, *Quantum chaos in many-body systems of indistinguishable particles* (2026), https://arxiv.org/abs/2604.12745
3. P. Saad, S. H. Shenker, and D. Stanford, *JT gravity as a matrix integral* (2019), https://arxiv.org/abs/1903.11115
4. P. Saad, D. Stanford, Z. Yang, and S. Yao, *A convergent genus expansion for the plateau*, JHEP **09** (2024) 033, https://arxiv.org/abs/2210.11565
5. S. Müller, S. Heusler, P. Braun, F. Haake, and A. Altland, *Periodic-orbit theory of universality in quantum chaos*, Phys. Rev. E **72**, 046207 (2005), https://arxiv.org/abs/nlin/0503052
6. M. Turek, D. Spehner, S. Müller, and K. Richter, *Semiclassical form factor for spectral and matrix element fluctuations of multidimensional chaotic systems*, Phys. Rev. E **71**, 016210 (2005), https://arxiv.org/abs/nlin/0409012
7. S. Müller, S. Heusler, A. Altland, P. Braun, and F. Haake, *Periodic-orbit theory of universal level correlations in quantum chaos*, New J. Phys. **11**, 103025 (2009), https://arxiv.org/abs/0906.1960
8. J. Tall, T. Weber, J. D. Urbina, and K. Richter, *Chaos in unorientable JT gravity* (2024), https://arxiv.org/abs/2411.08129
9. T. Anegawa, N. Iizuka, K. Okuyama, and K. Sakai, *Late time behavior of $n$-point spectral form factors in Airy and JT gravities* (2023), https://arxiv.org/abs/2303.10314
10. F. Haneder, G. Caspari, J. D. Urbina, and K. Richter, *The relation between classical and quantum Lyapunov exponent and the bound on chaos in classically chaotic quantum systems* (2025), https://arxiv.org/abs/2512.19869
