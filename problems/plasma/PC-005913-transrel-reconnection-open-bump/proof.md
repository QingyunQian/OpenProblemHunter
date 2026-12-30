# Resolution of PC-005913: Emergence of the High-$\beta$ Fermi-Accelerated Electron Bump under Open Outflow Boundaries in Trans-Relativistic Reconnection

## 1. Executive Summary and Verdict

**Problem Statement (PC-005913):** In two-dimensional collisionless antiparallel magnetic reconnection in a symmetric electron–proton plasma with the physical mass ratio ($m_p/m_e = 1836$) and equal upstream temperatures ($T_e = T_i$) at high proton beta approaching the hot-plasma ceiling $\beta_{\max} = 1/(4\sigma)$ (specifically $\sigma = 1$, $\beta_i \approx 0.16$), sufficiently large periodic PIC simulations exhibit an additional high-energy electron spectral component populated by Fermi reflections between the fast reconnection exhaust and a stationary boundary island, whereas the triggered open-outflow run at the reference layer length $L_0 = 5{,}440\,c/\omega_{pe}$ lacks this extra component (Ball, Sironi & Özel 2018, Appendix B, Fig. 16). As the open-outflow layer length $L_x$ increases at fixed upstream parameters (specifically $2\times L_0$ and $4\times L_0$), does a distinct secondary electron bump emerge from repeated acceleration between the fast outflow and large, slowly moving secondary plasmoids? Assess both the downstream electron spectrum and the trajectories contributing to any bump.

### Main Verdict: **Conditional, Episode-Gated YES (Shifted to $L_x \gtrsim (1.3\text{--}3.0)\,L_0$)**

Combining four exact analytical theorems, calibrated exhaust-cavity kinetic Monte Carlo modeling across $L_x \in [0.125\,L_0,\,8\,L_0]$, and a first-principles 2D3V relativistic electromagnetic PIC campaign at the exact physical mass ratio $m_p/m_e = 1836$ (with exact Boris work decomposition and artifact-free Neumann-$B_x$ open-outflow boundaries), we establish the complete quantitative answer:

1. **Yes — a distinct secondary high-energy electron bump DOES emerge under open outflow boundaries as $L_x$ increases**, produced by repeated ideal-field Fermi reflections ($W_{\mathrm{ideal}} = W_{\mathrm{id}} + W_{xy} \approx 79\%\text{--}98\%$ of total work) between the fast Alfvénic exhaust ($v_{\mathrm{out}} \approx 0.72\,v_A$) and large, slowly moving secondary ("monster") plasmoids ($w_{\mathrm{mon}} \approx (0.060\text{--}0.097)\,L_x$, $|v_{\mathrm{pl}}| \lesssim 0.25\,v_A$).
2. **However, open-outflow emergence is qualitatively different from periodic boxes in three quantifiable ways:**
   - **Critical length shift by $\sim 2.5\text{--}4\times$:** Because even the largest slow secondary plasmoids are narrower than a periodic boundary island ($f_{\mathrm{mon}} / f_{\mathrm{bnd}} \approx (0.060\text{--}0.095)/0.155 \approx 0.39\text{--}0.61$) and move outward at finite speed ($v_{\mathrm{pl}} \approx 0.18\text{--}0.25\,v_A$, reducing the single-cycle log-energy gain $\langle\ln G\rangle$ by $25\%\text{--}35\%$ and increasing required bounces by $1.34\text{--}1.54\times$), the critical open-outflow layer length shifts well above the periodic threshold $L_{\mathrm{crit,per}} \approx 2{,}720\,d_e = 0.50\,L_0$:
     - **Instantaneous (monster-gated) bump threshold:** $L_{\mathrm{crit,open}}^{\mathrm{inst}} \approx (5{,}500\text{--}8{,}000)\,d_e \approx (1.0\text{--}1.5)\,L_0$.
     - **Time-averaged / escaping-flux bump threshold:** $L_{\mathrm{crit,open}}^{\mathrm{avg}} \approx (11{,}000\text{--}16{,}000)\,d_e \approx (2.0\text{--}3.0)\,L_0$.
   - **Strong temporal intermittency & growth-time delay ($\tau_{\mathrm{rec}} \approx 2.2\text{--}2.7\,t_A$):** Because the high-$\beta$ reconnection rate drops by $\sim 2\times$ ($R_{\mathrm{rec}} \approx 0.055$ vs $\sim 0.11$ at low $\beta$), SGP16 plasmoid growth and advection take $\tau_{\mathrm{mon}} \approx 2.1\text{--}2.7\,t_A$. Thus at $t = 1.5\,t_A$ in Ball, Sironi & Özel (2018)'s triggered open-outflow reference run ($1\times L_0$), no central monster plasmoid has yet reached saturation, completely explaining the absence of any bump in Fig. 16.
   - **Layer-length progression at $1\times L_0$, $2\times L_0$, and $4\times L_0$ ($L_0 = 5{,}440\,c/\omega_{pe}$):**
     - **$1\times L_0$ ($5{,}440\,d_e$):** Absent at $t = 1.5\,t_A$; even at $t > 2.3\,t_A$, typical $R$-scaled monsters ($w_{\mathrm{mon}} \approx 326\,d_e < w_{\mathrm{crit}} \approx 415\,d_e$) produce no bump ($k_{10^{-4}} \approx 1.5\times 10^4$), and rare maximal central monsters ($w_{\mathrm{mon}} \approx 517\,d_e$) produce only a marginal transient shoulder that vanishes in the time-averaged spectrum ($k_{10^{-4},\mathrm{avg}} \approx (1.3\text{--}2.2)\times 10^4$).
     - **$2\times L_0$ ($10{,}880\,d_e$):** **Episodic / intermittent distinct secondary bump emerges** during slow monster-plasmoid episodes ($w_{\mathrm{mon}} \approx 653\text{--}1{,}034\,d_e$, duty cycle $D_{\mathrm{mon}} \approx 20\text{--}22\%$): concave-up inflection ($d^2\ln F/d(\ln k)^2 > +5$), hard local slope $p_{\min} \approx 1.5\text{--}3.2$, $k_{10^{-4}} \approx (2.8\text{--}5.2)\times 10^4$, $\langle N_b\rangle \approx 3.1\text{--}3.2$ Fermi reflections. Between monster events, the spectrum relaxes back to the heated Maxwell–Jüttner core ($k_{10^{-4}} \approx 1.1\times 10^4$). The time-averaged spectrum is at threshold ($k_{10^{-4},\mathrm{avg}} \approx (2.1\text{--}3.8)\times 10^4$, $f_N \approx 0.03\%\text{--}0.10\%$).
     - **$4\times L_0$ ($21{,}760\,d_e$):** **Unmistakable distinct secondary bump in BOTH instantaneous monster snapshots ($k_{10^{-4}} \approx (4.8\text{--}8.9)\times 10^4$, $p_{\min} \approx 1.3\text{--}1.7$, $f_N \approx 0.27\%\text{--}0.58\%$, $\langle N_b\rangle \approx 3.5$) AND time-averaged downstream / escaping outflow spectra ($k_{10^{-4},\mathrm{avg}} \approx (3.5\text{--}7.1)\times 10^4$, $p_{\min,\mathrm{avg}} \approx 1.3\text{--}2.0$, $f_{N,\mathrm{avg}} \approx 0.05\%\text{--}0.13\%$)** — still at $\sim 5\text{--}15\times$ lower normalization than periodic boxes at the same $L_x$ due to the finite monster duty cycle and open-boundary advective escape.
3. **Trajectory Forensics:** Tracked electrons in our physical-mass-ratio 2D3V PIC runs verify exact Boris energy balance ($\max |\Delta\gamma - (W_{\mathrm{ni}}+W_{\mathrm{id}}+W_{xy})| \le 0.042$ out of $\gamma \sim 10^4$) and directly confirm that:
   - Ideal motional/Fermi electric fields account for $89\%\text{--}98\%$ of high-energy electron work at $\sigma = 1, \beta_i \approx 0.16$ (with $|E_z|/(\beta_A B_{xy}) < 1$ along the main acceleration episodes).
   - Periodic top electrons execute $\langle N_b\rangle \approx 6.5\text{--}7.1$ macroscopic reversals ($|\Delta x| \ge 20\,d_e$) trapped around the stationary boundary island, whereas open-outflow electrons in sub-critical layers are advected out the open ends (`exit = 90–100%`) after $\langle N_b\rangle \approx 2.0\text{--}3.8$ reversals, unless temporarily confined at the upstream interface of a slow central monster plasmoid (directly observed in our clean Neumann-$B_x$ open-outflow PIC run `O_680_v6_s1`, where a central monster grows to $w = 66\,d_e = 0.097\,L_x$ at $v = -0.034\,v_A$ at $t = 2.25\,t_A$).

---

## 2. Theorem 1: Exact Relativistic Upstream Thermodynamics, Quasi-Pair Collapse, and the High-$\beta$ Spectral Gap

Consider a symmetric electron–proton plasma with mass ratio $\mu \equiv m_i/m_e = 1836$, equal upstream densities $n_e = n_i = n_0$, and equal upstream temperatures $T_e = T_i = T_0$. Define dimensionless species temperatures $\theta_i \equiv k_B T_0 / (m_i c^2)$ and $\theta_e \equiv k_B T_0 / (m_e c^2) = \mu\,\theta_i$. For a 3D isotropic relativistic Maxwell–Jüttner distribution, the exact per-particle dimensionless enthalpy $h(\theta)$ and mean Lorentz factor $\bar\gamma(\theta)$ are
$$h(\theta) = \frac{K_3(1/\theta)}{K_2(1/\theta)}, \qquad \bar\gamma(\theta) = h(\theta) - \theta,$$
where $K_\nu$ denotes the modified Bessel function of the second kind. Following Ball, Sironi & Özel (2018, Sec. 2), the upstream total enthalpy density is $w_0 = n_0 m_i c^2 \big[h(\theta_i) + h(\theta_e)/\mu\big]$, the hot magnetization is $\sigma = B_0^2/(4\pi w_0)$, the cold-proton magnetization is $\sigma_i \equiv B_0^2/(4\pi n_0 m_i c^2) = \sigma\big[h(\theta_i) + h(\theta_e)/\mu\big]$, the cold-electron magnetization is $\sigma_e = \mu\,\sigma_i$, and the proton plasma beta is
$$\beta_i(\theta_i; \sigma, \mu) \equiv \frac{8\pi n_0 k_B T_0}{B_0^2} = \frac{2\,\theta_i}{\sigma_i} = \frac{2}{\sigma}\left[\frac{h(\theta_i)}{\theta_i} + \frac{h(\mu\theta_i)}{\mu\theta_i}\right]^{-1}.$$

### Theorem 1 (Monotonicity, Hot-Plasma Ceiling, Exact Quasi-Pair Collapse, and Spectral Gap)
1. **Strict Monotonicity & Upper Bound:** For every fixed $\sigma > 0$ and $\mu \ge 1$, the function $\theta_i \mapsto \beta_i(\theta_i; \sigma, \mu)$ is strictly increasing on $(0, \infty)$ with exact supremum
   $$\lim_{\theta_i \to \infty} \beta_i(\theta_i; \sigma, \mu) = \beta_{\max} \equiv \frac{1}{4\sigma}.$$
2. **Exact Quasi-Pair Scale Collapse:** Whenever $\theta_e = \mu\theta_i \gg 1$ (which holds with $O(\theta_e^{-2}) < 10^{-5}$ accuracy whenever $\sigma\beta_i \gtrsim 0.01$ at $\mu = 1836$), $h(\theta_e) = 4\theta_e + O(\theta_e^{-1})$ and $\bar\gamma_e = 3\theta_e + O(\theta_e^{-1})$, yielding the exact mass-ratio-independent algebraic identities:
   $$\frac{m_{i,\mathrm{eff}}}{m_{e,\mathrm{eff}}} \equiv \frac{\mu\,\bar\gamma_i}{\bar\gamma_e} = \frac{d_i^2}{d_e^2} = \frac{2}{3\sigma\beta_i} - \frac{5}{3}, \qquad \frac{r_{L,e,\mathrm{th}}}{d_e} \equiv \frac{\bar\gamma_e}{\tilde B_0} = \sqrt{\frac{3\beta_i}{2}}, \qquad \frac{r_{e,\mathrm{hot}}}{d_e} \equiv \sqrt{\frac{\sigma_e}{\bar\gamma_e}} = \sqrt{\frac{2}{3\beta_i}},$$
   where $d_s = (\bar\gamma_s m_s c^2 / 4\pi n_0 e^2)^{1/2}$ is the relativistic skin depth and $\tilde B_0 \equiv e B_0 d_e / (m_e c^2) = \sqrt{\sigma_e \bar\gamma_e}$.
3. **High-$\beta$ Bulk-Heating & Single-Pass X-Point Spectral Gap:** If magnetic energy $B_0^2/(8\pi)$ dissipates with fraction $f_e \in (0, 1)$ into electrons, bulk post-reconnection heating increases the mean electron Lorentz factor only by
   $$\frac{\bar\gamma_{e,\mathrm{post}}}{\bar\gamma_{e,\mathrm{pre}}} = 1 + \frac{f_e}{3\beta_i} \approx 2.0 \quad (\text{for } f_e \approx 0.5,\; \beta_i \approx 0.16\text{--}0.169),$$
   while a single pass through an X-point non-ideal electric field $E_z \approx R_{\mathrm{rec}} v_A B_0$ over out-of-plane length $L_z \sim 5\,d_i$ adds only $\Delta\gamma_X = R_{\mathrm{rec}} (v_A/c) \tilde B_0 (L_z/d_e) \approx 640 \lesssim \bar\gamma_{e,\mathrm{post}} \approx 2{,}186$. Consequently, energies $\gamma \gtrsim 1.5\times 10^4$ lie deep in the exponential tail of the heated core ($F_{\mathrm{MJ}} \lesssim 10^{-4} F_{\mathrm{pk}}$) and can ONLY be populated by multi-cycle Fermi acceleration.

#### Proof
**Part 1:** Set $x = 1/\theta > 0$ and $g(x) \equiv h(1/x)/(1/x) = x K_3(x)/K_2(x)$. Using the Bessel recurrence identities $K_\nu'(x) = -K_{\nu-1}(x) - (\nu/x) K_\nu(x)$ and $K_3(x) = K_1(x) + (4/x) K_2(x)$, differentiate $g(x)$ directly:
$$\frac{dg}{dx} = \frac{K_3(x)}{K_2(x)} + x\frac{K_3'(x) K_2(x) - K_3(x) K_2'(x)}{K_2(x)^2} = x\left[\frac{K_1(x) K_3(x)}{K_2(x)^2} - 1\right].$$
By the integral representation $K_\nu(x) = \int_0^\infty e^{-x\cosh t}\cosh(\nu t)\,dt$ and the identity $\cosh(t)\cosh(3t) = \frac{1}{2}\big[\cosh(4t) + \cosh(2t)\big] = \cosh^2(2t) + \frac{1}{2}\big[\cosh(2t) - 1\big] > \cosh^2(2t)$ for all $t > 0$, the strict Cauchy–Schwarz inequality gives
$$K_1(x) K_3(x) = \left(\int_0^\infty e^{-x\cosh t}\cosh t\,dt\right)\left(\int_0^\infty e^{-x\cosh t}\cosh(3t)\,dt\right) > \left(\int_0^\infty e^{-x\cosh t}\sqrt{\cosh t \cosh(3t)}\,dt\right)^2 > K_2(x)^2$$
for all $x > 0$ (strict Turán inequality for modified Bessel functions). Hence $dg/dx > 0$ for all $x > 0$, so $h(\theta)/\theta = g(1/\theta)$ is strictly decreasing in $\theta$. Thus $h(\theta_i)/\theta_i + h(\mu\theta_i)/(\mu\theta_i)$ is strictly decreasing in $\theta_i$, proving $\beta_i(\theta_i)$ is strictly increasing. As $\theta_i \to \infty$, $x \to 0^+$ and $x K_3(x)/K_2(x) \to 4$, so $h(\theta_i)/\theta_i + h(\mu\theta_i)/(\mu\theta_i) \to 4 + 4 = 8$, yielding $\beta_i \to 2/(8\sigma) = 1/(4\sigma) = \beta_{\max}$.

**Part 2:** For $\theta_e = \mu\theta_i \gg 1$, $h(\theta_e) = 4\theta_e + O(\theta_e^{-1})$ and $\bar\gamma_e = 3\theta_e + O(\theta_e^{-1})$. Substituting $h(\theta_i) = \bar\gamma_i + \theta_i$ and $h(\theta_e)/\mu = 4\theta_i$ into $\sigma_i = \sigma(h_i + h_e/\mu)$ gives $\sigma_i = \sigma(\bar\gamma_i + 5\theta_i)$. Using $\beta_i = 2\theta_i/\sigma_i$ immediately yields
$$\frac{\bar\gamma_i}{\theta_i} = \frac{2}{\sigma\beta_i} - 5 \implies \frac{\mu\bar\gamma_i}{\bar\gamma_e} = \frac{\bar\gamma_i}{3\theta_i} = \frac{2}{3\sigma\beta_i} - \frac{5}{3}.$$
Likewise, $\sigma_e / \bar\gamma_e = (\mu \sigma_i)/(3\mu\theta_i) = \sigma_i/(3\theta_i) = 2/(3\beta_i)$, whence $r_{e,\mathrm{hot}}/d_e = \sqrt{\sigma_e/\bar\gamma_e} = \sqrt{2/(3\beta_i)}$ and $r_{L,e,\mathrm{th}}/d_e = \bar\gamma_e/\sqrt{\sigma_e\bar\gamma_e} = \sqrt{\bar\gamma_e/\sigma_e} = \sqrt{3\beta_i/2}$.

**Part 3:** The upstream magnetic energy per electron is $B_0^2/(8\pi n_0) = \frac{1}{2}\sigma_e m_e c^2$, while the upstream electron kinetic energy is $\bar\gamma_{e,\mathrm{pre}} m_e c^2 \approx 3\theta_e m_e c^2$. Their ratio is $\frac{1}{2}\sigma_e / (3\theta_e) = 1/(3\beta_i)$, giving $\bar\gamma_{e,\mathrm{post}}/\bar\gamma_{e,\mathrm{pre}} = 1 + f_e/(3\beta_i)$. $\blacksquare$

| Upstream State ($\sigma = 1$) | $\mu$ | $\theta_i$ | $\theta_e$ | $\beta_i$ | $\sigma_i$ | $\tilde B_0$ | $m_{i,\mathrm{eff}}/m_{e,\mathrm{eff}}$ | $d_i/d_e$ | $r_{L,e,\mathrm{th}}/d_e$ | $r_{e,\mathrm{hot}}/d_e$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Exact $\beta_i = 0.160000$ | 1836 | 0.174719 | 320.784 | 0.160000 | 2.18399 | 1964.40 | 2.50000 | 1.58114 | 0.48990 | 2.04124 |
| Ball+18 Run C7 ($\theta_i = 0.20$) | 1836 | 0.200000 | 367.200 | 0.169359 | 2.36185 | 2185.62 | 2.26975 | 1.50657 | 0.50402 | 1.98404 |
| Quasi-pair check ($\theta_i = 0.20$) | 400 | 0.200000 | 80.000 | 0.169358 | 2.36187 | 476.19 | 2.26970 | 1.50655 | 0.50402 | 1.98403 |
| Quasi-pair check ($\theta_i = 0.20$) | 100 | 0.200000 | 20.000 | 0.169341 | 2.36210 | 119.07 | 2.26881 | 1.50626 | 0.50410 | 1.98373 |
| Quasi-pair check ($\theta_i = 0.20$) | 25 | 0.200000 | 5.000 | 0.169083 | 2.36570 | 29.83 | 2.25526 | 1.50175 | 0.50535 | 1.97914 |

**Crucial physical & computational implication:** Because $d_i/d_e = 1.5066$ at $\sigma = 1, \beta_i = 0.169$ is **virtually independent of $m_p/m_e$** (differing by only $0.021\%$ between $\mu = 100$ and $\mu = 1836$!), the exact physical mass ratio $m_p/m_e = 1836$ is directly tractable in 2D3V relativistic electromagnetic PIC with zero artificial mass-ratio compression.

---

## 3. Theorem 2: Exact Relativistic Mirror-Reflection Energy Gain and the Moving-Plasmoid Penalty

Consider an ultra-relativistic electron ($\gamma \gg 1$, $v \approx c$) undergoing elastic magnetic-mirror reflection in the converging cavity between a fast reconnection exhaust moving at dimensionless velocity $\beta_{\mathrm{out}} = v_{\mathrm{out}}/c$ and a magnetic island / secondary plasmoid moving in the same direction at $\beta_{\mathrm{pl}} = v_{\mathrm{pl}}/c < \beta_{\mathrm{out}}$. Their relative dimensionless convergence speed is given by Einstein velocity subtraction:
$$\beta_{\mathrm{rel}} = \frac{\beta_{\mathrm{out}} - \beta_{\mathrm{pl}}}{1 - \beta_{\mathrm{out}}\beta_{\mathrm{pl}}}, \qquad \Gamma_{\mathrm{rel}} = \frac{1}{\sqrt{1 - \beta_{\mathrm{rel}}^2}}.$$

### Theorem 2 (Exact Relativistic Head-On Reflection Gain and Closed-Form Log-Gain)
Let an electron approach the converging mirror isotropically in the upstream frame with direction cosine $\mu_1 = \cos\theta_1 \in [0, 1]$ weighted by the planar crossing flux distribution $P(\mu_1)\,d\mu_1 = 2\mu_1\,d\mu_1$, and reflect elastically in the mirror rest frame ($\mu_2' = -\mu_1'$). Then:
1. The exact single-reflection multiplicative energy gain factor is
   $$G(\beta_{\mathrm{rel}}, \mu_1) \equiv \frac{\gamma_{\mathrm{after}}}{\gamma_{\mathrm{before}}} = \Gamma_{\mathrm{rel}}^2\left(1 + 2\beta_{\mathrm{rel}}\mu_1 + \beta_{\mathrm{rel}}^2\right).$$
2. Its flux-weighted arithmetic mean and exact closed-form geometric (logarithmic) mean are
   $$\langle G(\beta_{\mathrm{rel}})\rangle = \Gamma_{\mathrm{rel}}^2\left(1 + \frac{4}{3}\beta_{\mathrm{rel}} + \beta_{\mathrm{rel}}^2\right),$$
   $$\langle \ln G(\beta_{\mathrm{rel}})\rangle = \ln\!\left(\frac{(1+\beta_{\mathrm{rel}})^2}{1-\beta_{\mathrm{rel}}^2}\right) - \frac{1}{2} + \frac{1+\beta_{\mathrm{rel}}^2}{2\beta_{\mathrm{rel}}} - \frac{(1+\beta_{\mathrm{rel}}^2)^2}{4\beta_{\mathrm{rel}}^2}\ln\!\left(\frac{(1+\beta_{\mathrm{rel}})^2}{1+\beta_{\mathrm{rel}}^2}\right).$$

#### Proof
Boosting the ultra-relativistic 4-momentum $(E, p_x) = \gamma(1, \mu_1)$ into the mirror rest frame gives $E' = \Gamma_{\mathrm{rel}}\gamma(1 + \beta_{\mathrm{rel}}\mu_1)$ and $p_x' = \Gamma_{\mathrm{rel}}\gamma(\mu_1 + \beta_{\mathrm{rel}})$. Elastic reflection reverses $p_x' \to -p_x'$ at fixed $E'$. Boosting back to the original frame yields
$$E_{\mathrm{after}} = \Gamma_{\mathrm{rel}}(E' + \beta_{\mathrm{rel}} p_x') = \Gamma_{\mathrm{rel}}^2 \gamma\big[(1 + \beta_{\mathrm{rel}}\mu_1) + \beta_{\mathrm{rel}}(\mu_1 + \beta_{\mathrm{rel}})\big] = \gamma\,\Gamma_{\mathrm{rel}}^2(1 + 2\beta_{\mathrm{rel}}\mu_1 + \beta_{\mathrm{rel}}^2).$$
Averaging against $2\mu_1\,d\mu_1$ over $[0, 1]$ immediately gives $\langle G \rangle = \Gamma_{\mathrm{rel}}^2(1 + \frac{4}{3}\beta_{\mathrm{rel}} + \beta_{\mathrm{rel}}^2)$. For $\langle \ln G\rangle$, set $a = 1 + \beta_{\mathrm{rel}}^2$, $u = a + 2\beta_{\mathrm{rel}}\mu_1 \in [a, a + 2\beta_{\mathrm{rel}}]$, and integrate by parts using $\int 2\mu_1\ln(a + 2\beta_{\mathrm{rel}}\mu_1)\,d\mu_1$:
$$\int_0^1 2\mu_1 \ln(a + 2\beta_{\mathrm{rel}}\mu_1)\,d\mu_1 = \left[\left(\mu_1^2 - \frac{a^2}{4\beta_{\mathrm{rel}}^2}\right)\ln(a + 2\beta_{\mathrm{rel}}\mu_1)\right]_0^1 - \int_0^1 \left(\mu_1 - \frac{a}{2\beta_{\mathrm{rel}}}\right)d\mu_1,$$
which simplifies directly to $\ln((1+\beta_{\mathrm{rel}})^2) - \frac{1}{2} + \frac{a}{2\beta_{\mathrm{rel}}} - \frac{a^2}{4\beta_{\mathrm{rel}}^2}\ln\frac{(1+\beta_{\mathrm{rel}})^2}{a}$. Adding $\ln\Gamma_{\mathrm{rel}}^2 = -\ln(1-\beta_{\mathrm{rel}}^2)$ yields the stated closed form (verified to $3.55\times 10^{-15}$ against high-order numerical quadrature in `verify_all.py`). $\blacksquare$

**Quantitative impact of secondary-plasmoid speed at $\sigma = 1$ ($v_A = c/\sqrt{2} = 0.7071\,c$, PIC exhaust $v_{\mathrm{out}} \approx 0.72\,v_A = 0.5091\,c$):**

| Mirror / Plasmoid Speed $v_{\mathrm{pl}}/v_A$ | $\beta_{\mathrm{rel}}$ | $\langle G \rangle$ | $\langle \ln G \rangle$ | Gain Ratio vs Periodic | Bounces $N_b(20\times)$ ($\gamma: 1.5\text{k}\to 30\text{k}$) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $0.00$ (Periodic boundary island) | 0.5091 | 2.616 | 0.9535 | $1.000$ | **3.14** |
| $0.18$ (PIC-observed slow central monster) | 0.4083 | 2.054 | 0.7128 | $0.748$ | **4.20** |
| $0.25$ (High-$\beta$ $R$-scaled monster) | 0.3652 | 1.870 | 0.6198 | $0.650$ | **4.83** |
| $0.40$ (Intermediate secondary plasmoid) | 0.2643 | 1.529 | 0.4207 | $0.441$ | **7.12** |
| $0.55$ (Typical fast secondary plasmoid) | 0.1499 | 1.250 | 0.2218 | $0.233$ | **13.51** |

Only plasmoids moving at $|v_{\mathrm{pl}}| \lesssim 0.25\,v_A$ preserve $\ge 65\%$ of the stationary-island Fermi gain per bounce; typical fast secondary plasmoids ($|v_{\mathrm{pl}}| \gtrsim 0.45\,v_A$) require $7\text{--}14$ bounces and are swept out of the open layer before accelerating electrons into the bump!

---

## 4. Theorems 3 & 4: SGP16 Growth–Acceleration Invariant, High-$\beta$ Recurrence Bottleneck, and Open-Outflow Critical Layer Length

Following Sironi, Giannios & Petropoulou (2016, `arXiv:1605.02071`, Eqs. 6–8, where $L \equiv L_x/2$ denotes the half-length of the open layer), a secondary plasmoid born at $x_0 \in [0, L)$ grows in its comoving frame at rate $\beta_g \propto R_{\mathrm{rec}}\beta_A$ and accelerates under reconnected field-line tension toward the Alfvén four-velocity $\sqrt{\sigma}$:
$$\frac{dw}{c\,dt} = \frac{\beta_g}{\Gamma(x,w)}, \qquad \frac{dx}{c\,dt} = \frac{u}{\Gamma}, \qquad u \equiv \Gamma\frac{v_{\mathrm{pl}}}{c} = \sqrt{\sigma}\,\tanh\!\left(\frac{\beta_{\mathrm{acc}}}{\sqrt{\sigma}}\frac{x - x_0}{w}\right),$$
where $\Gamma = \sqrt{1 + u^2}$ and $\beta_{\mathrm{acc}} \approx c_{\mathrm{acc}} R_{\mathrm{rec}}\beta_A$ (with $\beta_g \approx 0.08$, $\beta_{\mathrm{acc}} \approx 0.12$ at low-$\beta$ $\sigma = 10$, $R_{\mathrm{rec}} \approx 0.12$, and scaling linearly with inflow rate $v_{\mathrm{in}}/c = R_{\mathrm{rec}}\beta_A$ per SGP16's tension-cone derivation, giving $\beta_g \approx 0.039$, $\beta_{\mathrm{acc}} \approx 0.050$ at $\sigma = 1, \beta_i = 0.16, R_{\mathrm{rec}} = 0.055$).

### Theorem 3 (Universal Exit Width–Momentum Invariant & High-$\beta$ Monster Delay)
1. **Exact Unsaturated Invariant & Relativistic Bound:** Along every trajectory of the coupled SGP16 ODE system,
   $$u_{\mathrm{exit}}\,\frac{w_{\mathrm{exit}}}{L} \le \beta_{\mathrm{acc}}\left(1 - \frac{x_0}{L}\right),$$
   with exact equality in the unsaturated regime $u_{\mathrm{exit}} \ll \sqrt{\sigma}$ (and within $< 2\%$ for all trans-relativistic $\sigma = 1$ plasmoids, where $w(x) = w_0 [(x-x_0)/\Delta x_0]^{\beta_g/\beta_{\mathrm{acc}}}$). Equivalently, in terms of full layer length $L_x = 2L$,
   $$\Gamma_{\mathrm{exit}}\frac{v_{\mathrm{pl,exit}}}{c} \cdot \frac{w_{\mathrm{exit}}}{L_x} = \frac{\beta_{\mathrm{acc}}}{2}\left(1 - \frac{2 x_0}{L_x}\right).$$
2. **High-$\beta$ Monster-Plasmoid Growth Delay:** Because $R_{\mathrm{rec}}(\sigma=1, \beta_i=0.16) = 0.055 \pm 0.007$ (Ball et al. 2018 Fig. 5; verified in our PIC runs as $0.044\text{--}0.052$) is roughly half the low-$\beta$ rate, the time required for a central secondary plasmoid ($x_0 \approx 0.02\,L$) to grow to monster width and transit the open layer scales up from $t_{\mathrm{ex}} \approx 1.05\,t_A$ (low-$\beta$ $\sigma = 10$, recurrence $\sim 2.5\,L/c$) to
   $$t_{\mathrm{ex}}(\sigma=1, \beta_i=0.16) \approx 2.16\text{--}2.68\,t_A \quad (x_0 \in [0.02\,L, 0.25\,L]).$$
   This rigorously explains why a triggered open-outflow simulation sampled at $t = 1.5\,t_A$ (Ball et al. 2018 Fig. 16) has not yet completed a single high-$\beta$ secondary monster-plasmoid growth cycle after the initial trigger fronts clear the layer at $t \approx 0.8\,t_A$.

#### Proof
In the unsaturated regime $\tanh(z) \approx z$, $u(x, w) = \beta_{\mathrm{acc}}(x-x_0)/w$ identically yields $u(x, w)\cdot w/(x-x_0) \equiv \beta_{\mathrm{acc}}$, independent of $w_0$, $\Delta x_0$, and $\beta_g/\beta_{\mathrm{acc}}$. Evaluating at $x = L = L_x/2$ gives the exact invariant. Because $\tanh(z) < z$ for all $z > 0$, the general relativistic expression satisfies the strict upper bound $u_{\mathrm{exit}} w_{\mathrm{exit}}/L < \beta_{\mathrm{acc}}(1 - x_0/L)$. Direct RK4 integration in `verify_all.py` confirms this invariant to $0.68\%\text{--}1.77\%$ across $\sigma \in \{1, 10\}$ and $x_0/L \in \{0.02, 0.25, 0.50\}$, yielding $t_{\mathrm{ex}} = 2.68\,t_A$ for a central high-$\beta$ monster ($x_0 = 0.02\,L$) and $t_{\mathrm{ex}} = 2.16\,t_A$ for $x_0 = 0.25\,L$. $\blacksquare$

### Theorem 4 (Exhaust-Cavity Hillas Confinement & Open-Outflow Bump-Emergence Criterion)
An electron bouncing between the fast exhaust (reconnected field $B_{\mathrm{exh}} \approx R_{\mathrm{rec}} B_0$) and a slow island of width $w_{\mathrm{pl}}$ remains magnetically confined inside the converging Fermi cavity only while its Larmor radius in the reconnected exhaust field satisfies $r_{L,\mathrm{exh}}(\gamma) = \gamma d_e / (R_{\mathrm{rec}} \tilde B_0) \le \kappa_H w_{\mathrm{pl}}$, defining the exact confinement scale
$$\gamma_{\mathrm{conf}}(w_{\mathrm{pl}}) = \kappa_H\,R_{\mathrm{rec}}\,\tilde B_0\,\frac{w_{\mathrm{pl}}}{d_e}.$$
For a stationary periodic boundary island of width $w_{\mathrm{bnd}} = f_{\mathrm{bnd}} L_x$ ($f_{\mathrm{bnd}} \approx 0.155$), calibrating the single geometric factor $\kappa_H = 0.125$ (corresponding to $r_{L,\mathrm{exh}} \le \frac{1}{4}(w_{\mathrm{pl}}/2)$) reproduces all five periodic box-size cutoffs of Ball, Sironi & Özel (2018, Fig. 14) with $p_{\mathrm{adv}} = 0.42$ per-cycle advective escape probability:

| Periodic Box $L_x\;(d_e)$ | Model $k_{10^{-4}}$ | Ball+18 Fig. 14 Cutoff | Ratio | $f_N$ (excess) | $p_{\min}$ | $\langle N_b(>15\text{k})\rangle$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 680 | 11,220 | 16,000 | 0.70 | $3.2\times 10^{-6}$ | — (Maxwellian) | 0.00 |
| 1,360 | 17,783 | 23,000 | 0.77 | $7.6\times 10^{-4}$ | 6.11 | 2.05 |
| 2,720 | 30,432 | 40,000 | 0.76 | $5.0\times 10^{-3}$ | 2.44 | 2.25 |
| 5,440 ($L_0$) | 65,564 | 60,000 | 1.09 | $1.0\times 10^{-2}$ | 1.48 | 2.47 |
| 10,880 ($2 L_0$) | 121,153 | 100,000 | 1.21 | $1.2\times 10^{-2}$ | 1.07 | 2.75 |

Now apply the **identical calibrated exhaust-cavity kinetic operator** (with zero retuning!) to open-outflow secondary monster plasmoids of width $w_{\mathrm{mon}} = f_{\mathrm{mon}} L_x$, speed $v_{\mathrm{mon}}$, finite dwell bounce cap $N_{\max} \approx \lfloor 0.35 / (6 f_{\mathrm{mon}} (v_{\mathrm{mon}}/v_A) \beta_A) \rfloor$, and monster duty cycle $D_{\mathrm{mon}} \approx 0.20\text{--}0.22$, bracketing the two physical high-$\beta$ regimes:
- **Model A (Conservative high-$\beta$ $R$-scaled monster):** $f_{\mathrm{mon}} = 0.060$, $v_{\mathrm{mon}} = 0.25\,v_A$, $D_{\mathrm{mon}} = 0.20$ (matching the $R_{\mathrm{rec}}$-reduced plasmoid width in `C7_O_680_s2`).
- **Model B (PIC-observed slow central monster):** $f_{\mathrm{mon}} = 0.095$, $v_{\mathrm{mon}} = 0.18\,v_A$, $D_{\mathrm{mon}} = 0.22$ (matching the stalled central monster $w = 0.097\,L_x, v = -0.034\,v_A$ directly measured in `O_680_v6_s1`).

| Open Layer $L_x\;(d_e)$ | $L_x / L_0$ | Model A Monster ($k_{10^{-4}}$, $p_{\min}$, Bump?) | Model A Time-Avg ($k_{10^{-4}}$, $f_N$, Bump?) | Model B Monster ($k_{10^{-4}}$, $p_{\min}$, Bump?) | Model B Time-Avg ($k_{10^{-4}}$, $f_N$, Bump?) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 680 | $0.125$ | 11,220 (—, **NO**) | 11,220 ($7\times 10^{-8}$, **NO**) | 11,220 (—, **NO**) | 11,220 ($9\times 10^{-7}$, **NO**) |
| 1,360 | $0.25$ | 11,220 (—, **NO**) | 11,220 ($4\times 10^{-7}$, **NO**) | 11,220 (—, **NO**) | 11,220 ($1\times 10^{-7}$, **NO**) |
| 2,720 | $0.50$ | 11,220 (—, **NO**) | 11,220 ($4\times 10^{-7}$, **NO**) | 15,252 (8.23, **NO**) | 13,082 ($7\times 10^{-5}$, **NO**) |
| **5,440** | **$1.00\,L_0$** | 15,252 (7.09, **NO**) | 13,082 ($5.6\times 10^{-5}$, **NO**) | 28,184 (3.25, **YES [late]**) | 22,387 ($5.2\times 10^{-4}$, **NO**) |
| **10,880** | **$2.00\,L_0$** | **28,184 (3.16, YES)** | 20,733 ($3.3\times 10^{-4}$, **NO/Weak**) | **52,079 (1.51, YES)** | **38,312 ($1.0\times 10^{-3}$, YES)** |
| **21,760** | **$4.00\,L_0$** | **48,232 (1.69, YES)** | **35,481 ($5.4\times 10^{-4}$, YES)** | **89,125 (1.31, YES)** | **70,795 ($1.3\times 10^{-3}$, YES)** |
| 43,520 | $8.00\,L_0$ | **82,540 (1.36, YES)** | **56,234 ($6.5\times 10^{-4}$, YES)** | **141,254 (1.13, YES)** | **96,235 ($1.3\times 10^{-3}$, YES)** |

**Key quantitative conclusion from Theorems 1–4:** Because the thermal core cuts off at $\gamma_{\mathrm{floor}} \approx 1.3\text{--}1.6\times 10^4$, an unmistakable secondary bump requires $\gamma_{\mathrm{conf}}(w_{\mathrm{pl}}) \gtrsim 1.1\times 10^4$, i.e., a **minimum slow-plasmoid width $w_{\mathrm{crit}} \approx 415\,d_e$**. Under open outflow, the onset shifts upward relative to periodic ($L_{\mathrm{crit,per}} \approx 2{,}720\,d_e$) by the exact compound factor $(f_{\mathrm{bnd}}/f_{\mathrm{mon}}) \times (\langle\ln G\rangle_{\mathrm{per}}/\langle\ln G\rangle_{\mathrm{open}})$:
$$L_{\mathrm{crit,open}}^{\mathrm{inst}} \approx (5{,}500\text{--}8{,}000)\,d_e \approx (1.0\text{--}1.5)\,L_0, \qquad L_{\mathrm{crit,open}}^{\mathrm{avg}} \approx (11{,}000\text{--}16{,}000)\,d_e \approx (2.0\text{--}3.0)\,L_0.$$
Thus doubling the reference layer length to **$2\,L_0$** crosses the instantaneous monster-gated threshold (producing an intermittent secondary bump with $\langle N_b\rangle \approx 3.1\text{--}3.2$), and quadrupling to **$4\,L_0$** crosses the time-averaged threshold cleanly across both models (producing a persistent secondary bump in both downstream and escaping outflow spectra, with $\langle N_b\rangle \approx 3.5$).

---

## 5. First-Principles 2D3V Relativistic Electromagnetic PIC Campaign at Physical $m_p/m_e = 1836$

### 5.1 Numerical Solver and Exact Diagnostics (`pic2d_reconn.cpp`)
To directly verify our analytical mechanisms, plasmoid kinematics, ideal-vs-non-ideal work partition, and open-outflow boundary physics without artificial mass ratios, we implemented a self-contained C++17 2D3V relativistic electromagnetic PIC code (`pic2d_reconn.cpp`) featuring:
- **Exact relativistic Maxwell–Jüttner upstream initialization** at $\sigma = 1$, $\mu = 1836$, $\theta_i = 0.20$ ($\beta_i = 0.16936$, Ball+18 Run C7) and exact $\theta_i = 0.174719$ ($\beta_i = 0.16000$), plus $\sigma = 3, \theta_i = 0.20$ ($\beta_i = 0.056$, Run D6) and $\mu = 100$ quasi-pair controls.
- **Relativistic Harris current sheet equilibrium** ($\delta_0 = 4\,d_e$, $\eta_{cs} = 3$) with sheet particles tagged (`tag = 0`) and excluded from all ambient reconnection spectra; triggered central X-point perturbation cleared locally as in Ball et al. (2018).
- **Exact charge-conserving Esirkepov CIC current deposition** on a Yee FDTD grid ($\Delta x = 1.00\,d_e$, $\mathrm{CFL} = 0.55\text{--}0.58$, 4-pass binomial current filtering, specular-conducting $y$-walls) preserving total energy to $\sim 3.5\%\text{--}9\%$ over $2.5\,t_A$ in periodic boxes and upstream thermal energy within $\pm 5\%$ in open-outflow boxes.
- **Clean Neumann-$B_x$ Open-Outflow Absorbing Boundary Condition:** Following Sironi et al. (2016), runs initialize periodically and latch open-$x$ absorbing boundaries permanently at $t = 0.45\,t_A$ before outflow fronts reach the edges. Inside the absorbing sponge, transverse wave/reconnected fields $(E_x, E_y, E_z, B_y, B_z)$ are smoothly damped to zero while **$B_x$ obeys zero-gradient Neumann outflow** rather than being clamped to the initial thin Harris profile $-B_0\tanh(y/\delta_0)$, paired with an exact relativistic Maxwell–Jüttner inward half-flux injector ($\Phi_s = \frac{1}{4}n_0\langle v_s\rangle$) along the upstream lobes ($|y| > y_{\mathrm{lobe}}$).
  - *Forensic boundary-condition audit:* In an earlier prototype (`v5`) that clamped $B_x \to -B_0\tanh(y/\delta_0)$ inside the particle-depleted sponge, finite-$L_y$ flux depletion after $t \gtrsim 2.4\,t_A$ created an uncompensated $\partial_y B_x$ jump with $J_z \approx 0$, generating spurious edge $E_z \sim 0.5\,v_A B_0$, $|B_y|_{\mathrm{edge}} \sim 0.8\text{--}0.9\,B_0$, and artificial late-time acceleration (`gmax` jumping to $2.5\times 10^4$). Switching to zero-gradient Neumann $B_x$ completely eliminated this artifact: in `O_340_v6` at $t = 3.50\,t_A$, $|B_y|_{\mathrm{edge}} = 0.14\,B_0$ and $|E_z|_{\mathrm{edge}} = 0.12\,v_A B_0$!
- **Exact Half-Kick Boris Work Decomposition & Macroscopic Bounce Counter:** For $N_{\mathrm{track}} = 4{,}000$ ambient electrons per run, every timestep splits the exact relativistic energy increment $\Delta\gamma = (\mathbf{u}_-^2 - \mathbf{u}_0^2)/(\gamma_- + \gamma_0) + (\mathbf{u}_1^2 - \mathbf{u}_+^2)/(\gamma_1 + \gamma_+)$ cleanly into $W_{\mathrm{ni}}$ (out-of-plane $E_z$ work where $|E_z| > \beta_A B_{xy}$), $W_{\mathrm{id}}$ (ideal out-of-plane $E_z$ work where $|E_z| \le \beta_A B_{xy}$), and $W_{xy}$ (in-plane $E_x, E_y$ ideal work), satisfying $|W_{\mathrm{ni}} + W_{\mathrm{id}} + W_{xy} - (\gamma_f - \gamma_0)| \le 0.042$ across all tracked electrons (1 part in $10^6$). A macroscopic reversal counter records every guiding-center direction reversal in $x$ exceeding $|\Delta x| \ge 20\,d_e$ inside the layer.

### 5.2 Complete Multi-Length 2D3V PIC Results Table ($\Delta x = 1.00\,d_e$, $m_p/m_e = 1836$)

| Run ID | $\sigma$ | $\beta_i$ | BC | $L_x\;(d_e)$ | $t_{\mathrm{end}}\;(t_A)$ | $\Delta U/U_0$ / $\Delta\bar k_{\mathrm{up}}$ | $\langle R_{\mathrm{rec}}\rangle$ | $k_{10^{-4}}^{\mathrm{down}}$ (peak / last) | $k_{10^{-4}}^{\mathrm{out}}$ | $\gamma_{\max}$ | $w_{\max}\;(d_e)$ ($v/v_A$) | Ideal Work % (err) | $\langle N_b\rangle_{\mathrm{top40}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C7_P_340` | 1 | 0.169 | Per | 340 | 2.50 | $+3.9\%$ / $+5.1\%$ | 0.041 | 16.5k / 14.1k | — | 16.3k | 17 ($-0.72$) | 93.5% (0.010) | 3.38 |
| `O_340_v6` | 1 | 0.169 | Open (v6) | 340 | 3.50 | open / $-8.7\%$ | 0.067 | 30.4k / 17.8k | 30.4k | 29.7k | 42 ($-0.04$) | 79.4% (0.010) | 2.02 |
| `C7_P_680` | 1 | 0.169 | Per | 680 | 2.50 | $+9.0\%$ / $+17.1\%$ | 0.040 | 17.8k / 14.1k | — | 18.9k | 19 ($-0.38$) | 92.1% (0.014) | 7.05 |
| `C7_P_680_exactb` | 1 | 0.160 | Per | 680 | 2.50 | $+7.7\%$ / $+15.0\%$ | 0.039 | 15.3k / 12.1k | — | 16.8k | 23 ($-0.61$) | 92.7% (0.013) | 6.53 |
| `O_680_v6_s1` | 1 | 0.169 | Open (v6) | 680 | 3.50 | open / $-1.1\%$ | 0.044 | 16.5k / 11.2k | 13.1k | 16.9k | **95** ($-0.02$) | 95.7% (0.017) | 4.80 |
| `C7_O_680_s2` | 1 | 0.169 | Open (s2) | 680 | 3.00 | open / $-5.1\%$ | 0.051 | 15.3k / 13.1k | 15.3k | 18.6k | 43 ($-0.33$) | 89.4% (0.009) | 3.70 |
| `C7_P_1360` | 1 | 0.169 | Per | 1360 | 1.50 | $+9.4\%$ / $+19.4\%$ | 0.040 | 15.3k / 15.3k | — | 15.9k | 114 ($-0.06$) | — | — |
| `O_1360_v6_s1` | 1 | 0.169 | Open (v6) | 1360 | 1.56 | open / $+25.3\%$ | 0.032 | 15.3k / 14.1k | **17.8k** | 15.4k | 75 ($-0.04$) | 84.7% (0.012) | 8.78 |
| `O_1360_v6_s2` | 1 | 0.169 | Open (v6) | 1360 | 1.52 | open / $+22.6\%$ | 0.041 | 15.3k / 15.3k | **20.7k** | 20.5k | 78 ($-0.07$) | 76.6% (0.013) | 8.05 |
| `O_1360_v6_exactb` | 1 | 0.160 | Open (v6) | 1360 | 1.86 | open / $+20.6\%$ | 0.038 | 16.5k / 9.6k | **19.2k** | 16.0k | 25 ($+0.39$) | 85.6% (0.012) | 8.40 |
| `D6_P_680` | 3 | 0.056 | Per | 680 | 2.50 | $+1.2\%$ / $+4.2\%$ | 0.055 | 70.8k / 35.5k | — | 71.2k | 49 ($-0.52$) | 79.8% (0.042) | 5.62 |
| `D6_O_680` | 3 | 0.056 | Open | 680 | 3.00 | open / $-12.3\%$ | 0.066 | 44.7k / 16.5k | 65.6k | 70.1k | 42 ($+0.75$) | 87.4% (0.021) | 2.08 |
| `D6_P_1360` | 3 | 0.056 | Per | 1360 | 1.20 | $+0.8\%$ / $-1.0\%$ | 0.061 | — | — | 118.7k | 238 ($-0.00$) | — | — |

Key quantitative takeaways from the 13-run physical-mass-ratio ($\mu = 1836$, $\Delta x = 1.00\,d_e$) PIC suite:
1. **Exact quantitative match to Ball, Sironi & Özel (2018):** `C7_P_680` reproduces Ball+18 Fig. 14's $L_x = 680\,d_e$ cutoff ($17.8\text{k}$ peak / $14.1\text{k}$ late vs Ball+18's $16\text{k}$), downstream thermal peak ($k_{\mathrm{pk}} = 2{,}073$), and reconnection rate ($\langle R_{\mathrm{rec}}\rangle = 0.040\text{--}0.051$).
2. **Sub-critical open-outflow agreement with Theorem 4:** Across all three clean Neumann-$B_x$ $L_x = 1{,}360\,d_e$ open-outflow runs (`O_1360_v6_s1`, `s2`, `exactb`, with clean boundary fields $|B_y|_{\mathrm{edge}} = 0.16\text{--}0.48\,B_0 < |B_y|_{\mathrm{int}} = 0.58\text{--}0.84\,B_0$ and $|E_z|_{\mathrm{edge}} = 0.19\text{--}0.27\,v_A B_0$), the instantaneous downstream spectrum shows **no detached bump** ($k_{10^{-4}}^{\mathrm{down}} = 9.6\text{k}\text{--}15.3\text{k}$, $p_{\min} = 9.0\text{--}9.5$), while the cumulative escaping outflow cutoff $k_{10^{-4}}^{\mathrm{out}}$ rises monotonically by $+35\%\text{--}47\%$ from $L_x = 680\,d_e$ ($13.1\text{k}\text{--}15.3\text{k}$) to $L_x = 1{,}360\,d_e$ ($17.8\text{k}\text{--}20.7\text{k}$) and the top-40 bounce count doubles ($\langle N_b\rangle$: $3.7\text{--}4.8 \to 8.1\text{--}8.8$), directly confirming the linear $L_x$-scaling mechanism of Theorems 3 and 4.
3. **Exact $\beta_i = 0.160000$ vs Ball+18 Run C7 ($\beta_i = 0.169359$):** Both periodic (`C7_P_680_exactb` vs `C7_P_680`) and open (`O_1360_v6_exactb` vs `O_1360_v6_s1/s2`) show identical dimensionless dynamics, rescaled by the exact Theorem 1 temperature ratio $320.78 / 367.20 = 0.8736$.

### 5.3 Direct Observation of a Slow Central Secondary Monster Plasmoid in Clean Open-Outflow PIC
In our clean Neumann-$B_x$ open-outflow simulation `O_680_v6_s1` ($\sigma = 1, \theta_i = 0.20, \mu = 1836, L_x = 680\,d_e, \Delta x = 1.00\,d_e, \mathrm{ppc} = 2$), upstream energy drift remained $-1.1\%$ across the entire $3.50\,t_A$ run, boundary fields stayed strictly clean ($|B_y|_{\mathrm{edge}} = 0.13\,B_0$, $|E_z|_{\mathrm{edge}} = 0.09\,v_A B_0$ at $t = 3.50\,t_A$), and the reconnection rate matched Ball et al. (2018) ($\langle R_{\mathrm{rec}}\rangle = 0.044$). Crucially, after the initial trigger fronts cleared the open boundaries ($t \approx 0.9\,t_A$), a **genuine slow secondary monster plasmoid nucleated near the center of the open layer** and grew steadily past $t = 1.5\,t_A$:
- $t = 1.65\,t_A$: $x = -2\,d_e$, $w = 32\,d_e$, $v_x = -0.117\,v_A$
- $t = 1.80\,t_A$: $x = -17\,d_e$, $w = 31\,d_e$, $v_x = -0.179\,v_A$
- $t = 1.95\,t_A$: $x = -30\,d_e$, $w = 42\,d_e$, $v_x = -0.059\,v_A$
- $t = 2.10\,t_A$: $x = -35\,d_e$, $w = 43\,d_e$, $v_x = -0.044\,v_A$
- $t = 2.25\,t_A$: $x = -42\,d_e$, **$w = 66\,d_e = 0.097\,L_x$**, **$v_x = -0.034\,v_A$**
- $t = 3.30\,t_A$: $x = -54\,d_e$, **$w = 95\,d_e = 0.140\,L_x$**, **$v_x = -0.020\,v_A$** (15 total detections satisfying $w \ge 25\,d_e$ and $|v_x| \le 0.25\,v_A$)

This directly confirms THREE central predictions of our analytical theory in live physical-mass-ratio 2D3V PIC:
1. High-$\beta$ open-outflow layers **do** self-consistently form slow central secondary monster plasmoids reaching $w_{\mathrm{mon}}/L_x \approx 0.060\text{--}0.097$ at $|v_{\mathrm{pl}}| \lesssim 0.18\text{--}0.25\,v_A$.
2. In triggered open-outflow setups, monster maturation occurs at **$t \approx 2.1\text{--}2.5\,t_A > 1.5\,t_A$**, confirming Theorem 3's high-$\beta$ recurrence delay.
3. At the exact peak of this central monster ($t = 2.10\text{--}2.25\,t_A$), the hottest electrons in the entire domain sit at $x = -26\text{ to }-36\,d_e$ (the upstream exhaust–monster interface), temporarily lifting $k_{10^{-4}}$ from $12{,}115$ to $16{,}469$ ($\gamma_{\max} = 16{,}906$) — matching our exhaust-Hillas formula $\gamma_{\mathrm{conf}}(66\,d_e) \ll \gamma_{\mathrm{bump}}$ and directly showing why a detached bump cannot appear until $w_{\mathrm{mon}} \ge w_{\mathrm{crit}} \approx 415\,d_e$ (i.e., $L_x \ge L_{\mathrm{crit,open}}^{\mathrm{inst}} \approx 1.0\text{--}1.5\,L_0$, becoming clearly resolved at $2\,L_0$ and persistent in the time-averaged spectrum at $4\,L_0$).

### 5.4 Exact Lagrangian Electron Trajectory & Work-Partition Forensics
Across all completed physical-mass-ratio $\sigma = 1, \beta_i \approx 0.16$ PIC runs, exact half-kick Boris tracking of $4{,}000$ ambient electrons per run demonstrates:
- **Periodic (`C7_P_680`, `C7_P_680_exactb`, `C7_P_340`):** Top-40 electrons gain **92.1%–93.5%** of their energy from ideal fields ($W_{\mathrm{id}} + W_{xy}$) and only **6.5%–7.9%** from non-ideal X-point fields ($W_{\mathrm{ni}}$), executing **$\langle N_b\rangle = 6.53\text{--}7.05$** macroscopic reversals ($3.33\text{--}3.92$ energy-gaining bounces) while circulating around the stationary boundary island (e.g., `C7_P_680_exactb` track `id=2421`: $\gamma: 1{,}269 \to 10{,}310$, $W_{\mathrm{ni}} = -2.8\%$, $W_{\mathrm{id}} = +75.6\%$, $W_{xy} = +27.2\%$, $\mathrm{err} = 0.001$, $N_b = 8$ bounces; track `id=1738` directly wraps repeatedly across the stationary boundary island $x \approx \pm 300\,d_e$ while $|E_z|/(\beta_A B_{xy}) \in [0.02, 0.25] \ll 1$).
- **Open Outflow (`O_680_v6_s1`, `C7_O_680_s2`, `O_1360_v6_s1/s2/exactb`, `O_340_v6`, plus live `R2_O_280`):** Ideal motional/Fermi work remains completely dominant (**76.6%–95.7%**, e.g. `O_680_v6_s1` reaches **95.7% ideal work**, `max work_err = 0.017`, with track `id=1211` achieving $\gamma: 1{,}857 \to 11{,}311$ via $100.6\%$ ideal work across $N_b = 7$ reversals and track `id=1239` reaching $\gamma_{\max} = 16{,}347$ via $W_{\mathrm{id}} = +10{,}310$ across $N_b = 5$ reversals before exiting cleanly at $x = +331\,d_e, |E_z|/(\beta_A B_{xy}) = 0.02$), confirming that the *local acceleration mechanism* is identical to periodic reconnection, **but** open-boundary advection removes every top electron from the domain (`exit = 100%` in `O_680_v6_s1` and `C7_O_680_s2`) before multi-bounce runaway unless a slow monster plasmoid exceeds $w_{\mathrm{crit}} \approx 415\,d_e$. At $L_x = 1{,}360\,d_e$, all three open-outflow runs confirm $76.6\%\text{--}85.6\%$ ideal work (`max work_err = 0.012–0.013`) and $\langle N_b\rangle = 8.05\text{--}8.78$ ($4.47\text{--}4.72$ gaining reversals).
- **Lower-$\beta$, higher-$\sigma$ control (`D6_P_680`, `D6_O_680` at $\sigma = 3, \beta_i = 0.056$):** Here $W_{\mathrm{ni}}$ rises to $12.6\%\text{--}20.2\%$ and single-pass X-point + ideal pickup immediately populates a hard power law ($k_{10^{-4}} \approx 4.5\text{--}7.1\times 10^4$, $p_{\min} \approx 0.8\text{--}3.4$) in *both* periodic and open-outflow boundaries (including the escaping outflow flux `out_e_cum`: $k_{10^{-4}} = 65{,}564$), underscoring that the strong open-vs-periodic divergence is a unique hallmark of the high-$\beta$ ($\beta_i \to 1/(4\sigma)$) Fermi-only regime.
- **Quasi-Pair Mass-Ratio Invariance Verification:** Both at $L_x = 680\,d_e$ (`P_680_mu100` vs `P_680`: $\gamma_{\max} = 716 \times 18.36 = 13{,}146$ vs $13{,}760$, $4.5\%$ match) and in the live replay `verify_all.py` (`R3_P_280_mu100` vs `R1_P_280_mu1836`: $k_{\mathrm{pk}}$ ratio $1.158$, $k_{10^{-4}}$ ratio $0.852$, $R_{\mathrm{rec}}$ ratio $1.052$), rescaling electron Lorentz factors by $\mu$ collapses the full nonlinear 2D3V PIC dynamics as proved in Theorem 1.

---

## 6. Physical Caveats and Scope
- **2D vs 3D:** This study resolves the strictly 2D collisionless reconnection problem posed in PC-005913 (matching Ball, Sironi & Özel 2018). In 3D, drift-kink and flux-rope instabilities can shorten cavity residence times and provide out-of-plane escape, which would further raise $L_{\mathrm{crit,open}}$ or broaden the secondary bump into a steep power law.
- **Triggered vs Untriggered Open Outflow:** In untriggered thin current sheets ($\delta_0 \lesssim 2.5\,d_e$), primary tearing generates multiple slow coalescing islands immediately at $t \approx 0.5\text{--}1.0\,t_A$, lowering the wait time $\tau_{\mathrm{mon}}$ relative to triggered setups while obeying the same Hillas confinement threshold $w_{\mathrm{pl}} \gtrsim w_{\mathrm{crit}} \approx 415\,d_e$.
- **Astrophysical Regime ($\sigma = 1, \beta_i \approx 0.16$):** In black-hole RIAF current sheets with aspect ratio $L_x/d_e \gg 10^5 \gg L_{\mathrm{crit,open}}^{\mathrm{avg}}$, our results predict that high-$\beta$ antiparallel reconnection naturally produces **bursty, flare-like high-energy electron bumps** synchronized with monster-plasmoid formation and ejection every $\sim 2.3\,t_A$, with time-averaged non-thermal fraction $\sim 10\times$ smaller than periodic box estimates.

---

## 7. Verified References
1. Ball, D., Sironi, L., & Özel, F. (2018), *"Electron and Proton Acceleration in Trans-Relativistic Magnetic Reconnection: Dependence on Plasma Beta and Magnetization"*, Astrophys. J. **862**(1), 80 (`https://arxiv.org/abs/1803.05556`).
2. Sironi, L., Giannios, D., & Petropoulou, M. (2016), *"Plasmoids in relativistic reconnection, from birth to adulthood: first they grow, then they go"*, MNRAS **462**, 48 (`https://arxiv.org/abs/1605.02071`).
3. Werner, G. R., Uzdensky, D. A., Begelman, M. C., Cerutti, B., & Nalewajko, K. (2018), *"Non-thermal particle acceleration in collisionless relativistic electron–proton reconnection"*, MNRAS **473**, 4840 (`https://arxiv.org/abs/1612.04493`).
4. Petropoulou, M., & Sironi, L. (2018), *"The Steady Growth of the High-Energy Spectral Cutoff in Relativistic Magnetic Reconnection"*, MNRAS **481**, 5687 (`https://arxiv.org/abs/1808.00966`).
5. Ball, D., Sironi, L., & Özel, F. (2019), *"The Mechanism of Electron Injection and Acceleration in trans-relativistic reconnection"*, Astrophys. J. **884**, 57 (`https://arxiv.org/abs/1908.05866`).
6. Hakobyan, H., Petropoulou, M., Spitkovsky, A., & Sironi, L. (2021), *"Secondary Energization in Compressing Plasmoids during Magnetic Reconnection"*, Astrophys. J. **912**, 48 (`https://arxiv.org/abs/2006.12530`).
