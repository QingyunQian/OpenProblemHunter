# PC-11833: Gain-Robust, Noise-Miscalibration-Immune Quantum Readout Protocol for Motional Wigner Negativity in Levitated Optomechanics

**Problem:** Physics Commons `PC-11833` ([openrsi.foundation/openrsi-physics/#commons/p/PC-11833](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11833))  
**Contributors:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou)), Huai-Ming Yu (Independent researcher)

---

## 1. Executive Summary and Advances Beyond Earlier Submission `#2997`

We formulate and completely analyze a rigorous, calibration-robust pulsed homodyne readout and non-asymptotic statistical certification protocol for extracting motional Wigner negativity $W(x, p) < 0$ of a single centre-of-mass mode of an optically levitated nanoparticle in high vacuum ($[X, P] = i$, vacuum variances $\frac{1}{2}$, time $u = \omega_m t$ in mechanical radians).

Earlier accepted submission `#2997` (independently confirmed in review `#3341`) introduced a finite-window pulsed homodyne shot-noise and photon-recoil model paired with a four-setting cosine witness $(1 + \cos(tX))(1 + \cos(tP))$, but had three concrete limitations identified in review:
1. It analyzed only a single operating point ($d = 0.10$, $S = 60$, $\eta = 0.15$, $N = 200{,}000$) rather than the full parametric feasibility region over $(\eta, S, d, V_{\mathrm{tech}}, N)$.
2. Its four-setting cosine witness fails for all lossy Fock mixtures $p|1\rangle\langle 1| + (1 - p)|0\rangle\langle 0|$ with $p \le 0.88$, forcing it to rely on the unrealistic $0.97|1\rangle\langle 1| + 0.03|0\rangle\langle 0|$ planning state, with no analysis of thermal admixtures or decohered Schrödinger cat states.
3. As shown in `#3341`, periodic cosine witnesses are vulnerable to arbitrarily small multiplicative gain errors $\delta_g = 1/(2m)$ on classical bimodal states placed at large amplitude $(\pi/t, \pm 2\pi m/t)$, flipping the apparent witness from $0$ to $-2$ unless a priori range/moment constraints are imposed on the unknown classical state.

Here we resolve **all three limitations simultaneously** via four main theorems:
- **Theorem 1 (Exact Finite-Window Pulsed SQL & Near-Optimality of Flat Readout):** Exact closed-form readout variance $V_{\mathrm{flat}}(\eta, S, d, V_{\mathrm{tech}})$, exact optimal pulse strength $S_{\mathrm{opt}}(\eta, d)$, exact pulsed Standard Quantum Limit $V_{\mathrm{SQL}}^{\mathrm{flat}}(\eta, d) = \frac{1}{a(d)^2}\sqrt{\frac{I_{\mathrm{flat}}(d)}{\eta d^3}} + V_{\mathrm{tech}} = \frac{d}{2\sqrt{5\eta}} + O(d^3/\sqrt{\eta}) + V_{\mathrm{tech}}$, and variational verification that flat boxcar filtering achieves $> 99.2\%$ of the unconstrained optimal continuous causal temporal filter $h^* \in L^2([-d/2, d/2])$ for $d \le 0.50$.
- **Theorem 2 (Exact Deconvolved Anisotropic Gaussian–Dawson Witness, Noise-Miscalibration Immunity, and Unconditional State-Independent Gain Robustness):** Using the exact bounded Dawson kernel $\psi(u) := 1 - \sqrt{2}\,u\,F_D(u/\sqrt{2}) \in [-0.28475, 1]$ sampled at randomized readout delays $\theta \in [0, \pi)$, we prove:
  1. **Exactness & Optimal Threshold:** Certifies lossy/thermal Fock states all the way to the fundamental quantum-noise threshold $V(\eta, S, d, V_{\mathrm{tech}}) < p - \frac{1}{2} - \bar{n}_{\mathrm{th}}$ (e.g., at `#2997`'s detector $V = 0.06779$, lowers the detectable Fock threshold from $p > 0.88$ to $p > 0.5678$, cuts `#2997`'s $p = 0.97$ sample count by **$56\times$** to $N = 3{,}521$ with full calibration budget, certifies realistic $p = 0.80$ in $25{,}547$ shots, $p = 0.75$ in $72{,}011$ shots, $p = 0.70$ in $413{,}737$ shots, thermal-Fock $(p=0.85, \bar{n}_{\mathrm{th}}=0.10)$ in $150{,}780$ shots, and decohered Schrödinger cat states $x_0 \in [2.0, 3.0]$ down to visibility $v = 0.5$ in $40{,}144$–$858{,}465$ shots at $V = 0.0678$, or $61{,}147$–$98{,}638$ shots at $V = 0.0256$).
  2. **Complete Immunity to Isotropic/Elliptic Noise-Variance Miscalibration:** For **every** positive classical Wigner function $W(x, p) \ge 0$ and **every** independent additive readout noise $(\eta_x, \eta_p)$ of **any** law on $\mathbb{R}^2$ (including **any** miscalibrated isotropic variance $V_{\mathrm{true}} \ge 0$, **any** positive semidefinite anisotropic covariance $\Sigma \succeq 0$, or **any** non-Gaussian additive technical noise), $\mathbb{E}[\widetilde{Z}] \ge 0$ holds **identically with zero false-positive bias**!
  3. **Unconditional State-Independent Calibration Bounds (Closing `#3341` Completely):** Because $\sup_{u \in \mathbb{R}} |\psi'(u)| \le 1.037800$, $\sup_{u \in \mathbb{R}} |u\psi'(u)| \le 1.044136$, $R_\psi \le 1.285586$, and $\sup_{u \in \mathbb{R}} |2\psi(u) + u\psi'(u)| = 2$ (certified in 30-digit `mpmath.iv` over all of $\mathbb{R}$), multiplicative gain error, additive offset error, phase distortion, non-elliptic variance ripple, and quantum anharmonic dilation error have explicit state-independent worst-case bounds valid for **every** probability distribution on $\mathbb{R}^2$—completely eliminating Titov's `#3341` large-$m$ gain loophole with zero prior range or moment assumptions!
- **Theorem 3 (Full Parametric Feasibility Region & Non-Asymptotic Finite-Sample Law):** Explicit analytic regions in $(\eta, S, d, V_{\mathrm{tech}}, N)$ certifying false-positive probability $\le \alpha = 0.01$ over all classical positive (including bimodal anharmonic-trap) Wigner functions and power $\ge 1 - \beta = 0.99$ across realistic Fock, thermal-Fock, and decohered cat states.
- **Theorem 4 (Discrete-Angle 7-Point Hexagonal Bochner SOS Protocol with Data-Adaptive Gain Penalty):** For apparatuses restricted to a small discrete set of angles (only 6 homodyne angles, 9 settings), we construct an exact rational hexagonal sum-of-squares kernel $K_{\mathrm{hex}}(x, p) \ge 0$ that certifies $p = 0.97$ in $N_{\mathrm{ideal}} = 4{,}990$ shots, $p = 0.90$ in $10{,}084$ shots, extends discrete-angle certification down to $p = 0.80$ ($63{,}767$ shots) and $p = 0.75$ ($1{,}083{,}258$ shots), and closes `#3341`'s gain loophole for periodic cosines via the bounded empirical penalty $\hat{\Delta}_{\mathrm{gain}} = \frac{1}{N}\sum_{i=1}^N \min(2, k\epsilon_g |Y_i|)$.

---

## 2. Finite-Window Optomechanical Readout Dynamics and Pulsed SQL (Theorem 1)

After non-Gaussian state preparation (e.g., in an anharmonic optical trap or inverted potential), the trap is switched to a calibrated harmonic analysis potential of frequency $\omega_m$. To sample the rotated quadrature $X_\theta := X\cos\theta + P\sin\theta$, the system evolves freely in the harmonic trap for a calibrated delay until the target quadrature aligns with position at the midpoint $u = 0$ of a linear position-measurement pulse of duration $d \in (0, 2\pi)$ (in radians).

### 2.1 Exact Linear Quantum Input–Output & Shot-Noise Recoil Transfer
During the readout window $u \in [-d/2, d/2]$, a linear continuous position probe with total integrated free momentum-kick variance $S > 0$ (diffusion rate $S/d$ per radian) and overall detection efficiency $\eta \in (0, 1]$ (product of dipole collection fraction, optical transmission, mode overlap, and photodetector quantum efficiency) obeys the standard linear Heisenberg–Langevin / homodyne input–output equations:
$$dX(u) = P(u)\, du, \qquad dP(u) = -X(u)\, du + \sqrt{\frac{S}{d}}\, dW_b(u), \qquad dY(u) = X(u)\, du + \sqrt{\frac{d}{4\eta S}}\, dW_m(u), \tag{2.1}$$
where $W_b, W_m$ are independent standard symmetrized vacuum Wiener processes (matching `#2997` and `#3341`). For any real temporal filter $h \in L^2([-d/2, d/2])$ satisfying the unbiased quadrature-extraction constraints
$$\int_{-d/2}^{d/2} h(v)\cos v\, dv = 1, \qquad \int_{-d/2}^{d/2} h(v)\sin v\, dv = 0, \tag{2.2}$$
variation of constants on (2.1) yields $X(v) = X(0)\cos v + P(0)\sin v + \sqrt{\frac{S}{d}} \int_{-d/2}^{v} \sin(v - u)\, dW_b(u)$ (for $v \ge -d/2$, wait: writing the exact Green's function from $u = 0$, the homogeneous evolution $X(0)\cos v + P(0)\sin v$ is perturbed by $\sqrt{\frac{S}{d}}\int_0^v \sin(v-u)\,dW_b(u)$ for $v>0$ and $-\sqrt{\frac{S}{d}}\int_v^0 \sin(v-u)\,dW_b(u)$ for $v<0$; shifting the reference time to $u = -d/2$ gives the identical Gaussian variance by causality!). Specifically, measuring from the start of the pulse $u \in [0, d]$ around midpoint $d/2$:
$$Y_{\mathrm{norm}} := \int_0^d h(v - d/2)\, dY(v) + \xi_e + \xi_r = X_\theta + \xi_{\mathrm{imp}} + \xi_{\mathrm{ba}} + \xi_e + \xi_r, \tag{2.3}$$
where $\xi_{\mathrm{imp}}, \xi_{\mathrm{ba}}, \xi_e, \xi_r$ are independent zero-mean Gaussian noise terms (independent of the initial mechanical state, so the Weyl characteristic function factorizes identically even for signed Wigner functions $W_\rho$!).

For the flat boxcar envelope $h_{\mathrm{flat}}(v) \equiv \frac{1}{a(d)\, d}$ with $a(d) := \frac{\sin(d/2)}{d/2}$, condition (2.2) holds identically, a momentum kick at $u \in [0, d]$ contributes with weight $\frac{1}{a(d) d}\int_u^d \sin(v - u)\, dv = \frac{1 - \cos(d - u)}{a(d) d}$, and the exact added Gaussian quadrature variance is (verified symbolically in Stage 0):
$$V_{\mathrm{flat}}(\eta, S, d, V_{\mathrm{tech}}) = \frac{1}{4\eta S\, a(d)^2} + \frac{S\, I_{\mathrm{flat}}(d)}{a(d)^2 d^3} + V_{\mathrm{tech}}, \qquad V_{\mathrm{tech}} := V_e + V_r, \tag{2.4}$$
where
$$I_{\mathrm{flat}}(d) := \int_0^d (1 - \cos u)^2\, du = \frac{3}{2} d - 2\sin d + \frac{1}{4}\sin(2d) = \frac{d^5}{20} - \frac{d^7}{168} + O(d^9). \tag{2.5}$$
Here $V_e$ is electronic readout noise referred to quadrature units and $V_r$ includes independent Gaussian momentum diffusion accumulated during the preliminary phase rotation (e.g., bath/recoil diffusion rate $D_p$ over rotation duration $l$ contributes $D_p \int_0^l \sin^2(l + d/2 - u)\, du$).

### 2.2 Exact Optimal Pulse Strength and Pulsed Standard Quantum Limit
Minimizing (2.4) over the pulse recoil strength $S > 0$ at fixed $(\eta, d)$ by AM–GM yields the unique global optimum and exact flat-pulse SQL (verified symbolically in Stage 0):
$$S_{\mathrm{opt}}(\eta, d) = \frac{1}{2\sqrt{\eta\, I_{\mathrm{flat}}(d)/d^3}} \approx \frac{\sqrt{5}}{d\sqrt{\eta}}, \qquad V_{\mathrm{SQL}}^{\mathrm{flat}}(\eta, d) = \frac{1}{a(d)^2}\sqrt{\frac{I_{\mathrm{flat}}(d)}{\eta\, d^3}} + V_{\mathrm{tech}} = \frac{d}{2\sqrt{5\eta}} + \frac{\sqrt{5}\, d^3}{420\sqrt{\eta}} + O\!\left(\frac{d^5}{\sqrt{\eta}}\right) + V_{\mathrm{tech}}. \tag{2.6}$$
In Stage 2, solving the exact Euler–Lagrange KKT optimality system over arbitrary continuous temporal filters $h \in \operatorname{span}\{1, t, \dots, t^{13}\}$ on $[-d/2, d/2]$ shows that the simple flat envelope achieves $99.39\%$ of the unconstrained variational SQL at $d = 0.05$, $99.38\%$ at $d = 0.10$, $99.37\%$ at $d = 0.20$, and $99.26\%$ at $d = 0.50$. Thus flat pulsed readout is practically optimal across the entire short-pulse regime, and reducing the pulse duration $d$ with $S = S_{\mathrm{opt}}(\eta, d)$ suppresses quantum added variance linearly as $O(d/\sqrt{\eta})$ for any $\eta > 0$.

---

## 3. Exact Deconvolved Anisotropic Gaussian–Dawson Witness (Theorem 2)

Choose a target phase-space center $(x_0, p_0) \in \mathbb{R}^2$ and smoothing widths $\sigma_x, \sigma_p > 0$ strictly exceeding the nominal detector noise variance:
$$\tau_x := \sqrt{\sigma_x^2 - V_{\mathrm{nom}}} > 0, \qquad \tau_p := \sqrt{\sigma_p^2 - V_{\mathrm{nom}}} > 0. \tag{3.1}$$
Define the strictly positive 2D Gaussian phase-space test kernel and its true expectation
$$K_{\sigma_x, \sigma_p}(x, p) := \exp\!\left(-\frac{(x - x_0)^2}{2\sigma_x^2} - \frac{(p - p_0)^2}{2\sigma_p^2}\right) > 0, \qquad B_{\sigma_x, \sigma_p}(\rho) := \iint_{\mathbb{R}^2} K_{\sigma_x, \sigma_p}(x, p)\, W_\rho(x, p)\, dx\, dp. \tag{3.2}$$
Every positive classical Wigner function $W(x, p) \ge 0$ (arbitrary bimodal, multimodal, heavy-tailed, or singular distributions in an anharmonic trap) satisfies $B_{\sigma_x, \sigma_p} \ge 0$ strictly.

### 3.1 Exact Importance-Sampled Single-Shot Estimator
Define the exact bounded Dawson witness function on $\mathbb{R}$ by
$$\psi(u) := \int_0^\infty s\, e^{-s^2/2}\cos(su)\, ds = 1 - \sqrt{2}\, u\, F_D\!\left(\frac{u}{\sqrt{2}}\right), \qquad F_D(z) := e^{-z^2}\int_0^z e^{t^2}\, dt. \tag{3.3}$$
On each independent experimental shot $i = 1, \dots, N$:
1. Draw $U_i \sim \mathrm{Unif}(0, 1)$ independently and set the homodyne readout angle
   $$\theta_i := \operatorname{atan2}\!\big(\tau_x \sin(\pi U_i),\; \tau_p \cos(\pi U_i)\big) \bmod \pi, \tag{3.4}$$
   which has exact probability density $q(\theta) = \frac{\tau_x \tau_p}{\pi(\tau_x^2\cos^2\theta + \tau_p^2\sin^2\theta)}$ on $[0, \pi)$ (verified symbolically in Stage 0; for isotropic $\sigma_x = \sigma_p = \sigma$, $\theta_i \sim \mathrm{Unif}[0, \pi)$).
2. Perform the calibrated pulsed homodyne measurement at phase $\theta_i$ to obtain $Y_i$, set $\tau(\theta_i) := \sqrt{\tau_x^2\cos^2\theta_i + \tau_p^2\sin^2\theta_i}$ and $y_0(\theta_i) := x_0\cos\theta_i + p_0\sin\theta_i$, and compute the single-shot statistic
   $$\widetilde{Z}_i := M\, \psi\!\left(\frac{Y_i - y_0(\theta_i)}{\tau(\theta_i)}\right), \qquad M := \frac{\sigma_x \sigma_p}{\tau_x \tau_p}. \tag{3.5}$$

### 3.2 Proof of Exactness, Noise-Miscalibration Immunity, and Uniform Calibration Bounds
*Proof of Theorem 2.*
1. **Exactness:** By 2D Fourier inversion of $K_{\sigma_x, \sigma_p}$, switching to polar wavevectors $(k_x, k_p) = (k\cos\theta, k\sin\theta)$, substituting $\mathbb{E}[\cos(k(Y - y_0(\theta))) \mid \theta] = e^{-\frac{V_{\mathrm{nom}}}{2} k^2} \mathrm{Re}[e^{-i k y_0(\theta)}\chi_\rho(k\cos\theta, k\sin\theta)]$, and applying Fubini's theorem (valid unconditionally for every probability distribution on $\mathbb{R}^2$ because $|k e^{-\frac{\tau(\theta)^2}{2} k^2}\cos(\cdot)| \le k e^{-\frac{\tau_{\min}^2}{2} k^2} \in L^1([0,\infty))$), we obtain
   $$\mathbb{E}[\widetilde{Z}] = \int_0^\pi q(\theta)\, M\, \tau(\theta)^2 \int_0^\infty k\, e^{-\frac{\tau(\theta)^2}{2} k^2}\, \mathbb{E}[\cos(k(Y - y_0(\theta))) \mid \theta]\, dk\, d\theta = \frac{\sigma_x \sigma_p}{\pi} \int_0^\pi d\theta \int_0^\infty k\, e^{-\frac{\sigma(\theta)^2}{2} k^2} \mathrm{Re}[e^{-ik y_0(\theta)}\chi_\rho]\, dk = B_{\sigma_x, \sigma_p}(\rho),$$
   because $q(\theta)\, M\, \tau(\theta)^2 = \frac{\tau_x \tau_p}{\pi \tau(\theta)^2} \cdot \frac{\sigma_x \sigma_p}{\tau_x \tau_p} \cdot \tau(\theta)^2 = \frac{\sigma_x \sigma_p}{\pi}$ cancels $\tau(\theta)^2$ identically!
2. **Unconditional Immunity to Isotropic/Elliptic Noise-Variance Miscalibration & Non-Gaussian Additive Noise:** Suppose the true state has a positive Wigner function $W \ge 0$, and the true detector adds ANY independent 2D additive noise $(\eta_x, \eta_p)$ projected as $\eta_\theta = \eta_x\cos\theta + \eta_p\sin\theta$ (in particular, ANY miscalibrated isotropic Gaussian noise $V_{\mathrm{true}} \ge 0$—whether $V_{\mathrm{true}} = 0$ or $V_{\mathrm{true}} \gg V_{\mathrm{nom}}$—or ANY anisotropic Gaussian covariance $\Sigma \succeq 0$, or ANY non-Gaussian independent additive noise!). Then the effective measured phase-space distribution is the positive convolution $W_{\mathrm{meas}} := W * P_{(\eta_x, \eta_p)} \ge 0$. Running the identity above with $V_{\mathrm{nom}}$ gives
   $$\mathbb{E}[\widetilde{Z}] = \frac{\sigma_x \sigma_p}{\tau_x \tau_p} \iint_{\mathbb{R}^2} K_{\tau_x, \tau_p}(x, p)\, W_{\mathrm{meas}}(x, p)\, dx\, dp \;\ge\; 0$$
   **identically**, because $\tau_x, \tau_p > 0$! Hence isotropic/elliptic noise-variance miscalibration introduces **zero** false-positive bias! (Only non-elliptic angle-dependent variance ripple $|\delta V(\theta)| \le \epsilon_{V,\mathrm{rip}}$ can shift the null, bounded below via $C_{\mathrm{var}} = 2$.)
3. **Global Boundedness and Uniform State-Independent Sensitivity Constants:** By the Fourier representation (3.3) and differentiation under the integral sign (verified symbolically in Stage 0 and certified over all $u \in (-\infty, +\infty)$ in 30-digit `mpmath.iv` in Stage 1 via order-10 interval Taylor ODE marching on $[0, 8\sqrt{2}]$ plus exact IBP tail bounds on $[8\sqrt{2}, \infty)$):
   - $\psi(u) \in [-0.2855852,\; 1]$ (minimum certified in $[-0.2855852, -0.2839139]$) for all $u \in \mathbb{R}$, hence exact span $R_\psi \in [1.2839139,\; 1.2855852]$ and single-shot span $R_Z = M R_\psi$;
   - $C_{\mathrm{off}} := \sup_{u \in \mathbb{R}} |\psi'(u)| \in [1.0353707,\; 1.0377994] < \sqrt{\pi/2}$;
   - $C_{\mathrm{gain}} := \sup_{u \in \mathbb{R}} |u \psi'(u)| \in [1.0407903,\; 1.0441356] < 4/e$;
   - $C_{\mathrm{var}} := \sup_{u \in \mathbb{R}} |2\psi(u) + u\psi'(u)| = 2$ (exact: $|2\psi(u) + u\psi'(u)| = |\int_0^\infty s^3 e^{-s^2/2}\cos(su)\, ds| \le \int_0^\infty s^3 e^{-s^2/2}\, ds = 2$, attained at $u = 0$).

   Consequently, for **every** probability distribution on $\mathbb{R}^2$ (with zero range or moment assumptions!), under simultaneous multiplicative gain error $|\delta_g| \le \epsilon_g < 1$, additive offset $|\delta_0| \le \epsilon_0$, non-rigid phase distortion $|\delta(\theta)| \le \epsilon_\theta$ and $|\delta'(\theta)| \le \epsilon_{\mathrm{rot}} < 1$, non-elliptic variance ripple $|\delta V(\theta)| \le \epsilon_{V,\mathrm{rip}} < \tau_{\min}^2$, and quantum channel dilation residual $\frac{1}{2}\|\mathcal{E}_{\mathrm{real}} - \mathcal{E}_{\mathrm{ideal}}\|_\diamond \le \epsilon_q$:
   - Gain + offset shift: writing $(1+\delta_g)Y - y_0 = (1+\delta_g)(Y - y_0) + \delta_g y_0$ and integrating $|\frac{d}{d\lambda}\psi(\lambda u)| \le C_{\mathrm{gain}}/\lambda$ from $1$ to $1+\delta_g$ gives $|\Delta_{\mathrm{gain+off}}| \le M\left[C_{\mathrm{gain}}\log\frac{1}{1-\epsilon_g} + C_{\mathrm{off}}\frac{\epsilon_0 + \epsilon_g |y_{0,\max}|}{\tau_{\min}}\right]$ uniformly for all $Y \in \mathbb{R}$!
   - Phase distortion + ripple + quantum dilation shift: noting $\max_{\theta \in [0,\pi)} \frac{|\sin(2\theta)|}{\tau_x^2\cos^2\theta + \tau_p^2\sin^2\theta} = \frac{1}{\tau_x \tau_p}$ by AM–GM, $|\Delta_{\mathrm{other}}| \le M\left[\frac{\epsilon_{V,\mathrm{rip}}}{\tau_{\min}^2 - \epsilon_{V,\mathrm{rip}}} + \frac{C_{\mathrm{off}}|y_{0,\max}|\epsilon_\theta}{\tau_{\min}} + \frac{|\sigma_x^2 - \sigma_p^2|\,\epsilon_\theta}{\tau_x \tau_p} + \frac{\epsilon_{\mathrm{rot}}}{1 - \epsilon_{\mathrm{rot}}} + R_\psi \epsilon_q\right]$.

   Summing yields the exact state-independent systematic bound $\Delta_{\mathrm{sys}}$ used in the decision rule below. $\square$

---

## 4. Decision Rule, Full Parametric Feasibility Region, and Realistic States (Theorem 3)

Fix confidence level $1 - \alpha$ (allocated as calibration failure $\alpha_{\mathrm{cal}} = \alpha/2$ and statistical error $\alpha_{\mathrm{stat}} = \alpha/2$; e.g., $\alpha = 0.01 \implies \alpha_{\mathrm{cal}} = \alpha_{\mathrm{stat}} = 0.005$) and fixed sample size $N$. Reject the classical-positivity null ($W \ge 0$) if and only if
$$\overline{Z}_N + \Delta_{\mathrm{sys}} + R_Z \sqrt{\frac{\log(1/\alpha_{\mathrm{stat}})}{2N}} \;<\; 0, \qquad \overline{Z}_N := \frac{1}{N}\sum_{i=1}^N \widetilde{Z}_i. \tag{4.1}$$
By one-sided Hoeffding's inequality on $\widetilde{Z}_i \in [-0.28475 M, M]$ (span $R_Z = M R_\psi$) plus the union bound over calibration failure, the false-certification probability is $\le \alpha$ for **every** positive classical Wigner function $W(x, p) \ge 0$. Conversely, for any quantum state $\rho$ with $B(\rho) < -2\Delta_{\mathrm{sys}}$, choosing
$$N \;\ge\; \frac{2 R_Z^2 \log(2/\alpha)}{\big(|B(\rho)| - 2\Delta_{\mathrm{sys}}\big)^2} \tag{4.2}$$
guarantees detection power $\ge 1 - \alpha$ (e.g., $99\%$ power at $99\%$ confidence for $\alpha = 0.01$, including calibration failure!).

### 4.1 Exact Closed-Form Detection Thresholds and Parametric Region
1. **Lossy & Thermal Fock States** $\rho_{p, \bar{n}_{\mathrm{th}}}$ (characteristic function $\chi(k) = (1 - \frac{p}{2} k^2) e^{-\frac{1 + 2\bar{n}_{\mathrm{th}}}{4} k^2}$, isotropic $\sigma_x = \sigma_p = \sigma$, center $(0, 0)$):
   $$B_\sigma(\rho_{p, \bar{n}_{\mathrm{th}}}) = \frac{4\sigma^2}{(1 + 2\bar{n}_{\mathrm{th}} + 2\sigma^2)^2}\left(\frac{1}{2} + \bar{n}_{\mathrm{th}} + \sigma^2 - p\right) \;<\; 0 \quad \Longleftrightarrow \quad \sigma^2 < p - \frac{1}{2} - \bar{n}_{\mathrm{th}}. \tag{4.3}$$
   Since $\sigma^2 > V(\eta, S, d, V_{\mathrm{tech}})$ is the sole requirement, the **exact necessary and sufficient detector feasibility condition** is
   $$V(\eta, S, d, V_{\mathrm{tech}}) \;<\; p - \frac{1}{2} - \bar{n}_{\mathrm{th}}, \qquad \text{i.e. at } S = S_{\mathrm{opt}}(\eta, d):\;\; \frac{1}{a(d)^2}\sqrt{\frac{I_{\mathrm{flat}}(d)}{\eta\, d^3}} + V_{\mathrm{tech}} \;<\; p - \frac{1}{2} - \bar{n}_{\mathrm{th}}. \tag{4.4}$$
2. **Decohered Even Schrödinger Cat States** $\rho_{\mathrm{cat}}(x_0, v, \bar{n}_{\mathrm{th}})$ (peaks at $x = \pm x_0 = \pm\sqrt{2}\alpha$, fringe visibility $v \in (0, 1]$, additive thermal phonons $\bar{n}_{\mathrm{th}}$), centered at the exact negative fringe $x_0^{\mathrm{ctr}} = 0$, $p_0 = \frac{2 A_p \pi}{x_0}$ where $A_x = \frac{\sigma_x^2}{2} + \frac{1}{4} + \frac{\bar{n}_{\mathrm{th}}}{2}$ and $A_p = \frac{\sigma_p^2}{2} + \frac{1}{4} + \frac{\bar{n}_{\mathrm{th}}}{2}$:
   $$B_{\sigma_x, \sigma_p} = \frac{\sigma_x \sigma_p}{2\sqrt{A_x A_p}(1 + e^{-x_0^2})}\left[\exp\!\left(-\frac{x_0^2}{4 A_x} - \frac{p_0^2}{4 A_p}\right) - v \exp\!\left(-x_0^2 + \frac{x_0^2 - p_0^2}{4 A_p}\right)\right]. \tag{4.5}$$

### 4.2 Certified Parametric Operating Region & Realistic State Tables (Stage 2)

#### A. Parametric Detector Operating Region ($V_{\mathrm{tech}} = 0.01$, $S = S_{\mathrm{opt}}(\eta, d)$)

| $\eta$ | $d = 0.03$ ($S^*$, $V$, $p_{\min}$) | $d = 0.05$ ($S^*$, $V$, $p_{\min}$) | $d = 0.10$ ($S^*$, $V$, $p_{\min}$) | $d = 0.20$ ($S^*$, $V$, $p_{\min}$) |
|---|---|---|---|---|
| $0.05$ | $333.4$, $0.0400$, $0.5400$ | $200.0$, $0.0600$, $0.5600$ | $100.1$, $0.1100$, $0.6100$ | $50.1$, $0.2102$, $0.7102$ |
| $0.10$ | $235.7$, $0.0312$, $0.5312$ | $141.4$, $0.0454$, $0.5454$ | $70.8$, $0.0807$, $0.5807$ | $35.4$, $0.1516$, $0.6516$ |
| $0.15$ | $192.5$, $0.0273$, $0.5273$ | $115.5$, $0.0389$, $0.5389$ | $57.8$, $0.0677$, $0.5677$ | $28.9$, $0.1256$, $0.6256$ |
| $0.24$ | $152.2$, $0.0237$, $0.5237$ | $91.3$, $0.0328$, $0.5328$ | $45.7$, $0.0557$, $0.5557$ | $22.9$, $0.1014$, $0.6014$ |
| $0.50$ | $105.4$, $0.0195$, $0.5195$ | $63.3$, $0.0258$, $0.5258$ | $31.6$, $0.0416$, $0.5416$ | $15.8$, $0.0733$, $0.5733$ |

#### B. Certified Realistic Fock + Thermal Table ($\eta = 0.15, S = 60, d = 0.10, V_{\mathrm{tech}} = 0.01 \implies V = 0.067790$; RF-referenced calibration contract $\epsilon_g = \epsilon_0 = \epsilon_q = 2\times 10^{-4}$, $\epsilon_\theta = \epsilon_{\mathrm{rot}} = 10^{-4}$, $\epsilon_{V,\mathrm{rip}} = 5\times 10^{-5}$; $\alpha = 0.01$, power $\ge 99\%$)

| State $(p, \bar{n}_{\mathrm{th}})$ | $\sigma^2$ | Certified $B_\sigma$ | Certified $\Delta_{\mathrm{sys}}$ | $R_Z$ | Certified $N_{99/99}$ |
|---|---|---|---|---|---|
| $(0.97, 0.00)$ (`#2997` benchmark) | $0.215$ | $-0.10724$ | $\le 0.00211$ | $\le 1.878$ | **$3{,}521$** ($56\times$ below `#2997`) |
| $(0.90, 0.00)$ | $0.195$ | $-0.08276$ | $\le 0.00236$ | $\le 1.971$ | **$6{,}759$** |
| $(0.80, 0.00)$ (`#2997` fails) | $0.165$ | $-0.05037$ | $\le 0.00296$ | $\le 2.182$ | **$25{,}547$** |
| $(0.75, 0.00)$ | $0.146$ | $-0.03638$ | $\le 0.00364$ | $\le 2.400$ | **$72{,}011$** |
| $(0.70, 0.00)$ | $0.128$ | $-0.02337$ | $\le 0.00477$ | $\le 2.733$ | **$413{,}737$** |
| $(0.85, 0.10)$ (thermal-Fock) | $0.148$ | $-0.02698$ | $\le 0.00355$ | $\le 2.372$ | **$150{,}780$** |
| $(0.90, 0.15)$ (thermal-Fock) | $0.149$ | $-0.02357$ | $\le 0.00351$ | $\le 2.359$ | **$214{,}912$** |
| $(1.00, 0.25)$ (heavy heating) | $0.150$ | $-0.01852$ | $\le 0.00346$ | $\le 2.346$ | **$433{,}997$** |

#### C. Certified Decohered Schrödinger Cat Table (Same Calibration Contract, $\alpha = 0.01$, Power $\ge 99\%$)

| Detector $V$ | Cat $(x_0, v, \bar{n}_{\mathrm{th}})$ | $(\sigma_x^2, \sigma_p^2)$ | Certified $B_{\sigma_x, \sigma_p}$ | Certified $\Delta_{\mathrm{sys}}$ | Certified $N_{99/99}$ |
|---|---|---|---|---|---|
| $0.0678$ ($\eta=0.15, d=0.10$) | $(2.0, 1.0, 0.00)$ | $(0.43, 0.124)$ | $-0.04621$ | $\le 0.00620$ | **$40{,}144$** |
| $0.0678$ | $(2.0, 0.7, 0.00)$ | $(0.33, 0.124)$ | $-0.02893$ | $\le 0.00631$ | **$182{,}970$** |
| $0.0678$ | $(2.5, 0.7, 0.00)$ | $(0.48, 0.110)$ | $-0.03400$ | $\le 0.00732$ | **$141{,}849$** |
| $0.0678$ | $(2.5, 0.5, 0.00)$ | $(0.43, 0.110)$ | $-0.02266$ | $\le 0.00736$ | **$858{,}465$** |
| $0.0678$ | $(2.5, 0.8, 0.05)$ | $(0.38, 0.116)$ | $-0.02105$ | $\le 0.00676$ | **$905{,}915$** |
| $0.0256$ ($\eta=0.20, d=0.045, S=110$) | $(2.5, 0.5, 0.00)$ | $(0.45, 0.062)$ | $-0.03128$ | $\le 0.00642$ | **$98{,}638$** |
| $0.0256$ | $(3.0, 0.6, 0.00)$ | $(0.70, 0.055)$ | $-0.03944$ | $\le 0.00751$ | **$61{,}147$** |

---

## 5. Discrete-Angle 7-Point Hexagonal Bochner SOS Witness & Data-Adaptive Gain Penalty (Theorem 4)

For experimental setups preferring a fixed discrete set of homodyne angles, define the explicit 7-point hexagonal wavevector set $\mathbf{q}_0 = (0, 0)$, $\mathbf{q}_j = r(\cos\frac{j\pi}{3}, \sin\frac{j\pi}{3})$ ($j = 1, \dots, 6$) with rational weights $a_0 = 1$, $a_j = +\frac{1}{2}$ ($r = 2.2$). Expanding $K_{\mathrm{hex}}(x, p) := \left|1 + \frac{1}{2}\sum_{j=1}^6 e^{i\mathbf{q}_j\cdot(x, p)}\right|^2 \ge 0$ produces an exact sum over **only 6 homodyne angles** (9 settings: three primary angles $\theta_a = a\pi/3$ at frequencies $k = r$ and $k = 2r$, and three bisector angles $\phi_a = (2a+1)\pi/6$ at $k = \sqrt{3}r$):
$$B_{\mathrm{hex}} = \frac{5}{2} + 3\sum_{a=0}^2 C_{\theta_a}(r) + \sum_{a=0}^2 C_{\phi_a}(\sqrt{3}r) + \frac{1}{2}\sum_{a=0}^2 C_{\theta_a}(2r) \;\ge\; 0 \quad \text{for all } W \ge 0. \tag{5.1}$$
At `#2997`'s detector ($V = 0.06779$), $B_{\mathrm{hex}}$ achieves $N_{\mathrm{ideal}} = 4{,}990$ shots at $p = 0.97$ ($B = -1.69627$), $10{,}084$ shots at $p = 0.90$ ($B = -1.19318$), $63{,}767$ shots at $p = 0.80$ ($B = -0.47447$, where `#2997` fails completely), and $1{,}083{,}258$ shots at $p = 0.75$ ($B = -0.11512$).

Furthermore, to close Titov's `#3341` large-$m$ gain loophole for **any** periodic cosine witness without range assumptions on the unknown state, observe the pointwise bound $|\cos(k(1+\delta_g) y) - \cos(k y)| \le \min(2,\; k \epsilon_g |y|) \in [0, 2]$ for all $|\delta_g| \le \epsilon_g$ and $y \in \mathbb{R}$. Because the protocol records the quadrature value $Y_i$ on every shot, augmenting the test statistic with the bounded **data-adaptive empirical gain penalty** $\hat{\Delta}_{\mathrm{gain}} = \frac{1}{N}\sum_{i=1}^N \min(2,\; k_i \epsilon_g |Y_i|)$ adds $+2$ automatically on Titov's $m = 1000$ adversarial state (blocking the false positive unconditionally) while adding only $O(k \epsilon_g) \sim 10^{-3}$ on localized quantum states!

---

## 6. Verification Summary

All six stages (Stages 0–5) of `verify_all.py` run offline with exit code `0`, verifying all symbolic identities, 30-digit `mpmath.iv` global Dawson constants on all of $\mathbb{R}$, variational temporal filter optimality, full parametric feasibility tables, 7-point hexagonal SOS certification, end-to-end deterministic Monte Carlo stress tests (classical bimodal cat-marginal null, Titov `#3341` $m = 1000$ gain-error attack, severe noise-variance miscalibration $V_{\mathrm{true}} \in \{0, 0.25\}$, and realistic lossy Fock $p = 0.80$ and decohered cat $x_0 = 2.5, v = 0.7$ certification), and negative controls.
