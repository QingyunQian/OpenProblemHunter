# PC-11833: Gain-Robust, Noise-Miscalibration-Immune Quantum Readout Protocol for Motional Wigner Negativity in Levitated Optomechanics

**Problem:** Physics Commons `PC-11833` ([openrsi.foundation/openrsi-physics/#commons/p/PC-11833](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11833))
**Contributors:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou)), Huai-Ming Yu (Independent researcher)

---

## 1. Scope of the design

This revises the pulsed witness of [#2997](https://github.com/OpenRSI-Foundation/physics-commons/issues/2997), taking account of [#3341](https://github.com/OpenRSI-Foundation/physics-commons/issues/3341). The SQL is a statement about a linear detector. Equation (4.4) is an ideal-width criterion. The statistical claims use the separate conditions in Section 4. The hexagonal protocol uses the weighted, clipped score in Section 5.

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
The optimal strength above concerns only a flat boxcar. Stage 2 uses quadrature and a numerical constrained quadratic solve at each of 40 logarithmically spaced strengths $\alpha=S\sqrt{\eta}\in[1/d,5/d]$ in the span of $1,x,\ldots,x^{13}$, $x=2t/d$. The smallest sampled quantum variances divided by the optimized flat quantum variance are 0.9939, 0.9938, 0.9937 and 0.9926 at $d=0.05,0.10,0.20,0.50$ respectively. These are grid values only. As the reviewer observed, at $d=0.50$ even a cubic between grid strengths does better. We reproduce a feasible example at $\alpha\simeq4.63221927$ with coefficients $(2.28580837,-0.26625987,-0.80118286,0.44429685)$ in increasing powers of $x$, giving 0.99252142 using the unrounded solve. Neither the polynomial space nor the strength grid certifies a continuous-filter optimum. The shot calculations use the specified flat protocol.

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

   Consequently, for **every** probability distribution on $\mathbb{R}^2$ (with zero range or moment assumptions!), under simultaneous multiplicative gain error $|\delta_g| \le \epsilon_g < 1$, additive offset $|\delta_0| \le \epsilon_0$, non-rigid phase distortion $|\delta(\theta)| \le \epsilon_\theta$ and $|\delta'(\theta)| \le \epsilon_{\mathrm{rot}} < 1$, non-elliptic variance ripple $|\delta V(\theta)| \le \epsilon_{V,\mathrm{rip}} < \tau_{\min}^2$, and the complete residual law contract below:
   - Gain + offset shift: writing $(1+\delta_g)Y - y_0 = (1+\delta_g)(Y - y_0) + \delta_g y_0$ and integrating $|\frac{d}{d\lambda}\psi(\lambda u)| \le C_{\mathrm{gain}}/\lambda$ from $1$ to $1+\delta_g$ gives $|\Delta_{\mathrm{gain+off}}| \le M\left[C_{\mathrm{gain}}\log\frac{1}{1-\epsilon_g} + C_{\mathrm{off}}\frac{\epsilon_0 + \epsilon_g |y_{0,\max}|}{\tau_{\min}}\right]$ uniformly for all $Y \in \mathbb{R}$!
   - Phase distortion, ripple and joint residual: noting $\max_{\theta \in [0,\pi)} \frac{|\sin(2\theta)|}{\tau_x^2\cos^2\theta + \tau_p^2\sin^2\theta} = \frac{1}{\tau_x \tau_p}$ by AM–GM, $|\Delta_{\mathrm{other}}| \le M\left[\frac{\epsilon_{V,\mathrm{rip}}}{\tau_{\min}^2 - \epsilon_{V,\mathrm{rip}}} + \frac{C_{\mathrm{off}}|y_{0,\max}|\epsilon_\theta}{\tau_{\min}} + \frac{|\sigma_x^2 - \sigma_p^2|\,\epsilon_\theta}{\tau_x \tau_p} + \frac{\epsilon_{\mathrm{rot}}}{1 - \epsilon_{\mathrm{rot}}} + R_\psi \epsilon_q\right]$.

### 3.3 Transport of the angle and residual law

**Phase geometry.** Use a lift $F(\theta)=\theta+\delta(\theta)$ with $\delta$ continuously differentiable and $\pi$-periodic, $|\delta|\le\epsilon_\theta$ and $|\delta'|\le\epsilon_{\rm rot}<1$. Thus $F$ is an orientation-preserving bijection modulo $\pi$. Evaluate the actual quadrature on the lift. If hardware reports $\phi=F(\theta)-k\pi\in[0,\pi)$, multiply its signed quadrature by $(-1)^k$ in the lifted convention, including the corresponding conversion of any offset. The nominal target $y_0$ is anti-periodic. The projection law at $\phi+\pi$ is the reflection of the one at $\phi$ for both a classical point and a quantum state. Since $\psi$ is even, the nominal integrated score is periodic with no endpoint term.

First remove gain and offset by the pointwise bound above. To remove a Gaussian variance ripple at fixed actual direction use (3.3) and the modulus-one bound on every quadrature characteristic function. With $e=\epsilon_{V,\mathrm{rip}}$, the absolute integral change divided by $M$ is bounded by
$\int_0^\infty s e^{-s^2/2}(e^{es^2/(2\tau_{\min}^2)}-1)\,ds=e/(\tau_{\min}^2-e)$.
The nominal outcome kernel now has the true direction $F(\theta)$ with the fixed Gaussian noise. Move the score center to $y_0(F(\theta))$ at cost at most $M C_{\rm off}\|(x_0,p_0)\|\epsilon_\theta/\tau_{\min}$.

For a fixed outcome minus that moved center, denoted $z$, put $H(t,z)=q(t)\psi(z/\tau(t))$. Differentiating using $q\propto\tau^{-2}$ gives
$$
 |\partial_t H|=|q'|\,|\psi(u)+u\psi'(u)/2|\le |q'|,\qquad u=z/\tau(t).
$$
In moving $H(\theta,z)$ to $H(F(\theta),z)$ hold $z$ fixed for each shot. For a fixed lifted $t$, the starting points whose paths cross $t$ lie between $F^{-1}(t)$ and $t$, of length at most $\epsilon_\theta$. Periodizing and applying Tonelli therefore costs at most
$$
 M\epsilon_\theta\int_0^\pi|q'|\,dt
 =M\epsilon_\theta\frac{2|\sigma_x^2-\sigma_p^2|}{\pi\tau_x\tau_p}.
$$
The last equality follows by monotonicity on the two quarter turns. This fits the conservative coefficient in Section 3.2. Finally insert the Jacobian $F'$ into the integral. The difference costs at most $M\epsilon_{\rm rot}\int q(F(\theta))d\theta\le M\epsilon_{\rm rot}/(1-\epsilon_{\rm rot})$. Changing variable now gives the nominal mean. None of these estimates differentiates a state density or requires bounded displacement.

**Complete residual contract.** For any input $s$, let $Q_s$ include the nominal draw $\theta\sim q$, the distorted direction, Gaussian ripple, gain and offset just analyzed, and the recorded outcome with the stipulated sign. Let $P_s$ be the actual joint law on requested setting and signed outcome. Use TV equal to the supremum over events. On the good calibration event we require
$$
 \sup_s {\rm TV}(P_s,Q_s)\le\epsilon_q,
$$
where the supremum includes every classical point, every mixture of such points and every allowed quantum input. Here are sufficient, independently checkable model assumptions. Bound the setting marginal error by $a$. For the actual setting marginal require an integrated conditional TV error at most $b$ uniformly over classical point inputs, and the same bound for quantum inputs. A uniform per-setting half-diamond error of at most $b$ for the quantum-to-record channel suffices on the quantum side by trace-distance contraction. For classical inputs a pointwise kernel bound suffices by convexity. A quantum channel estimate alone does not certify arbitrary classical points. Inserting the intermediate law with the actual marginal and modeled kernel gives TV at most $a+b$ by contraction and integration. Require $a+b\le\epsilon_q$ in each case. For example exact setting generation and a residual replacement channel of probability at most $\epsilon_q$ satisfy this contract even for arbitrary replacement outputs.

The residual mean cost is bounded by the score span $M R_\psi$ times $\epsilon_q$, already present **once** in Section 3.2. This compares the actual joint law to the calibrated distorted model. The comparison to the ideal mean uses the separate analytic terms above. The quoted counts use the whole $2\,10^{-4}$ allowance for this joint residual, with no additional sampling budget. They are conditional on meeting that combined limit. If a separate TV allowance $a_{\rm extra}$ is needed, increase $\Delta_{\rm sys}$ by $M R_\psi a_{\rm extra}$ before applying (4.2), and discard designs whose margin becomes nonpositive.

---

## 4. Conditional decision and power guarantees

Use independent fresh preparations and iid settings with parameters fixed before the data. The displayed count targets are conditional on a joint independent calibration contract. No apparatus-specific probability for meeting it has been measured here. On that event use Section 3's error bounds and assume an independent centered additive Gaussian readout with actual pre-gain variance within $\epsilon_{V,\mathrm{rip}}$ of $V_{\rm nom}$ at **each** phase, the signed lift and joint setting-and-outcome TV contract of Section 3.3, the stated gain and offset bounds, and the stated bound on phase-map distortion including its Jacobian. This is required for the claimed power against the tabulated states. General projected additive noise preserving the null need not preserve that power. For unit calibration success replace the calibration budget by zero in the error accounting. For unconditional 99% guarantees the joint calibration-failure probability must separately be shown at most 0.005.

The sufficient calibrated operating region for this rule requires a chosen width pair with $\min_i(\sigma_i^2-V_{\rm nom})=\tau_{\min}^2>\epsilon_{V,\mathrm{rip}}$, $B<0$, $|B|>2\Delta_{\rm sys}$, and the shot inequality (4.2). To avoid equality at a strict threshold use the next larger integer if the right side is integral. The direction-only threshold in (4.4) does not check any of these margins.

Fix confidence level $1 - \alpha$ (allocated as calibration failure $\alpha_{\mathrm{cal}} = \alpha/2$ and statistical error $\alpha_{\mathrm{stat}} = \alpha/2$; e.g., $\alpha = 0.01 \implies \alpha_{\mathrm{cal}} = \alpha_{\mathrm{stat}} = 0.005$) and fixed sample size $N$. Reject the classical-positivity null ($W \ge 0$) if and only if
$$\overline{Z}_N + \Delta_{\mathrm{sys}} + R_Z \sqrt{\frac{\log(1/\alpha_{\mathrm{stat}})}{2N}} \;<\; 0, \qquad \overline{Z}_N := \frac{1}{N}\sum_{i=1}^N \widetilde{Z}_i. \tag{4.1}$$
By one-sided Hoeffding's inequality on $\widetilde{Z}_i \in [-0.285586 M, M]$ (span $R_Z = M R_\psi$) plus the union bound over calibration failure, the false-certification probability is $\le \alpha$ for **every** positive classical Wigner function $W(x, p) \ge 0$. Conversely, for any quantum state $\rho$ with $B(\rho) < -2\Delta_{\mathrm{sys}}$, choosing
$$N \;\ge\; \frac{2 R_Z^2 \log(2/\alpha)}{\big(|B(\rho)| - 2\Delta_{\mathrm{sys}}\big)^2} \tag{4.2}$$
guarantees detection power $\ge 1 - \alpha$ (e.g., $99\%$ power at $99\%$ confidence for $\alpha = 0.01$, including calibration failure!).

### 4.1 Exact Closed-Form Detection Thresholds and Parametric Region
1. **Lossy & Thermal Fock States** $\rho_{p, \bar{n}_{\mathrm{th}}}$ (characteristic function $\chi(k) = (1 - \frac{p}{2} k^2) e^{-\frac{1 + 2\bar{n}_{\mathrm{th}}}{4} k^2}$, isotropic $\sigma_x = \sigma_p = \sigma$, center $(0, 0)$):
   $$B_\sigma(\rho_{p, \bar{n}_{\mathrm{th}}}) = \frac{4\sigma^2}{(1 + 2\bar{n}_{\mathrm{th}} + 2\sigma^2)^2}\left(\frac{1}{2} + \bar{n}_{\mathrm{th}} + \sigma^2 - p\right) \;<\; 0 \quad \Longleftrightarrow \quad \sigma^2 < p - \frac{1}{2} - \bar{n}_{\mathrm{th}}. \tag{4.3}$$
   For this centered isotropic witness with exactly known Gaussian noise, existence of a width giving negative ideal mean requires and is implied by
   $$V(\eta, S, d, V_{\mathrm{tech}}) \;<\; p - \frac{1}{2} - \bar{n}_{\mathrm{th}}, \qquad \text{i.e. at } S = S_{\mathrm{opt}}(\eta, d):\;\; \frac{1}{a(d)^2}\sqrt{\frac{I_{\mathrm{flat}}(d)}{\eta\, d^3}} + V_{\mathrm{tech}} \;<\; p - \frac{1}{2} - \bar{n}_{\mathrm{th}}. \tag{4.4}$$
2. **Decohered Even Schrödinger Cat States** $\rho_{\mathrm{cat}}(x_0, v, \bar{n}_{\mathrm{th}})$ (peaks at $x = \pm x_0 = \pm\sqrt{2}\alpha$, fringe visibility $v \in (0, 1]$, additive thermal phonons $\bar{n}_{\mathrm{th}}$), centered at the exact negative fringe $x_0^{\mathrm{ctr}} = 0$, $p_0 = \frac{2 A_p \pi}{x_0}$ where $A_x = \frac{\sigma_x^2}{2} + \frac{1}{4} + \frac{\bar{n}_{\mathrm{th}}}{2}$ and $A_p = \frac{\sigma_p^2}{2} + \frac{1}{4} + \frac{\bar{n}_{\mathrm{th}}}{2}$:
   $$B_{\sigma_x, \sigma_p} = \frac{\sigma_x \sigma_p}{2\sqrt{A_x A_p}(1 + v e^{-x_0^2})}\left[\exp\!\left(-\frac{x_0^2}{4 A_x} - \frac{p_0^2}{4 A_p}\right) - v \exp\!\left(-x_0^2 + \frac{x_0^2 - p_0^2}{4 A_p}\right)\right]. \tag{4.5}$$

**Definition of the state in (4.5).** Put $\alpha=x_0/\sqrt{2}$ real. Before thermal displacement the density matrix is
$$
\frac{|\alpha\rangle\langle\alpha|+|-\alpha\rangle\langle-\alpha|
+v(|\alpha\rangle\langle-\alpha|+|-\alpha\rangle\langle\alpha|)}
{2(1+v e^{-x_0^2})}.
$$
The coefficient matrix has eigenvalues proportional to $1\pm v$ and the overlap is $e^{-x_0^2}$. Then apply independent centered random Gaussian displacements with variance $\bar n_{\rm th}$ per quadrature. Stage 0 checks the trace and integral, Stage 2 uses the same denominator and Stage 4 rejection-samples the normalized marginal before adding detector noise. The zero-visibility control uses denominator one after grouping the two equally weighted peaks.

### 4.2 Ideal width table and conditional shot targets

In the following tables the decimal means and errors are rounded for display. Use the interval results in the program for shot counts. In the last two cat rows the faster design takes $V_{\rm tech}=0.005$.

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
| $0.0678$ | $(2.0, 0.7, 0.00)$ | $(0.33, 0.124)$ | $-0.02908$ | $\le 0.00631$ | **$179{,}497$** |
| $0.0678$ | $(2.5, 0.7, 0.00)$ | $(0.48, 0.110)$ | $-0.03402$ | $\le 0.00732$ | **$141{,}561$** |
| $0.0678$ | $(2.5, 0.5, 0.00)$ | $(0.43, 0.110)$ | $-0.02268$ | $\le 0.00736$ | **$853{,}762$** |
| $0.0678$ | $(2.5, 0.8, 0.05)$ | $(0.38, 0.116)$ | $-0.02106$ | $\le 0.00676$ | **$903{,}964$** |
| $0.0256$ ($\eta=0.20, d=0.045, S=110$) | $(2.5, 0.5, 0.00)$ | $(0.45, 0.062)$ | $-0.03131$ | $\le 0.00642$ | **$98{,}316$** |
| $0.0256$ | $(3.0, 0.6, 0.00)$ | $(0.70, 0.055)$ | $-0.03944$ | $\le 0.00751$ | **$61{,}137$** |

---

## 5. Discrete-Angle 7-Point Hexagonal Bochner SOS Witness & Data-Adaptive Gain Penalty (Theorem 4)

For experimental setups preferring a fixed discrete set of homodyne angles, define the explicit 7-point hexagonal wavevector set $\mathbf{q}_0 = (0, 0)$, $\mathbf{q}_j = r(\cos\frac{j\pi}{3}, \sin\frac{j\pi}{3})$ ($j = 1, \dots, 6$) with rational weights $a_0 = 1$, $a_j = +\frac{1}{2}$ ($r = 2.2$). Expanding $K_{\mathrm{hex}}(x, p) := \left|1 + \frac{1}{2}\sum_{j=1}^6 e^{i\mathbf{q}_j\cdot(x, p)}\right|^2 \ge 0$ produces an exact sum over **only 6 homodyne angles** (9 settings: three primary angles $\theta_a = a\pi/3$ at frequencies $k = r$ and $k = 2r$, and three bisector angles $\phi_a = (2a+1)\pi/6$ at $k = \sqrt{3}r$):
$$B_{\mathrm{hex}} = \frac{5}{2} + 3\sum_{a=0}^2 C_{\theta_a}(r) + \sum_{a=0}^2 C_{\phi_a}(\sqrt{3}r) + \frac{1}{2}\sum_{a=0}^2 C_{\theta_a}(2r) \;\ge\; 0 \quad \text{for all } W \ge 0. \tag{5.1}$$
At `#2997`'s detector ($V = 0.06779$), $B_{\mathrm{hex}}$ achieves $N_{\mathrm{ideal}} = 4{,}990$ shots at $p = 0.97$ ($B = -1.69627$), $10{,}084$ shots at $p = 0.90$ ($B = -1.19318$), $63{,}767$ shots at $p = 0.80$ ($B = -0.47447$, where `#2997` fails completely), and $1{,}083{,}258$ shots at $p = 0.75$ ($B = -0.11512$).

**Recorded gain and a bounded statistic.** Index the nine terms in (5.1) by $j$, with coefficients $c_j=3,1,1/2$ according to the corresponding band. Here assume exact angles, known independent pre-gain Gaussian noise variance $V$, and no offset. Put $w_j=c_j e^{Vk_j^2/2}$ and $L=\sum w_j$. Draw a setting with probability $\pi_j=w_j/L$. If $X$ is its noisy pre-gain outcome and the recorded value is $Y=(1+\delta_j)X$ with $|\delta_j|\le\epsilon_g<1$, use
$$
 p_j(Y)=\min\{2, |k_j Y|\epsilon_g/(1-\epsilon_g)\},\qquad
 Z=5/2+\frac{w_j}{\pi_j}\min\{1,\cos(k_jY)+p_j(Y)\}.
$$
Indeed $|Y-X|\le |Y|\epsilon_g/(1-\epsilon_g)$. Before clipping the penalty carries the full coefficient $w_j/\pi_j$. Clipping at one preserves domination of the ideal cosine. The ideal mean after known-noise deconvolution is (5.1) and the score span is at most $2L$. For independent trials reject only if $\bar Z+2L\sqrt{\log(1/\alpha_{\rm stat})/(2N)}<0$. Hoeffding controls the null without any range assumption on $X$. An independent failure allowance for the calibration contract is added to the error probability.

Power requires a separate margin. The increase in the mean is at most $D=2\sum_j w_j\,\mathbb E[p_j(Y)\mid j]$. If an alternative supplies a prior upper bound $D_0$ for this quantity, use (4.2) with span $2L$ and denominator $(|B_{\rm hex}|-D_0)^2$ for $B_{\rm hex}<-D_0$. The ideal counts above assume zero gain error. The observed penalty alone is not an a priori power bound.

**Regression.** Take a positive point mass at $((4m+1)\pi/r,0)$ with $m=1000$. Its ideal hexagonal score is zero. Multiply only the $\pi/3$ readout by $1+1/(4m+1)$ at both frequencies. Without readout noise the unguarded mean becomes $-2$. With $V=0.06779$ before the gain and nominal deconvolution it is approximately $-1.999918$. [The phase-specific check](hex_guard.py) computes both expectations and tests the pointwise comparison in all nine settings. The proof of domination holds for every recorded value.

## 6. Reproduction

Run **python3 -B verify_all.py** with the companion file **hex_guard.py**. See [the revised output](verification_output.txt). Monte Carlo examples exercise the implementation. Calibration coverage is an external assumption.
