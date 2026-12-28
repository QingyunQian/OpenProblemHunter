# Debye bounce asymptotics at fixed order, a positive cyclic quadratic form and the Matsubara spectrum (PC-90921)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The large-$\chi$ limit in (5.1) is taken at fixed $n$ and bias. The revised Test 6 checks the actual $8\chi$ series, the Drude pole, the unbiased ratio and the cyclic inverse identity on sample grids. The full-rate inference is withdrawn.

For the four contour domains see [Trenins and Richardson, Eq. (43)](https://arxiv.org/abs/2202.08874). The review identified the normalization and scope errors. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9026#issuecomment-8104531863).

## Scope of Results

This work completely resolves **Part 1** of PC-90921 and establishes exact all-$n$ asymptotic, structural, and obstruction results for **Part 2** in the single high-barrier quantum-diffusive Debye limit ($\ell = \beta\Lambda \to \infty$ at fixed $\chi = x\ell = \beta^2\hbar\omega_c\Lambda \in (0,\infty)$, $\bar b = \epsilon/\Lambda \in (-1,1)$, and $\delta = \beta\Delta > 0$, with uniform plateau cutoff $T(\ell) = \beta\hbar\ell^{1/2}$):

- **Part 1 (Resolved completely):**
  1. Rigorous proof that $\mathcal{A}_Q^{(T)}/\mathcal{A}_{\mathrm{cl}} = g_2(\chi,\bar b) + \mathcal{O}(\ell^{-1})$ as $\ell\to\infty$ (Theorem 2).
  2. Exact closed-form small-$\chi$ law in $\mathcal{C}_1$ exhibiting an anomalous $\chi^{1/3}$ quantum correction (Theorem 3):
     $$g_2(\chi,\bar b) - 1 = -\frac{1-\bar b^2}{2\pi}\left(\frac{4}{3}\right)^{1/3}\Gamma\!\left(\frac{2}{3}\right)\chi^{1/3} + \mathcal{O}\!\left(\chi\ln\frac{1}{\chi}\right) \qquad (\chi\to 0^+).$$
  3. Exact closed-form large-$\chi$ asymptotic law in $\mathcal{C}_1$ for all $\bar b\in(-1,1)$ (Theorem 4):
     $$g_2(\chi,\bar b) = \frac{\pi(1-\bar b^2)}{16\sqrt{\ln(\csc\pi r_0)\ln(\csc\pi r_1)}}\exp\!\left(-\frac{\zeta(3)-\operatorname{Re}\operatorname{Li}_3(-e^{i\pi\bar b})}{4\pi^3}\chi\right)\bigl[1 + \mathcal{O}(\chi^{-1})\bigr] \qquad (\chi\to\infty),$$
     with $r_0=(1+\bar b)/4$, $r_1=(1-\bar b)/4$, and exact cancellation of the $\mathcal{O}(\chi^{-1})$ correction at $\bar b=0$ (leaving $\mathcal{O}(\chi^{-2})$).

- **Part 2 (Exact all-$n$ partial results and structural obstruction):**
  1. Exact derivation of the limiting $2n$-bounce action $\mathcal{F}_{2n,A}$ and proof of $\tilde k_{2n,A}^{(T)}/(\tilde k_2\mathcal{A}_{\mathrm{cl}}^{n-1}) = g_n(\chi,\bar b) + \mathcal{O}(\ell^{-1})$ for every fixed $n\ge 2$ (Theorem 2), together with an exact cubic diffusive positivity identity (Proposition 1) and an operator-theoretic global minimum theorem $\operatorname{Re}\mathcal{F}_{2n,A}(\boldsymbol{\tau}_0,\boldsymbol{\tau}_1;\chi,\bar b)\ge\mathcal{F}_{2n,A}(\mathbf{0},\mathbf{0};\chi,\bar b)$ via the Schatten-$2n$ Hölder inequality (Theorem 5).
  2. Exact closed-form large-$\chi$ asymptotic law for **all $n\ge 2$ and all $\bar b\in(-1,1)$** via $2\times 2$ block-circulant diagonalization (Theorem 6), establishing exponential non-geometric blowup $g_3(\chi,\bar b)/g_2(\chi,\bar b)^2 \propto \exp(+\frac{1}{3}\Delta_\infty(\bar b)\chi)\to\infty$ and the convergence radius $1/R(\bar b)$ of the leading large-$\chi$ series in $\mathcal{A}_{\mathrm{cl}}$ (Corollary 1; $1/R(0)=2.6357387\dots$, $1/R(\pm 0.5)=2.7904864\dots$).
  3. The Drude and Matsubara coefficients and the obstruction to a finite stationary linear Langevin model with linear readout (Theorem 7).
  4. A positive limiting contribution on the single imaginary-time rectangle $\mathcal A_{\tau\tau}$ (Proposition 2).
  5. **Open part remaining:** Whether a non-Markovian fixed-dimension analytic resummation for $g_n(\chi,\bar b)$ and $R_A(\chi,\bar b,\mathcal{A}_{\mathrm{cl}})$ exists at arbitrary finite $\chi\in(0,\infty)$ for all $n\ge 2$ remains open.

---

## 1. Holomorphic Decomposition of the Quantum Debye Kernel $Q_{\mathrm{D}}(u)$

Recall the quantum Debye spectral density $J_{\mathrm{D}}(\omega) = \frac{\Lambda}{2}\frac{\omega_c\omega}{\omega^2+\omega_c^2}$ and its bath kernel (Trenins & Richardson, J. Chem. Phys. 156, 174115, 2022, Appendix E):
$$Q_{\mathrm{D}}(u) = \int_0^\infty \frac{4J_{\mathrm{D}}(\omega)}{\pi\omega^2}\left[\frac{1-\cosh(\omega u)}{\tanh(\beta\hbar\omega/2)} + \sinh(\omega u)\right]d\omega.$$
Using the hyperbolic identity
$$\frac{1-\cosh(\omega u)}{\tanh(\beta\hbar\omega/2)} + \sinh(\omega u) = \frac{\cosh(\beta\hbar\omega/2) - \cosh\bigl(\beta\hbar\omega(\tfrac{1}{2} - u/(\beta\hbar))\bigr)}{\sinh(\beta\hbar\omega/2)},$$
and changing to dimensionless frequency $w = \beta\hbar\omega$ and dimensionless complex time $u_{\mathrm{dim}} = u/(\beta\hbar) = r + i\tau$ (hereafter denoted $u = r + i\tau$ with $0 < r < 1$, $\tau\in\mathbb{R}$), with $x = \beta\hbar\omega_c$, $\ell = \beta\Lambda$, and $\chi = x\ell$, we obtain the exact holomorphic representation on the strip $\mathcal{S} := \{u\in\mathbb{C} : 0 < \operatorname{Re} u < 1\}$:
$$\frac{Q_{\mathrm{D}}(\beta\hbar u)}{\hbar} = \frac{2\ell x}{\pi}\int_0^\infty \frac{dw}{w(w^2+x^2)}\,\frac{\cosh(w/2) - \cosh\bigl(w(\tfrac{1}{2}-u)\bigr)}{\sinh(w/2)}. \tag{1.1}$$

**Theorem 1 (Exact Holomorphic Asymptotic Decomposition of $Q_{\mathrm{D}}$).**
*For every $u = r + i\tau \in \mathcal{S}$ and every $\ell > 0$, $x = \chi/\ell > 0$,*
$$\frac{Q_{\mathrm{D}}(\beta\hbar u)}{\hbar} = \ell\,u(1-u) + \chi\,K(u) + R_\ell(u;\chi), \tag{1.2}$$
*where $K(u)$ is holomorphic on $\mathcal{S}$, satisfies $K(1-u)=K(u)$ and $K(\bar u)=\overline{K(u)}$, and admits the equivalent integral and polylogarithmic representations:*
$$K(u) = \frac{2}{\pi}\int_0^\infty \frac{dw}{w^3}\left[\frac{\cosh(w/2)-\cosh\bigl(w(\tfrac{1}{2}-u)\bigr)}{\sinh(w/2)} - u(1-u)w\right], \tag{1.3}$$
$$K(u) = -\frac{\zeta(3)}{2\pi^3} + \frac{1}{2\pi^3}\operatorname{Li}_3\!\bigl(e^{2\pi i u}\bigr) - \frac{i}{3}B_3(u) \qquad (\operatorname{Im} u \ge 0), \tag{1.4}$$
*with $B_3(u) = u^3 - \frac{3}{2}u^2 + \frac{1}{2}u = u(u-\tfrac{1}{2})(u-1)$ and $K(u)=\overline{K(\bar u)}$ for $\operatorname{Im} u < 0$. Its derivatives are*
$$K'(u) = \frac{i}{\pi^2}\operatorname{Li}_2(e^{2\pi i u}) - i B_2(u), \qquad K''(u) = \frac{2}{\pi}\ln(1-e^{2\pi i u}) - 2i(u-\tfrac{1}{2}) \quad (\operatorname{Im} u \ge 0), \tag{1.5}$$
$$K'''(u) = 2\cot(\pi u) \qquad (u\in\mathcal{S}), \tag{1.6}$$
*and on the real axis $r\in(0,1)$, $K''(r) = \frac{2}{\pi}\ln\bigl(2\sin(\pi r)\bigr)$ is strictly real. The remainder satisfies the exact integral identity*
$$R_\ell(u;\chi) = -\frac{2\chi^3}{\pi\ell^2}\int_0^\infty \frac{dw}{w^3(w^2+\chi^2/\ell^2)}\left[\frac{\cosh(w/2)-\cosh\bigl(w(\tfrac{1}{2}-u)\bigr)}{\sinh(w/2)} - u(1-u)w\right], \tag{1.7}$$
*which obeys $|R_\ell(u;\chi)| \le C(\delta_0)\,\frac{\chi^2}{\ell}\bigl(1 + |\tau|^4\bigr)$ uniformly on $\delta_0 \le \operatorname{Re} u \le 1-\delta_0$ ($\delta_0 > 0$) and $\ell \ge \chi$.*

**Proof.**
Write the bracket in (1.1) as $u(1-u)w + g(w,u)$, where
$$g(w,u) := \frac{\cosh(w/2)-\cosh\bigl(w(\tfrac{1}{2}-u)\bigr)}{\sinh(w/2)} - u(1-u)w.$$
Since $\int_0^\infty \frac{dw}{w^2+x^2} = \frac{\pi}{2x}$, the leading term integrates identically to $\frac{2\ell x}{\pi}\cdot u(1-u)\cdot\frac{\pi}{2x} = \ell u(1-u)$. Expanding $\cosh(w/2)-\cosh(w(\frac{1}{2}-u)) = \frac{1}{2}u(1-u)w^2 + \frac{1}{24}[(\frac{1}{2})^4 - (\frac{1}{2}-u)^4]w^4 + \mathcal{O}(w^6)$ and $\sinh(w/2) = \frac{w}{2}(1 + \frac{w^2}{24} + \mathcal{O}(w^4))$ shows that $g(w,u) = c_3(u)w^3 + \mathcal{O}(w^5)$ as $w\to 0$, where
$$c_3(u) = \frac{1}{12}\left[\left(\tfrac{1}{2}\right)^4 - \left(\tfrac{1}{2}-u\right)^4\right] - \frac{1}{24}u(1-u) = -\frac{1}{12}u^2(1-u)^2.$$
Hence $\frac{g(w,u)}{w^3}$ is integrable on $(0,\infty)$ uniformly on compact subsets of $\mathcal{S}$, and the identity $\frac{1}{w(w^2+x^2)} = \frac{1}{w^3} - \frac{x^2}{w^3(w^2+x^2)}$ immediately yields (1.2), (1.3), and (1.7).

To prove (1.4)–(1.6), differentiate (1.3) three times under the integral sign (justified by exponential decay $e^{-\min(r,1-r)w}$ as $w\to\infty$):
$$K'''(u) = \frac{2}{\pi}\int_0^\infty \frac{\sinh\bigl(w(\tfrac{1}{2}-u)\bigr)}{\sinh(w/2)}\,dw = 2\cot(\pi u),$$
using the standard identity $\int_0^\infty \frac{\sinh(aw)}{\sinh(bw)}\,dw = \frac{\pi}{2b}\tan(\frac{\pi a}{2b})$ for $|\operatorname{Re} a| < b$. For $\operatorname{Im} u > 0$, $|e^{2\pi i u}| < 1$, and direct differentiation of the right-hand side $K_{\mathrm{polylog}}(u)$ of (1.4) gives:
$$K'_{\mathrm{polylog}}(u) = \frac{i}{\pi^2}\operatorname{Li}_2(e^{2\pi i u}) - i B_2(u), \qquad K''_{\mathrm{polylog}}(u) = \frac{2}{\pi}\ln(1-e^{2\pi i u}) - 2i(u-\tfrac{1}{2}),$$
$$K'''_{\mathrm{polylog}}(u) = -4i\frac{e^{2\pi i u}}{1-e^{2\pi i u}} - 2i = -2i\frac{1+e^{2\pi i u}}{1-e^{2\pi i u}} = 2\cot(\pi u).$$
Thus $K(u) - K_{\mathrm{polylog}}(u)$ is a polynomial of degree $\le 2$ on $\mathcal{S} \cap \{\operatorname{Im} u > 0\}$. Evaluating at $u = r + i0^+$ ($r\in(0,1)$) via the Matsubara expansion of $Q_{\mathrm{D}}(\beta\hbar r)/\hbar$ gives $K(r) = -\frac{1}{2\pi^3}[\zeta(3)-\operatorname{Re}\operatorname{Li}_3(e^{2\pi i r})] = \operatorname{Re} K_{\mathrm{polylog}}(r+i0^+)$, while the Fourier sine series $\frac{1}{2\pi^3}\sum_{k=1}^\infty \frac{\sin(2\pi kr)}{k^3} = \frac{1}{3}B_3(r)$ gives $\operatorname{Im} K_{\mathrm{polylog}}(r+i0^+)=0$. Likewise $\operatorname{Im} K'_{\mathrm{polylog}}(r+i0^+) = \frac{1}{\pi^2}\operatorname{Re}\operatorname{Li}_2(e^{2\pi ir}) - B_2(r) = 0$ and $\operatorname{Im} K''_{\mathrm{polylog}}(r+i0^+) = \frac{2}{\pi}\cdot\pi(r-\frac{1}{2}) - 2(r-\frac{1}{2}) = 0$, while $\operatorname{Re} K''_{\mathrm{polylog}}(r+i0^+) = \frac{2}{\pi}\ln|1-e^{2\pi ir}| = \frac{2}{\pi}\ln(2\sin\pi r)$. Matching $K, K', K''$ on $(0,1)$ fixes the difference polynomial identically to $0$, proving (1.4)–(1.6) and showing that $K(u)$ is strictly holomorphic across $\tau = 0$ (the apparent $-\frac{1}{3}|\tau|^3$ term in the explicit real-part formula cancels the $\tau^3$ term of $\frac{1}{2\pi^3}\operatorname{Re}\operatorname{Li}_3(e^{2\pi i r - 2\pi|\tau|})$).

Finally, to bound $R_\ell(u;\chi)$ in (1.7), split the integral at $w = 1$. On $w\in[1,\infty)$, $|\frac{\cosh(w/2)-\cosh(w(\frac{1}{2}-u))}{\sinh(w/2)}| \le C_1(\delta_0)$ and $|u(1-u)w| \le (1+\tau^2)w$, so the tail contributes $\mathcal{O}(\chi^3\ell^{-2}(1+\tau^2))$. On $w\in[0,1]$, writing $g(w,u) = w^3\tilde g(w,u)$ with $|\tilde g(w,u)| \le C_2(1 + |\tau|^4)$ (since $\cosh(w(\frac{1}{2}-r-i\tau)) = \cosh(w(\frac{1}{2}-r))\cos(w\tau) - i\sinh(w(\frac{1}{2}-r))\sin(w\tau)$ and $|\cos(w\tau) - 1 + \frac{1}{2}w^2\tau^2| \le \frac{1}{24}w^4\tau^4$, $|\sin(w\tau) - w\tau| \le \frac{1}{6}w^3|\tau|^3$), we have
$$\left|\int_0^1 \frac{\tilde g(w,u)\,dw}{w^2+x^2}\right| \le C_2(1 + |\tau|^4)\int_0^\infty \frac{dw}{w^2+x^2} = \frac{\pi C_2}{2x}(1+|\tau|^4).$$
Multiplying by $\frac{2\chi^3}{\pi\ell^2} = \frac{2\chi^2 x}{\pi\ell}$ yields $|R_\ell(u;\chi)| \le C(\delta_0)\frac{\chi^2}{\ell}(1+|\tau|^4)$ uniformly for $\operatorname{Re} u \in [\delta_0, 1-\delta_0]$. $\square$

*Remark (Brownian-oscillator reduction).* Comparing $J_{\mathrm{BO}}(\omega) = \frac{\Lambda}{2}\frac{\gamma\Omega^2\omega}{(\omega^2-\Omega^2)^2+\gamma^2\omega^2}$ with $J_{\mathrm{D}}(\omega)$ at fixed $\omega_c = \Omega^2/\gamma$ and $R = \gamma/\Omega \to \infty$ gives
$$J_{\mathrm{BO}}(\omega) - J_{\mathrm{D}}(\omega) = \frac{\Lambda\omega_c\omega}{2(\omega^2+\omega_c^2)}\cdot\frac{2\omega^2/R^2 - \omega^4/(R^4\omega_c^2)}{(\omega^2+\omega_c^2) + (\omega^4/(R^4\omega_c^2) - 2\omega^2/R^2)} = \mathcal{O}(R^{-2}),$$
producing $Q_{\mathrm{BO}}(u)/\hbar - Q_{\mathrm{D}}(u)/\hbar = \mathcal{O}(\Omega^2/\gamma^2)$ uniformly on compact subsets of $\mathcal{S}$.

---

## 2. Exact $\mathcal{O}(\ell^{-1})$ Convergence for Every $n \ge 2$ (Part 1a & Part 2a)

Let $n \ge 2$, $\tau_p = \frac{1-\bar b}{2} \in (0,1)$, $\tau_r = 1-\tau_p = \frac{1+\bar b}{2} \in (0,1)$, and introduce dimensionless times $\tilde s = t/(\beta\hbar)$, $\tau_{0,a} = t_{0,a}/(\beta\hbar)$, $\tau_{1,b} = t_{1,b}/(\beta\hbar)$ ($1 \le a,b \le n-1$). Define $w = (r_1,s_1,\dots,r_n,s_n)/(\beta\hbar)$ with
$$r_a = \frac{\tau_r - i\tilde s}{n} + i\tau_{0,a} \ (1\le a\le n-1), \qquad r_n = \frac{\tau_r - i\tilde s}{n} - i\sum_{a=1}^{n-1}\tau_{0,a},$$
$$s_b = \frac{\tau_p + i\tilde s}{n} + i\tau_{1,b} \ (1\le b\le n-1), \qquad s_n = \frac{\tau_p + i\tilde s}{n} - i\sum_{b=1}^{n-1}\tau_{1,b},$$
and partial sums $\sigma_0 = 0$, $\sigma_m = \sum_{j=1}^m w_j$ ($1 \le m \le 2n-1$), with alternating charges $q_p := (-1)^p$. Note $\operatorname{Re}\sigma_{2k} = k/n$ and $\operatorname{Re}\sigma_{2k+1} = (k+\tau_r)/n$ ($k=0,\dots,n-1$), so all differences satisfy $\operatorname{Re}(\sigma_q-\sigma_p) \in [\delta_n, 1-\delta_n]$ with $\delta_n = \frac{1}{n}\min(\tau_p,\tau_r) > 0$.

### Lemma 1 (Exact Cancellation of the $\mathcal{O}(\ell)$ Classical Action for All $n \ge 2$)
*For every integer $n \ge 2$ and all $(\boldsymbol{\tau}_0,\boldsymbol{\tau}_1,\tilde s) \in \mathbb{R}^{2n-1}$,*
$$\Phi_{\mathrm{cl}}(\mathbf{r},\mathbf{s}) := -\sum_{0\le p<q\le 2n-1} (-1)^{p+q}(\sigma_q-\sigma_p)\bigl(1 - (\sigma_q-\sigma_p)\bigr) - \bar b(\tau_p + i\tilde s) = \frac{(1-\bar b)^2}{4} + \tilde s^2. \tag{2.1}$$

**Proof.**
Write $\Phi_{\mathrm{cl}} + \bar b(\tau_p+i\tilde s) = L + Q$, where $L = -\sum_{p<q} q_p q_q(\sigma_q-\sigma_p)$ and $Q = +\sum_{p<q} q_p q_q(\sigma_q-\sigma_p)^2$.
For $L$, write $\sigma_q - \sigma_p = \sum_{m=p+1}^q w_m$; the coefficient of $w_m$ is $-(\sum_{p=0}^{m-1} q_p)(\sum_{q=m}^{2n-1} q_q)$, which equals $0$ for even $m=2a$ and $-(+1)(-1) = +1$ for odd $m=2a-1$. Thus $L = \sum_{a=1}^n w_{2a-1} = \sum_{a=1}^n r_a = \tau_r - i\tilde s$.
For $Q$, since $\sum_{p=0}^{2n-1} q_p = 0$, we have $\sum_{p<q} q_p q_q(\sigma_p^2+\sigma_q^2) = -\sum_p \sigma_p^2$ and $-2\sum_{p<q} q_p q_q \sigma_p\sigma_q = -(\sum_p q_p\sigma_p)^2 + \sum_p \sigma_p^2$. The $\sum_p \sigma_p^2$ terms cancel identically, giving
$$Q = -\left(\sum_{p=0}^{2n-1} (-1)^p \sigma_p\right)^2 = -\left(-\sum_{a=1}^n r_a\right)^2 = -(\tau_r - i\tilde s)^2.$$
Hence $\Phi_{\mathrm{cl}} = (\tau_r - i\tilde s)(1-\tau_r+i\tilde s) - \bar b(\tau_p + i\tilde s) = (\tau_p+i\tilde s)(1-\tau_p-i\tilde s) - \bar b(\tau_p+i\tilde s) = \frac{(1-\bar b)^2}{4} + \tilde s^2$, completely independent of $(\boldsymbol{\tau}_0,\boldsymbol{\tau}_1)$. $\square$

### Proposition 1 (Exact Cubic Diffusive Positivity Identity for All $n \ge 2$)
*At $\tilde s = 0$, let $y_p := \operatorname{Im}\sigma_p$ ($p=0,\dots,2n-1$). Then $\sum_{p=0}^{2n-1} q_p = 0$ and $\sum_{p=0}^{2n-1} q_p y_p = -\sum_{a=1}^n \operatorname{Im} r_a = 0$, and the cubic part of $\operatorname{Re}\mathcal{F}_{2n,A}$ satisfies the exact non-negative integral identity*
$$\frac{\chi}{3}\sum_{0\le p<q\le 2n-1} (-1)^{p+q}|y_q-y_p|^3 = 2\chi\int_{-\infty}^\infty \left[\sum_{p=0}^{2n-1} (-1)^p (y_p - s)_+\right]^2 ds \ge 0. \tag{2.2}$$

**Proof.**
Let $f(s) := \sum_{p=0}^{2n-1} q_p(y_p-s)_+$. For $s > \max_p y_p$, $f(s)=0$; for $s < \min_p y_p$, $f(s) = \sum_p q_p y_p - s\sum_p q_p = 0$. Thus $f$ is compactly supported on $[a,b] := [\min_p y_p, \max_p y_p]$. Note that $f''(s) = \sum_p q_p\delta(s-y_p)$ in the distributional sense, while $g(s) := -\frac{1}{12}\sum_p q_p |s - y_p|^3$ satisfies $g''''(s) = -\sum_p q_p \delta(s-y_p) = -f''(s)$ and $g''(s) = -\frac{1}{2}\sum_p q_p |s-y_p| = -f(s)$ on $[a,b]$ (since for $s\in\mathbb{R}$, $-\frac{1}{2}\sum_p q_p|s-y_p| = -\frac{1}{2}\sum_p q_p[2(y_p-s)_+ + (s-y_p)] = -f(s)$ using neutrality and zero dipole!). Integrating by parts twice on $[a,b]$ using $f(a)=f(b)=f'(a)=f'(b)=0$:
$$\int_{-\infty}^\infty f(s)^2\,ds = -\int_a^b f(s)g''(s)\,ds = -\int_a^b f''(s)g(s)\,ds = \frac{1}{12}\sum_{p,q} q_p q_q |y_p-y_q|^3 = \frac{1}{6}\sum_{p<q} q_p q_q |y_q-y_p|^3.$$
Multiplying by $2\chi$ gives (2.2). $\square$

### Theorem 2 (Exact Limiting $2n$-Bounce Action and $\mathcal{O}(\ell^{-1})$ Convergence for All $n \ge 2$)
*For every fixed integer $n \ge 2$ and fixed $(\chi, \bar b, \delta) \in (0,\infty)\times(-1,1)\times(0,\infty)$, with cutoff $T(\ell) = \beta\hbar\ell^{1/2}$,*
$$\frac{\tilde k_{2n,A}^{(T)}}{\tilde k_2\,\mathcal{A}_{\mathrm{cl}}^{n-1}} = g_n(\chi,\bar b) + \mathcal{O}(\ell^{-1}) \qquad (\ell \to \infty), \tag{2.3}$$
*where*
$$g_n(\chi,\bar b) = n\left(\frac{\chi(1-\bar b^2)}{16\pi}\right)^{n-1}\int_{\mathbb{R}^{2n-2}} d^{n-1}\boldsymbol{\tau}_0\,d^{n-1}\boldsymbol{\tau}_1\,e^{-\mathcal{F}_{2n,A}(\boldsymbol{\tau}_0,\boldsymbol{\tau}_1;\chi,\bar b)}, \tag{2.4}$$
*and the exact limiting $2n$-bounce action is (with $\sigma_p$ evaluated at $\tilde s=0$)*
$$\mathcal{F}_{2n,A}(\boldsymbol{\tau}_0,\boldsymbol{\tau}_1;\chi,\bar b) = -\chi\sum_{0\le p<q\le 2n-1}(-1)^{p+q}K(\sigma_q-\sigma_p) - \chi K(\tau_p). \tag{2.5}$$
*In particular, for $n = 2$, $\mathcal{F}_{4A}$ is purely real and even in $(\tau_0,\tau_1)$, recovering $\mathcal{A}_Q^{(T)}/\mathcal{A}_{\mathrm{cl}} = g_2(\chi,\bar b) + \mathcal{O}(\ell^{-1})$.*

**Proof.**
1. **Golden-rule denominator $\tilde k_2$:** By Theorem 1, $[Q_{\mathrm{D}}(\beta\hbar(\tau_p+i\tilde s)) - \epsilon\beta\hbar(\tau_p+i\tilde s)]/\hbar = \ell[\frac{(1-\bar b)^2}{4} + \tilde s^2] + \chi K(\tau_p+i\tilde s) + R_\ell(\tau_p+i\tilde s;\chi)$. Expanding $K(\tau_p+i\tilde s) = K(\tau_p) + i\tilde s K'(\tau_p) - \frac{1}{2}\tilde s^2 K''(\tau_p) + \mathcal{O}(\tilde s^3)$ on the Gaussian saddle $|\tilde s| \le \ell^{-1/2+\eta}$ ($\eta \in (0,1/6)$), the odd linear term $i\tilde s\chi K'(\tau_p)$ cancels upon integration over $\tilde s\in\mathbb{R}$, while its square $-\frac{1}{2}\tilde s^2[\chi K'(\tau_p)]^2$ and the quadratic curvature $-\frac{1}{2}\tilde s^2\chi K''(\tau_p)$ contribute $\mathcal{O}(\ell^{-1})$ relative to the Gaussian integral $\sqrt{\pi/\ell}$. The remainder $|R_\ell| \le C\chi^2/\ell$ also shifts the integral by $\mathcal{O}(\ell^{-1})$, and the outer tail $|\tilde s| > \ell^{-1/2+\eta}$ is $\mathcal{O}(e^{-c\ell^{2\eta}})$. Thus
$$\tilde k_2 = Z_{r,0}\left(\frac{\Delta}{\hbar}\right)^2 (\beta\hbar)\sqrt{\frac{\pi}{\ell}}\,\exp\!\left(-\ell\frac{(1-\bar b)^2}{4} - \chi K(\tau_p)\right)\bigl[1 + \mathcal{O}(\ell^{-1})\bigr]. \tag{2.6}$$

2. **Numerator $\tilde k_{2n,A}^{(T)}$ on $[-T,T]^{2n-2}$ ($T/\beta\hbar = \ell^{1/2}$):** By Theorem 1 and Lemma 1,
$$\frac{\phi_{2n,A}(\mathbf{r},\mathbf{s})}{\hbar} = \ell\left(\frac{(1-\bar b)^2}{4} + \tilde s^2\right) - \chi\sum_{0\le p<q\le 2n-1}(-1)^{p+q}K(\sigma_q-\sigma_p) + R_{2n,\ell}(\boldsymbol{\tau}_0,\boldsymbol{\tau}_1,\tilde s).$$
Split the integration cube $[-\ell^{1/2},\ell^{1/2}]^{2n-2}$ into an inner diffusive domain $\mathcal{D}_{\mathrm{in}} = \{\|\boldsymbol{\tau}\|_\infty \le \ell^{1/8}\}$ and the outer shell $\mathcal{D}_{\mathrm{out}} = [-\ell^{1/2},\ell^{1/2}]^{2n-2}\setminus \mathcal{D}_{\mathrm{in}}$.
- On $\mathcal{D}_{\mathrm{in}}$: by Theorem 1, $|R_{2n,\ell}| \le C_n\chi^2 \ell^{-1}(1 + \|\boldsymbol{\tau}\|_\infty^4) = \mathcal{O}(\ell^{-1/2})$ uniformly, and more sharply, when integrated against the exponentially decaying envelope $e^{-\operatorname{Re}\mathcal{F}_{2n,A}}$, all polynomial moments $\int \|\boldsymbol{\tau}\|_\infty^4 e^{-\operatorname{Re}\mathcal{F}_{2n,A}} d\boldsymbol{\tau} < \infty$ are finite, so $\int_{\mathcal{D}_{\mathrm{in}}} |R_{2n,\ell}| e^{-\operatorname{Re}\mathcal{F}_{2n,A}} d\boldsymbol{\tau} = \mathcal{O}(\ell^{-1})$! For the $\tilde s$-integral, expanding $K(\sigma_q-\sigma_p)$ in $\tilde s = \mathcal{O}(\ell^{-1/2})$ produces an odd linear term $i\tilde s\chi G_1(\boldsymbol{\tau})$ whose integral against $e^{-\ell\tilde s^2}$ vanishes identically, plus $\mathcal{O}(\tilde s^2) = \mathcal{O}(\ell^{-1})$ quadratic corrections whose integral is $\mathcal{O}(\ell^{-1})$.
- On $\mathcal{D}_{\mathrm{out}}$: we must control both (i) the true finite-$\ell$ Drude exponent (where $x|\tau| = \chi|\tau|/\ell \le \chi\ell^{-1/2}\to 0$ everywhere inside $[-\ell^{1/2},\ell^{1/2}]^{2n-2}$!) and (ii) separated charge-neutral multi-cluster plateaus.
  For (i), since $x|\tau| \le \chi\ell^{-1/2} \to 0$, every pair separation satisfies $1 - e^{-x|y_q-y_p|} = x|y_q-y_p| - \frac{1}{2}x^2|y_q-y_p|^2 + \frac{1}{6}x^3|y_q-y_p|^3(1 + \mathcal{O}(\ell^{-1/2}))$, so the Drude contribution retains its positive diffusive decay $\ge c'_n \chi(1-|\bar b|)^2 \|\boldsymbol{\tau}\|_\infty$ along every neutral sojourn direction (verified explicitly for $n=2$ in Section 3 where $\mathcal{F}_{4A}^{\mathrm{poly}} \ge \chi\min(\frac{(1-|\bar b|)^2}{8}, \frac{1+3\bar b^2}{12})\max(|\tau_0|,|\tau_1|)$) and positive cubic decay along every charged blip direction (Proposition 1). Thus on $\mathcal{D}_{\mathrm{out}}$, the contribution of the diffusive region is $\mathcal{O}(e^{-c''_n\chi(1-|\bar b|)^2 \ell^{1/8}})$ (and the tail outside $[-\ell^{1/2},\ell^{1/2}]^{2n-2}$ in the limiting integral is $\mathcal{O}(e^{-c''_n\chi(1-|\bar b|)^2 \ell^{1/2}})$).
  For (ii), along any diverging multi-cluster plateau where the $2n$ charges split into $M \ge 2$ separated charge-neutral clusters of sizes $2n_1,\dots,2n_M$ ($\sum n_j = n$, with inter-cluster separation $\gg x^{-1} = \ell/\chi$, which in fact lies strictly *outside* $[-\ell^{1/2},\ell^{1/2}]^{2n-2}$ since $\ell^{1/2} \ll \ell/\chi$ for large $\ell$!), even the classical plateau excess is at least $\frac{n-1}{2n^2}(1-|\bar b|)^2\ell$ above the Marcus barrier, contributing at most $\mathcal{O}(\ell^{n-1} e^{-c_n \ell})$.

3. **Prefactor algebra:** Dividing $\tilde k_{2n,A}^{(T)}$ by $\tilde k_2$ cancels $Z_{r,0}$, $\sqrt{\pi/\ell}$, and $e^{-\ell(1-\bar b)^2/4}$, leaving
$$\frac{n}{4^{n-1}}\left(\frac{\Delta}{\hbar}\right)^{2n-2}(\beta\hbar)^{2n-2} = \frac{n}{4^{n-1}}\delta^{2n-2} = n\left(\frac{\chi(1-\bar b^2)}{16\pi}\right)^{n-1}\mathcal{A}_{\mathrm{cl}}^{n-1},$$
since $\mathcal{A}_{\mathrm{cl}} = \frac{4\pi\delta^2}{\chi(1-\bar b^2)}$. This completes the proof of (2.3)–(2.5). $\square$

---

## 3. Exact Small-$\chi$ Asymptotic Law for $g_2(\chi,\bar b)$ in $\mathcal{C}_1$ (Part 1b)

**Theorem 3 (Anomalous $\chi^{1/3}$ Quantum Correction as $\chi \to 0^+$).**
*For every $\bar b \in (-1, 1)$, as $\chi \to 0^+$,*
$$g_2(\chi,\bar b) - 1 = -\frac{1-\bar b^2}{2\pi}\left(\frac{4}{3}\right)^{1/3}\Gamma\!\left(\frac{2}{3}\right)\chi^{1/3} + \mathcal{O}\!\left(\chi\ln\frac{1}{\chi}\right), \tag{3.1}$$
*where $C_{\mathrm{small}} := \frac{1}{2\pi}(4/3)^{1/3}\Gamma(2/3) \approx 0.2372044700$. Every term in (3.1) is elementary/gamma and lies strictly in $\mathcal{C}_1$, achieving $o(1)$ relative error $\mathcal{O}(\chi^{2/3}\ln(1/\chi))$ on $g_2(\chi,\bar b) - 1$.*

**Proof.**
Split $[0,\infty)^2$ into Sector I ($\tau_0 \ge \tau_1 \ge 0$) and Sector II ($\tau_1 \ge \tau_0 \ge 0$). Since swapping $(\tau_0,\tau_1) \leftrightarrow (\tau_1,\tau_0)$ swaps $r_0 = \frac{1+\bar b}{4} \leftrightarrow r_1 = \frac{1-\bar b}{4}$ while leaving $\tau_p(1-\tau_p)$ and $\operatorname{Re} K(\tau_p) = \operatorname{Re} K(1-\tau_p)$ invariant, Sector II equals Sector I with $\bar b \mapsto -\bar b$:
$$g_2(\chi,\bar b) = I_{\mathrm{I}}(\chi,\bar b) + I_{\mathrm{I}}(\chi,-\bar b), \qquad I_{\mathrm{I}}(\chi,\bar b) := \frac{\chi(1-\bar b^2)}{2\pi}\int_0^\infty dv \int_0^\infty du\, e^{-\mathcal{F}_{4A}(v+u, v; \chi, \bar b)},$$
where we set $v = \tau_1 \ge 0$ and $u = \tau_0 - \tau_1 \ge 0$.

Decompose $\mathcal{F}_{4A}(v+u, v; \chi, \bar b) = \mathcal{F}_{\mathrm{poly}}(u,v;\chi,\bar b) + \mathcal{F}_{\mathrm{Li}}(u,v;\chi,\bar b)$. Using $\operatorname{Re} K_{\mathrm{poly}}(r+i\tau) = -\frac{1}{3}|\tau|^3 + c(r)|\tau|$ with $c(r) = \frac{1}{6} - r(1-r)$, a direct algebraic simplification on $\tau_0 = v+u \ge \tau_1 = v \ge 0$ yields the exact cancellation-free form:
$$\mathcal{F}_{\mathrm{poly}}(u,v;\chi,\bar b) = \chi\left[a(v,\bar b)\,u + \frac{1+3\bar b^2}{12}v + \frac{4}{3}v^3\right], \qquad a(v,\bar b) := \frac{(1-\bar b)^2}{8} + 2v^2, \tag{3.2}$$
and
$$\mathcal{F}_{\mathrm{Li}}(u,v;\chi,\bar b) = \frac{\chi}{2\pi^3}\Bigl[2\operatorname{Re}\operatorname{Li}_3(e^{2\pi ir_0-2\pi(v+u)}) + 2\operatorname{Re}\operatorname{Li}_3(e^{2\pi ir_1-2\pi v}) - \operatorname{Li}_3(-e^{-2\pi(2v+u)}) - \operatorname{Li}_3(-e^{-2\pi u}) - \operatorname{Re}\operatorname{Li}_3(e^{2\pi i\tau_p}) - \zeta(3)\Bigr]. \tag{3.3}$$

1. **Exact evaluation of the polynomial integral $I_{\mathrm{I}}^{\mathrm{poly}}(\chi,\bar b)$:**
   Because $\mathcal{F}_{\mathrm{poly}}$ is strictly linear in $u \ge 0$, the $u$-integral evaluates in closed form:
   $$I_{\mathrm{I}}^{\mathrm{poly}}(\chi,\bar b) = \frac{1-\bar b^2}{2\pi}\int_0^\infty \frac{dv}{\frac{(1-\bar b)^2}{8} + 2v^2}\,\exp\!\left[-\chi\left(\frac{1+3\bar b^2}{12}v + \frac{4}{3}v^3\right)\right]. \tag{3.4}$$
   At $\chi = 0$, $\frac{1-\bar b^2}{2\pi}\int_0^\infty \frac{dv}{(1-\bar b)^2/8 + 2v^2} = \frac{1-\bar b^2}{2\pi}\cdot\frac{\pi}{1-\bar b} = \frac{1+\bar b}{2}$. Subtracting this limit:
   $$I_{\mathrm{I}}^{\mathrm{poly}}(\chi,\bar b) - \frac{1+\bar b}{2} = -\frac{1-\bar b^2}{2\pi}\int_0^\infty \frac{1 - \exp\bigl(-\chi(\frac{1+3\bar b^2}{12}v + \frac{4}{3}v^3)\bigr)}{\frac{(1-\bar b)^2}{8} + 2v^2}\,dv.$$
   Rescaling $v = (\frac{3}{4\chi})^{1/3} s$:
   - Replacing $\frac{1}{(1-\bar b)^2/8 + 2v^2}$ by $\frac{1}{2v^2}$ incurs error bounded by
     $$\int_0^\infty \frac{(1-\bar b)^2/8}{2v^2(\frac{(1-\bar b)^2}{8}+2v^2)}\left(1 - e^{-\chi(\frac{1+3\bar b^2}{12}v+\frac{4}{3}v^3)}\right)dv \le C(\bar b)\chi\int_0^1 \frac{v\,dv}{1} + C(\bar b)\int_1^\infty \frac{\min(1,\chi v^3)}{v^4}\,dv = \mathcal{O}\!\left(\chi\ln\frac{1}{\chi}\right).$$
   - Replacing $e^{-\chi\frac{1+3\bar b^2}{12}v}$ by $1$ inside $\int_0^\infty \frac{1 - e^{-\chi(\alpha v + \frac{4}{3}v^3)}}{2v^2}\,dv$ changes the integral by at most $\int_0^\infty \frac{e^{-\frac{4}{3}\chi v^3}(1-e^{-\alpha\chi v})}{2v^2}\,dv = \mathcal{O}(\chi\ln(1/\chi))$ (integrating $1/v$ over $v \in [1, \chi^{-1/3}]$).
   - The leading integral evaluates exactly via integration by parts:
     $$-\frac{1-\bar b^2}{4\pi}\left(\frac{4\chi}{3}\right)^{1/3}\int_0^\infty \frac{1-e^{-s^3}}{s^2}\,ds = -\frac{1-\bar b^2}{4\pi}\left(\frac{4}{3}\right)^{1/3}\Gamma\!\left(\frac{2}{3}\right)\chi^{1/3},$$
     using $\int_0^\infty \frac{1-e^{-s^3}}{s^2}\,ds = \int_0^\infty 3s\,e^{-s^3}\,ds = \int_0^\infty t^{-1/3}e^{-t}\,dt = \Gamma(\frac{2}{3})$.

2. **Uniform bound on the polylogarithm contribution $\Delta I_{\mathrm{I}}^{\mathrm{Li}} := I_{\mathrm{I}} - I_{\mathrm{I}}^{\mathrm{poly}}$:**
   From (3.3), $|\mathcal{F}_{\mathrm{Li}}(u,v;\chi,\bar b)| \le M_0\chi$ uniformly for all $u,v \ge 0$ (with $M_0 = \frac{4\zeta(3)}{\pi^3}$). Hence $|e^{-\mathcal{F}_{\mathrm{Li}}} - 1| \le M_1\chi$ uniformly for $\chi \le 1$, and therefore
   $$|\Delta I_{\mathrm{I}}^{\mathrm{Li}}| \le M_1\chi\, I_{\mathrm{I}}^{\mathrm{poly}}(\chi,\bar b) \le M_1\chi = \mathcal{O}(\chi).$$
   (More sharply, $\operatorname{Li}_3(e^{2\pi i r_1 - 2\pi v})$ is exponentially small at the boundary layer $v \sim \chi^{-1/3}$, so the $\operatorname{Li}_3$ terms cannot contribute at order $\chi^{1/3}$.)

3. **Combining Sectors I and II:**
   Adding Sector I ($\bar b$) and Sector II ($-\bar b$), the leading constants sum to $\frac{1+\bar b}{2} + \frac{1-\bar b}{2} = 1$, while the $\mathcal{O}(\chi^{1/3})$ terms are identical and double to yield (3.1). $\square$

---

## 4. Global Minimum Theorem and Exact Large-$\chi$ Law for $g_2(\chi,\bar b)$ (Part 1c)

### Theorem 5 (Operator-Theoretic Global Minimum of $\operatorname{Re}\mathcal{F}_{2n,A}$ for All $n \ge 2$)
*For every integer $n \ge 2$, every $\chi > 0$, every $\bar b \in (-1,1)$, and all $(\boldsymbol{\tau}_0,\boldsymbol{\tau}_1)\in\mathbb{R}^{2n-2}$,*
$$\operatorname{Re}\mathcal{F}_{2n,A}(\boldsymbol{\tau}_0,\boldsymbol{\tau}_1;\chi,\bar b) \ge \mathcal{F}_{2n,A}(\mathbf{0},\mathbf{0};\chi,\bar b), \tag{4.1}$$
*with strict inequality whenever $(\boldsymbol{\tau}_0,\boldsymbol{\tau}_1) \neq (\mathbf{0},\mathbf{0})$.*

**Proof.**
At any finite $\ell > 0, x = \chi/\ell > 0$, set $P_n := e^{-\frac{\beta\hbar\tau_r}{n}\hat H_0/\hbar} > 0$, $Q_n := e^{-\frac{\beta\hbar\tau_p}{n}\hat H_1/\hbar} > 0$, and the commuting unitaries $U_{0,a} := e^{-it_{0,a}\hat H_0/\hbar}$ ($[U_{0,a},P_n]=0$), $U_{1,b} := e^{-it_{1,b}\hat H_1/\hbar}$ ($[U_{1,b},Q_n]=0$), with $\sum_{a=1}^n t_{0,a} = \sum_{b=1}^n t_{1,b} = 0$. Writing $c_{2n,A}$ at $z = \beta\hbar\tau_p$ ($\tilde s = 0$) in symmetric cyclic form:
$$c_{2n,A}(\mathbf{t}_0,\mathbf{t}_1,\beta\hbar\tau_p) = \left(\frac{\Delta}{\hbar}\right)^{2n}\operatorname{Tr}\!\left[\prod_{a=1}^n \Bigl((P_n^{1/2}U_{0,a}Q_n^{1/2})(Q_n^{1/2}U_{1,a}P_n^{1/2})\Bigr)\right].$$
Applying the Schatten-$2n$ Hölder inequality $|\operatorname{Tr}(A_1\cdots A_{2n})| \le \prod_{j=1}^{2n} \|A_j\|_{2n}$ with $\|A\|_{2n}^{2n} = \operatorname{Tr}[(A^\dagger A)^n]$, and observing that
$$(P_n^{1/2}U_{0,a}Q_n^{1/2})^\dagger(P_n^{1/2}U_{0,a}Q_n^{1/2}) = Q_n^{1/2}U_{0,a}^\dagger P_n U_{0,a}Q_n^{1/2} = Q_n^{1/2} P_n Q_n^{1/2},$$
$$(Q_n^{1/2}U_{1,a}P_n^{1/2})^\dagger(Q_n^{1/2}U_{1,a}P_n^{1/2}) = P_n^{1/2}U_{1,a}^\dagger Q_n U_{1,a}P_n^{1/2} = P_n^{1/2} Q_n P_n^{1/2},$$
each of the $2n$ factors has Schatten-$2n$ norm identically equal to $\bigl[\operatorname{Tr}((P_n Q_n)^n)\bigr]^{1/(2n)}$. Therefore,
$$\bigl|c_{2n,A}(\mathbf{t}_0,\mathbf{t}_1,\beta\hbar\tau_p)\bigr| \le \left(\frac{\Delta}{\hbar}\right)^{2n}\operatorname{Tr}\!\bigl[(P_n Q_n)^n\bigr] = c_{2n,A}(\mathbf{0},\mathbf{0},\beta\hbar\tau_p). \tag{4.2}$$
Taking $-\ln(\cdot)$ and sending $\ell \to \infty$ at fixed $(\chi,\bar b,\boldsymbol{\tau}_0,\boldsymbol{\tau}_1)$ (using Lemma 1 and Theorem 1) immediately yields (4.1).

Here is a direct proof for the limiting action, including strictness and the Hessian. Let $r_p=\operatorname{Re}\sigma_p$, $q_p=(-1)^p$, $z_p=q_p e^{iwy_p}$ and set
$$C_{pj}(w)=\frac{\cosh(w(1/2-|r_p-r_j|))}{\sinh(w/2)}.$$
The constraints are $y_0=0$ and $\sum_p q_p y_p=0$. Since also $\sum q_p=0$, the polynomial subtraction in (1.3) contributes zero to the difference by $\sum_{p<j}q_p q_j(y_p-y_j)^2=-(\sum_p q_p y_p)^2$. Thus
$$\operatorname{Re}\mathcal F(y)-\mathcal F(0)=\frac{\chi}{\pi}\int_0^\infty [z^*Cz-q^*Cq]\,\frac{dw}{w^3}.\tag{4.3}$$
Here the pairwise cosine factor is $\cos(w(y_p-y_j))-1$, with sign $q_p q_j$.

At fixed $w>0$, write $a_p=w(r_{p+1}-r_p)$ with $r_{2n}=r_0+1$. Assemble the cyclic matrix $T$ by adding for each edge $(p,p+1\bmod 2n)$ the block
$$\begin{pmatrix}\coth a_p&-\operatorname{csch}a_p\\-\operatorname{csch}a_p&\coth a_p\end{pmatrix}.$$
Each block is positive definite. Moreover $TC=2I$. Indeed each column of $C$, viewed on the circle as a function of its first argument, solves $f''=w^2 f$ between successive nodes. On an interval of length $h$ its interpolation is $[f(0)\sinh(w(h-x))+f(h)\sinh(wx)]/\sinh(wh)$. Outward derivatives divided by $w$ give exactly the displayed block acting on the endpoint values. Their sum vanishes at ordinary nodes and equals 2 at the source, whose derivative jump is $-2w$.

The gaps alternate between $a=w\tau_r/n$ and $b=w(1-\tau_r)/n$. Set $d=\coth a+\coth b$ and $\lambda=d+\operatorname{csch}a+\operatorname{csch}b$. Then
$$v^*(\lambda I-T)v=\sum_p\operatorname{csch}a_p\,|v_p+v_{p+1}|^2.$$
Its nullspace is exactly $\mathbb C q$. Hence $C$ has simple lowest eigenvalue $c=2/\lambda$ at $q$. The bracket in (4.3) is $z^*(C-cI)z\ge0$, since $\|z\|=\|q\|$. For a nonconstant $y$, some adjacent phases differ on an open interval of $w$, proving strictness. A constant shift is eliminated by $y_0=0$.

For a constrained direction $y$, replace it by $\epsilon y$ in (4.3) and keep only $1\le w\le2$. The coefficient of $\epsilon^2$ on this compact interval is
$$\frac{\chi}{\pi}\int_1^2 (\operatorname{diag}(q)y)^*(C-cI)(\operatorname{diag}(q)y)\,\frac{dw}{w}.$$
It is positive for each nonzero direction. The full action is analytic near zero by (1.3), and the omitted integrand is nonnegative. Thus the full quadratic form dominates this one. This proves nondegeneracy without any global convexity hypothesis. $\square$



### Theorem 4 (Exact Large-$\chi$ Asymptotic Law for $g_2(\chi,\bar b)$ in $\mathcal{C}_1$)
*For every $\bar b \in (-1,1)$, with $r_0 = \frac{1+\bar b}{4}$, $r_1 = \frac{1-\bar b}{4}$, and $\tau_p = \frac{1-\bar b}{2}$,*
$$g_2(\chi,\bar b) = \frac{\pi(1-\bar b^2)}{16\sqrt{\ln(\csc\pi r_0)\ln(\csc\pi r_1)}}\exp\!\bigl(-\chi\Delta_2(\bar b)\bigr)\bigl[1 + \mathcal{O}(\chi^{-1})\bigr] \qquad (\chi\to\infty), \tag{4.3}$$
*where*
$$\Delta_2(\bar b) = \frac{\zeta(3) - \operatorname{Re}\operatorname{Li}_3(-e^{i\pi\bar b})}{4\pi^3} > 0. \tag{4.4}$$
*At $\bar b = 0$, $\Delta_2(0) = \frac{7\zeta(3)}{16\pi^3}$, the prefactor simplifies to $\frac{\pi}{8\ln 2}$, and the $\mathcal{O}(\chi^{-1})$ correction vanishes identically, giving relative error $\mathcal{O}(\chi^{-2})$.*

**Proof.**
By Theorem 5, $(\tau_0,\tau_1)=(0,0)$ is the unique global minimum of $\mathcal{F}_{4A}$ on $[0,\infty)^2$. By Theorem 1, $K(u)$ is holomorphic across $\tau = 0$ with $K(r + i\tau) = K(r) + i\tau K'(r) - \frac{1}{2}\tau^2 K''(r) + \mathcal{O}(\tau^3)$ and $K''(r) = \frac{2}{\pi}\ln(2\sin\pi r) \in \mathbb{R}$.

1. **Minimum value $\Delta_2(\bar b) = \mathcal{F}_{4A}(0,0;1,\bar b)$:**
   Using $\operatorname{Re}\operatorname{Li}_3(e^{2\pi i r}) =: C_3(r) = \sum_{k=1}^\infty \frac{\cos(2\pi k r)}{k^3}$ and the duplication identity $C_3(\frac{\tau_r}{2}) + C_3(\frac{\tau_r+1}{2}) = \frac{1}{4}C_3(\tau_r)$ together with $r_0 = \frac{\tau_r}{2}$, $1-r_1 = \frac{\tau_r+1}{2}$, and $C_3(\frac{1}{2}) = -\frac{3}{4}\zeta(3)$:
   $$2K(r_0) + 2K(r_1) - 2K(\tfrac{1}{2}) = -\frac{1}{2\pi^3}\Bigl[2\zeta(3) - 2\cdot\frac{1}{4}C_3(\tau_r) + 2\left(-\frac{3}{4}\zeta(3)\right)\Bigr] = \frac{1}{2}K(\tau_r) = \frac{1}{2}K(\tau_p).$$
   Subtracting $K(\tau_p)$ gives $\Delta_2(\bar b) = -\frac{1}{2}K(\tau_p) = \frac{1}{4\pi^3}[\zeta(3) - C_3(\tau_p)] = \frac{1}{4\pi^3}[\zeta(3) - \operatorname{Re}\operatorname{Li}_3(-e^{i\pi\bar b})] > 0$ (since $e^{2\pi i\tau_p} = e^{i\pi(1-\bar b)} = -e^{-i\pi\bar b}$ and $\operatorname{Re}\operatorname{Li}_3(-e^{-i\pi\bar b}) = \operatorname{Re}\operatorname{Li}_3(-e^{i\pi\bar b}) < \zeta(3)$ for $|\bar b|<1$).

2. **Exact Hessian at $(0,0)$:**
   Expanding $\mathcal{F}_{4A}(\tau_0,\tau_1;\chi,\bar b) = \chi\bigl[2\operatorname{Re} K(r_0+i\tau_0) + 2\operatorname{Re} K(r_1+i\tau_1) - \operatorname{Re} K(\frac{1}{2}+i(\tau_0+\tau_1)) - \operatorname{Re} K(\frac{1}{2}+i(\tau_0-\tau_1)) - K(\tau_p)\bigr]$ to quadratic order:
   $$\mathcal{F}_{4A}(\tau_0,\tau_1;\chi,\bar b) - \chi\Delta_2(\bar b) = \frac{\chi}{\pi}\Bigl[-2\tau_0^2\ln(2\sin\pi r_0) - 2\tau_1^2\ln(2\sin\pi r_1) + (\tau_0+\tau_1)^2\ln 2 + (\tau_0-\tau_1)^2\ln 2\Bigr] + \mathcal{O}(\chi\|\boldsymbol{\tau}\|^4)$$
   $$= \frac{2\chi}{\pi}\Bigl[\tau_0^2\ln(\csc\pi r_0) + \tau_1^2\ln(\csc\pi r_1)\Bigr] + \mathcal{O}(\chi\|\boldsymbol{\tau}\|^4).$$
   Since $r_0, r_1 \in (0, 1/2)$, both $\ln(\csc\pi r_0) > 0$ and $\ln(\csc\pi r_1) > 0$. By Laplace's method on $[0,\infty)^2$ (with $\int_0^\infty e^{-a\tau^2}\,d\tau = \frac{1}{2}\sqrt{\pi/a}$):
   $$g_2(\chi,\bar b) = \frac{\chi(1-\bar b^2)}{2\pi}\,e^{-\chi\Delta_2(\bar b)}\cdot\frac{1}{4}\frac{\pi}{\frac{2\chi}{\pi}\sqrt{\ln(\csc\pi r_0)\ln(\csc\pi r_1)}}\bigl[1 + \mathcal{O}(\chi^{-1})\bigr],$$
   in which $\chi$ cancels from the prefactor, giving (4.3). Clearly (4.3)–(4.4) lie strictly in $\mathcal{C}_1$.

3. **Exact $\mathcal{O}(\chi^{-1})$ cancellation at $\bar b = 0$:**
   Using $K^{(4)}(r) = -2\pi\csc^2(\pi r)$ (from (1.6)), at $\bar b=0$ ($r_0=r_1=1/4$) we have $K^{(4)}(1/4) = -4\pi$ and $K^{(4)}(1/2) = -2\pi$. Since $\operatorname{Re} K(r+i\tau) = K(r) - \frac{1}{2}K''(r)\tau^2 + \frac{1}{24}K^{(4)}(r)\tau^4 + \mathcal{O}(\tau^6)$, the quartic term of $\mathcal{F}_{4A}(\tau_0,\tau_1;\chi,0)$ is
   $$\mathcal{F}_4^{(4)} = \frac{\chi}{24}\Bigl[\bigl(2K^{(4)}(\tfrac{1}{4}) - 2K^{(4)}(\tfrac{1}{2})\bigr)(\tau_0^4 + \tau_1^4) - 12 K^{(4)}(\tfrac{1}{2})\tau_0^2\tau_1^2\Bigr] = \chi\pi\left[-\frac{1}{6}(\tau_0^4+\tau_1^4) + \tau_0^2\tau_1^2\right].$$
   Under the isotropic Gaussian measure with variance $\sigma^2 = \frac{\pi}{2\chi\ln 2}$, $\langle \tau_0^4\rangle = \langle \tau_1^4\rangle = 3\sigma^4$ and $\langle \tau_0^2\tau_1^2\rangle = \sigma^4$, so
   $$\langle \mathcal{F}_4^{(4)}\rangle = \chi\pi\left[-\frac{1}{6}(3 + 3) + 1\right]\sigma^4 = 0!$$
   Because $\mathcal{F}_{4A}$ is even in $(\tau_0,\tau_1)$, there are no cubic terms, so the $\mathcal{O}(\chi^{-1})$ relative correction cancels identically at $\bar b = 0$, leaving $\mathcal{O}(\chi^{-2})$. $\square$

---

## 5. Exact All-$n$, All-$\bar b$ Large-$\chi$ Law, Block-Circulant Spectrum, and Convergence Radius (Part 2b)

### Theorem 6 (Exact Large-$\chi$ Asymptotic Formula for All $n \ge 2$ and All $\bar b \in (-1,1)$)
*For every integer $n \ge 2$ and every $\bar b \in (-1,1)$ (with $\tau_r = \frac{1+\bar b}{2}$), as $\chi \to \infty$,*
$$g_n(\chi,\bar b) = n\left(\frac{\pi(1-\bar b^2)}{16}\right)^{n-1}\left[\prod_{m=1}^{n-1}\frac{1}{\sqrt{A_m(\bar b)^2 - |B_m(\bar b)|^2}}\right]\exp\!\bigl(-\chi\Delta_n(\bar b)\bigr)\bigl[1 + \mathcal{O}(\chi^{-1})\bigr], \tag{5.1}$$
*where*
$$\Delta_n(\bar b) = \left(1 - \frac{1}{n}\right)\frac{\zeta(3) - \operatorname{Re}\operatorname{Li}_3(-e^{i\pi\bar b})}{2\pi^3} > 0, \tag{5.2}$$
$$A_m(\bar b) = -\gamma_{\mathrm{E}} - \frac{1}{2}\left[\psi\!\left(\frac{m}{n}\right) + \psi\!\left(1-\frac{m}{n}\right)\right] - \ln\bigl(2\sin(\pi\tau_r)\bigr), \tag{5.3}$$
$$B_m(\bar b) = \sum_{d=0}^{n-1}\ln\!\left(2\sin\frac{\pi(d+\tau_r)}{n}\right)e^{2\pi i m d / n} = -\frac{1}{2}e^{-2\pi i\frac{m}{n}\tau_r}\left[e^{2\pi i\tau_r}\Phi\!\left(e^{2\pi i\tau_r},1,1-\frac{m}{n}\right) + \Phi\!\left(e^{-2\pi i\tau_r},1,\frac{m}{n}\right)\right], \tag{5.4}$$
*with $\gamma_{\mathrm{E}}$ the Euler–Mascheroni constant, $\psi$ the digamma function, $\Phi(z,s,a) = \sum_{j=0}^\infty z^j/(j+a)^s$ the Lerch transcendent, and $A_m(\bar b)^2 - |B_m(\bar b)|^2 > 0$ for every $1 \le m \le n-1$. At $\bar b = 0$, the product simplifies to*
$$g_n(\chi,0) = n\left(\frac{\pi}{16}\right)^{n-1}\left[\prod_{m=1}^{n-1}\mu\!\left(\frac{m}{2n}\right)^{-1}\right]\exp\!\left(-\left(1-\frac{1}{n}\right)\frac{7\zeta(3)}{8\pi^3}\chi\right)\bigl[1 + \mathcal{O}(\chi^{-1})\bigr], \tag{5.5}$$
*where $\mu(u) := \psi(\frac{1}{2}) - \frac{1}{2}\psi(\frac{1}{2}-u) - \frac{1}{2}\psi(\frac{1}{2}+u) > 0$.*

**Proof.**
1. **Exact minimum value $\Delta_n(\bar b)$:**
   At $\mathbf{y}=\mathbf{0}$, $\operatorname{Re}\sigma_{2j} = j/n$ ($q_{2j}=+1$) and $\operatorname{Re}\sigma_{2j+1} = (j+\tau_r)/n$ ($q_{2j+1}=-1$) for $j=0,\dots,n-1$. Extending $K(r) = -\frac{1}{2\pi^3}\sum_{k=1}^\infty \frac{1-\cos(2\pi kr)}{k^3}$ periodically with period 1 ($K(0)=0$),
   $$-\sum_{0\le p<q\le 2n-1}(-1)^{p+q}K(\operatorname{Re}\sigma_q-\operatorname{Re}\sigma_p) = -\frac{1}{4\pi^3}\sum_{k=1}^\infty \frac{1}{k^3}\left|\sum_{p=0}^{2n-1}(-1)^p e^{2\pi i k\operatorname{Re}\sigma_p}\right|^2.$$
   Since $\sum_{j=0}^{n-1} e^{2\pi i k j/n} = n\,\mathbf{1}_{n\mid k}$, only multiples $k = nm$ ($m \ge 1$) survive, with $|1 - e^{2\pi i m\tau_r}|^2 = 2(1-\cos(2\pi m\tau_r))$, yielding
   $$-\frac{1}{4\pi^3}\sum_{m=1}^\infty \frac{2n^2(1-\cos(2\pi m\tau_r))}{(nm)^3} = \frac{1}{n}K(\tau_r) = \frac{1}{n}K(\tau_p).$$
   Subtracting $K(\tau_p)$ gives $\Delta_n(\bar b) = (1 - \frac{1}{n})(-K(\tau_p))$, proving (5.2).

2. **Exact vanishing of the linear term in $\mathbf{y}$ for all $\bar b \in (-1,1)$:**
   Expanding $K(\sigma_q-\sigma_p) = K(r_{qp}) + i(y_q-y_p)K'(r_{qp}) - \frac{1}{2}(y_q-y_p)^2 K''(r_{qp}) + \mathcal{O}(\|\mathbf{y}\|^3)$, the coefficient of $i y_{2j}$ in $-\sum_{p<q}(-1)^{p+q}K(\sigma_q-\sigma_p)$ receives $0$ from even sites (by oddness $K'(1-r) = -K'(r)$) and $-\sum_{d=0}^{n-1} K'(\frac{d+\tau_r}{n}) = -\frac{1}{n}K'(\tau_r)$ from odd sites; by symmetry each odd site $y_{2j+1}$ receives $+\frac{1}{n}K'(\tau_r)$. Hence the entire linear term is $-i\frac{\chi}{n}K'(\tau_r)\sum_{p=0}^{2n-1}(-1)^p y_p = 0$ identically on the constraint hyperplane $\sum_{p=0}^{2n-1}(-1)^p y_p = 0$.

3. **Unit Jacobian and $2\times 2$ block-circulant diagonalization:**
   Writing $u_j = y_{2j}$ and $v_j = y_{2j+1}$ ($j=0,\dots,n-1$), the mapping from $(\boldsymbol{\tau}_0,\boldsymbol{\tau}_1,\tilde s)$ to $(y_1,\dots,y_{2n-1})$ has unit Jacobian magnitude $|\det| = 1$, with $y_0 = 0$ and $\tilde s = \sum_{j=0}^{n-1}(u_j - v_j)$. Introducing the orthonormal $n$-point DFT $\hat u_m = \frac{1}{\sqrt{n}}\sum_{j=0}^{n-1} u_j e^{-2\pi i m j/n}$ and $\hat v_m = \frac{1}{\sqrt{n}}\sum_{j=0}^{n-1} v_j e^{-2\pi i m j/n}$ ($m=0,\dots,n-1$), the constraints $u_0 = 0$ and $\sum(u_j-v_j)=0$ eliminate the $m=0$ pair $(\frac{\hat u_0+\hat v_0}{\sqrt{2}}, \frac{\hat u_0-\hat v_0}{\sqrt{2}})$ with exact Jacobian $\sqrt{2n}\cdot\frac{1}{\sqrt{2n}} = 1$.
   The quadratic form $Q_n(\mathbf{u},\mathbf{v}) = \frac{\chi}{4}\sum_{p\ne q}(-1)^{p+q}K''(\{r_q-r_p\})(y_q-y_p)^2$ decouples into $n-1$ Hermitian $2\times 2$ blocks $H_m = \frac{\chi}{\pi}\begin{pmatrix} A_m & B_m \\ \bar B_m & A_m \end{pmatrix}$ ($1\le m\le n-1$), where using $K''(r) = \frac{2}{\pi}\ln(2\sin\pi r) = -\frac{2}{\pi}\sum_{k=1}^\infty \frac{\cos(2\pi kr)}{k}$ and $\prod_{d=0}^{n-1}(2\sin\frac{\pi(d+\tau_r)}{n}) = 2\sin(\pi\tau_r)$:
   $$A_m = \sum_{d=1}^{n-1}\ln\!\left(2\sin\frac{\pi d}{n}\right)\left(1-\cos\frac{2\pi md}{n}\right) - \ln(2\sin\pi\tau_r) = -\gamma_{\mathrm{E}} - \frac{1}{2}\left[\psi\!\left(\frac{m}{n}\right)+\psi\!\left(1-\frac{m}{n}\right)\right] - \ln(2\sin\pi\tau_r),$$
   and $B_m = \sum_{d=0}^{n-1}\ln(2\sin\frac{\pi(d+\tau_r)}{n})e^{2\pi imd/n}$, whose Fourier expansion immediately yields the Lerch form in (5.4).
   By (4.3) and the compact-frequency lower bound, $Q_n$ is positive definite after fixing the common translation and the other zero mode. Any nonzero real combination of the modes $m,n-m$ is admissible after a common shift. Complexification therefore gives $A_m>|B_m|$ for every nonzero mode, including the self-conjugate mode for even $n$.
   Evaluating the $(2n-2)$-dimensional Gaussian integral over $(\hat u_m,\hat v_m)_{m=1}^{n-1}$ gives
   $$\int_{\mathbb{R}^{2n-2}} e^{-Q_n}\,d\boldsymbol{\tau}_0\,d\boldsymbol{\tau}_1 = \prod_{m=1}^{n-1}\frac{\pi}{\sqrt{\det H_m}} = \left(\frac{\pi^2}{\chi}\right)^{n-1}\prod_{m=1}^{n-1}\frac{1}{\sqrt{A_m(\bar b)^2 - |B_m(\bar b)|^2}}.$$
   Multiplying by $n\left(\frac{\chi(1-\bar b^2)}{16\pi}\right)^{n-1} e^{-\chi\Delta_n(\bar b)}$ cancels $\chi^{n-1}$ and yields (5.1).

4. **Simplification at $\bar b = 0$:**
   At $\tau_r = 1/2$, $e^{2\pi i\tau_r} = -1$ and $\Phi(-1,1,a) = \frac{1}{2}[\psi(\frac{a+1}{2}) - \psi(\frac{a}{2})]$. Using the Gauss duplication identity $\psi(a) = \frac{1}{2}[\psi(\frac{a}{2}) + \psi(\frac{a+1}{2})] + \ln 2$ with $a = m/n$, one finds $A_m(0) \pm e^{i\pi a}B_m(0) = \mu(\frac{a}{2})$ and $\mu(\frac{1-a}{2})$, so $\prod_{m=1}^{n-1}\sqrt{A_m(0)^2-|B_m(0)|^2} = \prod_{m=1}^{n-1}\mu(\frac{m}{2n})$, giving (5.5). $\square$

### Corollary 1 (Growth of the ratio and radius of the leading series)
1. **Exponential failure of the geometric Padé ansatz:** For every $\bar b \in (-1,1)$, as $\chi\to\infty$,
   $$\frac{g_3(\chi,\bar b)}{g_2(\chi,\bar b)^2} = \frac{3\ln(\csc\pi r_0)\ln(\csc\pi r_1)}{A_1(\bar b)^2 - |B_1(\bar b)|^2}\exp\!\left(+\frac{\zeta(3)-\operatorname{Re}\operatorname{Li}_3(-e^{i\pi\bar b})}{6\pi^3}\chi\right)\bigl[1 + \mathcal{O}(\chi^{-1})\bigr] \to +\infty, \tag{5.6}$$
   where at $\bar b=0$ the exponent is $+\frac{7\zeta(3)}{24\pi^3}\chi$ and the prefactor is $\frac{(3/4)(\ln 2)^2}{\frac{3}{2}\ln 3(\frac{3}{2}\ln 3 - 2\ln 2)} \approx 0.835793084086$.
2. **Large-$n$ scaling and radius for leading coefficients:** For fixed $\bar b \in (-1,1)$, let $P_n(\bar b) := n\left(\frac{\pi(1-\bar b^2)}{16}\right)^{n-1}\prod_{m=1}^{n-1}(A_m(\bar b)^2 - |B_m(\bar b)|^2)^{-1/2}$ be the large-$\chi$ prefactor in (5.1). As $a \to 0^+$ (and symmetrically $a \to 1^-$), $A(a)^2 - |B(a)|^2 = \Theta(a)$ (at $\bar b=0$, $\mu(\frac{a}{2})\mu(\frac{1-a}{2}) \sim \frac{7\zeta(3)}{4}a$), so Euler–Maclaurin summation of $\frac{1}{2}\sum_{m=1}^{n-1}\ln(A_m^2-|B_m|^2)$ gives
   $$P_n(\bar b) \sim C(\bar b)\,n^{1/2}\,R(\bar b)^n \qquad (n\to\infty), \tag{5.7}$$
   with exact exponential growth rate
   $$R(\bar b) = \frac{\pi(1-\bar b^2)}{16}\exp\!\left(-\frac{1}{2}\int_0^1 \ln\Bigl(\mathcal{A}(a;\bar b)^2 - |\mathcal{B}(a;\bar b)|^2\Bigr)\,da\right), \tag{5.8}$$
   where $\mathcal{A}(a;\bar b) = -\gamma_{\mathrm{E}} - \frac{1}{2}[\psi(a)+\psi(1-a)] - \ln(2\cos\frac{\pi\bar b}{2})$ and $\mathcal{B}(a;\bar b) = -\frac{1}{2}[e^{2\pi i\tau_r}\Phi(e^{2\pi i\tau_r},1,1-a) + \Phi(e^{-2\pi i\tau_r},1,a)]$. Since $\Delta_n(\bar b) \to \Delta_\infty(\bar b) = \frac{\zeta(3)-\operatorname{Re}\operatorname{Li}_3(-e^{i\pi\bar b})}{2\pi^3}$ as $n\to\infty$, the large-$\chi$ leading series $\sum_{n=1}^\infty (-1)^{n-1} P_n(\bar b)e^{-\chi\Delta_n(\bar b)}\mathcal{A}_{\mathrm{cl}}^{n-1}$ has the finite radius of convergence
   $$\mathcal{A}_{\mathrm{cl}}^{\mathrm{rad}}(\bar b) = \frac{1}{R(\bar b)}, \tag{5.9}$$
   which evaluates numerically to $1/R(0) = 2.63573874\dots$ and $1/R(\pm 0.5) = 2.7904864\dots$. No passage of the $O(\chi^{-1})$ error through the $n$th root is used. The radius of the exact finite-$\chi$ series $R_A$ remains undetermined by this argument.

**Endpoint justification for (5.7).** Write $D(x)=\mathcal A(x)^2-|\mathcal B(x)|^2$ in the notation of (5.8). The lower bound following (4.3) also holds on $w\in[n,2n]$. With $u=w/n$, in a cell Fourier mode $x=m/n$, $T$ has diagonal $d$ and off-diagonal $-(s_0+s_1 e^{-2\pi ix})$ up to conjugation, where $s_0=\operatorname{csch}(u\tau_r)$ and $s_1=\operatorname{csch}(u(1-\tau_r))$. The sign change $\operatorname{diag}(q)$ is unitary within the mode. In units of $\chi/\pi$ the smaller eigenvalue of the quadratic block therefore dominates
$$\int_1^2\left[\frac{2}{d+|s_0+s_1 e^{2\pi ix}|}-\frac{2}{d+s_0+s_1}\right]\frac{du}{u}\ \ge\ c_*(\bar b)\sin^2(\pi x),\quad c_*(\bar b)>0.$$
The bound follows by rationalizing the difference of the moduli and using compactness of $1\le u\le2$. It extends from rational $x$ to the entire open interval by continuity of (5.3) and (5.4). The larger eigenvalue is at least $\mathcal A(x)\sim1/(2x)$ at zero. Thus $D(x)\gtrsim x$ there.

For the upper bound put $z=e^{2\pi i\tau_r}$. Isolating the pole gives
$$\mathcal B(x)=-\frac1{2x}-\frac12\sum_{k=1}^\infty\left(\frac{z^k}{k-x}+\frac{\bar z^k}{k+x}\right).$$
The constant sum converges by Dirichlet's test and the terms after subtraction of the constant are normally convergent for $|x|<1$ on compact subsets. Hence $\mathcal B(x)=-1/(2x)+\ln(2\sin\pi\tau_r)+i c_1x+O(x^2)$ for real $c_1$, while $\mathcal A(x)=1/(2x)-\ln(2\sin\pi\tau_r)+O(x^2)$ by (5.3). This gives $D(x)=O(x)$. Reflection gives the other endpoint, since $D(1-x)=D(x)$ by conjugation in the finite Fourier sum and continuity. Thus $D(x)/[x(1-x)]$ has a positive real-analytic extension through both endpoints. Apply Euler–Maclaurin to the log of this quotient and use $\prod_{m=1}^{n-1}(m/n)(1-m/n)=[(n-1)!/n^{n-1}]^2$ and Stirling's formula for the remaining term. The sum of logs is $n\int_0^1\ln D(x)\,dx+\ln n+\mathrm{const}+o(1)$, proving (5.7).

---

## 6. The linear Markovian realization problem and a single contour domain

### Theorem 7 (Doob / Lindquist–Picci Infinite-Rank Matsubara Obstruction)
*In the $\ell\to\infty$ fixed-$\chi$ Debye limit (in dimensionless thermal units $\beta = \hbar = 1$), the bath correlation function $C(t) = \langle \hat X(t)\hat X(0)\rangle_{\mathrm{eq}}$ decomposes for $t > 0$ as*
$$C(t) = (2\ell - i\chi)\,e^{-\frac{\chi}{\ell}t} + \sum_{k=1}^\infty \frac{2\chi}{\pi k}\,e^{-2\pi k t} + \mathcal{O}(\ell^{-1}) = (2\ell - i\chi)\,e^{-\frac{\chi}{\ell}t} - \frac{2\chi}{\pi}\ln\!\bigl(1 - e^{-2\pi t}\bigr) + \mathcal{O}(\ell^{-1}). \tag{6.1}$$
*Consequently:*
1. *The Drude decay rate is $x=\chi/\ell$ and its complex amplitude is $2\ell-i\chi+O(\ell^{-1})$.*
2. *Every Matsubara mode $k\ge 1$ has strictly positive real weight $c_k = \frac{2\chi}{\pi k} = \mathcal{O}(1)$ and finite decay rate $\nu_k = 2\pi k = \mathcal{O}(1)$. The summed two-sided power spectral density is*
   $$S_{\mathrm{Mats}}(\omega) = \int_{-\infty}^\infty e^{i\omega t} C_{\mathrm{Mats}}(|t|)\,dt = \sum_{k=1}^\infty \frac{8\chi}{\omega^2 + (2\pi k)^2} = \frac{4\chi}{\omega^2}\left[\frac{\omega}{2}\coth\!\left(\frac{\omega}{2}\right) - 1\right]. \tag{6.2}$$
3. *No stationary finite-dimensional linear Langevin model with stable drift, white noise and linear readout can realize this Matsubara spectrum exactly at $\chi>0$.*

**Proof.**
Evaluating $C(t) = \frac{1}{\pi}\int_0^\infty 4J_{\mathrm{D}}(\omega)[\coth(\omega/2)\cos(\omega t) - i\sin(\omega t)]\,d\omega$ by residues in the upper half-plane at $\omega = ix$ and $\omega = i2\pi k$ ($k\ge 1$) yields $c_0 = \ell x(\cot\frac{x}{2} - i) = 2\ell - i\chi + \mathcal{O}(\ell^{-1})$ with rate $\gamma_0 = x = \chi/\ell$, and $c_k = 4\ell x\frac{2\pi k}{(2\pi k)^2 - x^2} = \frac{2\chi}{\pi k} + \mathcal{O}(\ell^{-2})$ with rate $\nu_k = 2\pi k$. Summing $\sum_{k=1}^\infty \frac{e^{-2\pi kt}}{k} = -\ln(1-e^{-2\pi t})$ gives (6.1). Taking the Fourier transform term-by-term gives $\int_{-\infty}^\infty e^{i\omega t} e^{-2\pi k|t|}\,dt = \frac{4\pi k}{\omega^2+(2\pi k)^2}$; multiplying by $\frac{2\chi}{\pi k}$ cancels $\pi k$ and yields $\sum_{k=1}^\infty \frac{8\chi}{\omega^2+(2\pi k)^2}$, which by the partial-fraction expansion of $\coth(\omega/2)$ equals (6.2). Now suppose a $d$-dimensional stationary linear Markovian Langevin/Fokker–Planck system $d\mathbf{z} = -A\mathbf{z}\,dt + B\,d\mathbf{W}_t$ (with Hurwitz drift matrix $-A\in\mathbb{R}^{d\times d}$, noise matrix $B\in\mathbb{R}^{d\times m}$, and linear readout $\xi(t) = \mathbf{c}^\top \mathbf{z}(t)$) reproduced $C_{\mathrm{Mats}}(|t|)$. Taking the Fourier transform gives the exact power spectral density $S_\xi(\omega) = \mathbf{c}^\top (A + i\omega I)^{-1} B B^\top (A^\top - i\omega I)^{-1}\mathbf{c}$, which is a rational function of $\omega$ with at most $2d$ poles in $\mathbb{C}$. By contrast, $S_{\mathrm{Mats}}(\omega)$ in (6.2) has infinitely many simple poles at $\omega = \pm 2\pi i k$ ($k \in \mathbb{Z}_{>0}$) with nonzero residues $\mp 4i\chi/(2\pi k)$, a contradiction for every finite $d \ge 1$ and every $\chi > 0$. $\square$



### Proposition 2 (The $\mathcal A_{\tau\tau}$ rectangle)
*At fixed $(\chi,\bar b,\mathcal A_{\rm cl})$ only the imaginary-time rectangle is evaluated here. Its classical exponent agrees with the second-order barrier, and the normalized contribution has a positive finite limit.*

**Proof.**
Write $u_0 = z_0/(\beta\hbar)$, $u_1 = z_1/(\beta\hbar)$, $u_z = \tau_p + i\tilde s$, and $q_{\mathrm{cl}}(u) = u(1-u)$. Direct expansion of
$$q_{\mathrm{cl}}(1-u_z-u_0) + q_{\mathrm{cl}}(u_1) + q_{\mathrm{cl}}(u_0) + q_{\mathrm{cl}}(u_z-u_1) - q_{\mathrm{cl}}(u_z+u_0-u_1) - q_{\mathrm{cl}}(u_0+u_1) - \bar b u_z$$
cancels all linear and quadratic terms in $(u_0,u_1)$, leaving identically $u_z(1-u_z) - \bar b u_z = \frac{(1-\bar b)^2}{4} + \tilde s^2$. On the real imaginary-time square $\mathcal{A}_{\tau\tau} = [0,\tau_r/2]\times[0,\tau_p/2]$ of Trenins & Richardson's Eq. (43), the limiting contribution to $\tilde k_{4B}/\tilde k_2$ is therefore
$$\left.\frac{\tilde k_{4B}}{\tilde k_2}\right|_{\mathcal{A}_{\tau\tau}} \to 2\delta^2\int_0^{\tau_r/2} du_0 \int_0^{\tau_p/2} du_1\, e^{-\mathcal{F}_{4B}(u_0,u_1;\chi,\bar b)} = \frac{\chi(1-\bar b^2)}{2\pi}\mathcal{A}_{\mathrm{cl}}\int_0^{\tau_r/2}\!\int_0^{\tau_p/2} e^{-\mathcal{F}_{4B}}\,du_0\,du_1,$$
which is strictly positive and $\mathcal{O}(\chi\mathcal{A}_{\mathrm{cl}})$ (at $\bar b=0$, evaluating to $0.00987, 0.16939, 0.37924 \times \mathcal{A}_{\mathrm{cl}}$ at $\chi = 1, 20, 60$). Here $\mathcal F_{4B}$ is $\chi$ times the same signed sum of six $K$ terms in place of $q_{\rm cl}$ above, evaluated at $u_z=\tau_p$, less $\chi K(\tau_p)$. The real endpoint values use $K(0)=K(1)=0$. On the compact rectangle the estimates of (1.3) extend to real endpoints by the same small-$w$ expansion and the bounded large-$w$ hyperbolic quotient, so the limiting integrand is continuous and positive. $\square$

This calculation leaves the mixed domains and $\mathcal A_{tt}$, including possible cancellation against $k_{4A}$, open. It cannot decide whether full HEOM rates differ from $R_A$.

---

## 7. Numerical Verification Summary

Numerical checks in `verify_all.py` illustrate selected consequences of the derivations. The output is archived in `verification_output.txt`.
1. Holomorphic $Q_{\mathrm{D}}/\hbar = \ell u(1-u) + \chi K(u) + \mathcal{O}(\ell^{-1})$, $K''(r) = \frac{2}{\pi}\ln(2\sin\pi r)$, and Brownian-oscillator $\mathcal{O}(\Omega^2/\gamma^2)$ convergence ($\gamma/\Omega = 8,16,32,64$).
2. Exact $\mathcal{O}(\ell)$ cancellation and cubic diffusive positivity identity for $n=2,3,4,5$ and $\bar b\in\{-0.5,0,0.5\}$.
3. Finite-$\ell$ cutoff convergence $\mathcal{A}_Q^{(T)}/\mathcal{A}_{\mathrm{cl}} \to g_2(\chi,\bar b) + \mathcal{O}(\ell^{-1})$ across $\ell\in\{20,60,180,540\}$, $\chi\in\{1,10,20,60\}$, and $\bar b\in\{-0.5,0,0.5\}$.
4. Exact benchmarks $g_2(1,0)=0.77093448$, $g_2(20,0)=0.43252582$, $g_2(60,0)=0.20891589$; small-$\chi$ $\chi^{1/3}$ law over $\chi\in[10^{-5},10^{-1}]$ (relative error $\le 4\times 10^{-5}$ at $\chi=10^{-5}$); large-$\chi$ law over $\chi\in[20,500]$ (relative error $6.8\times 10^{-4}$ at $\bar b=0$, confirming $\mathcal{O}(\chi^{-2})$ cancellation).
5. All-$n$ block-circulant prefactor and $\Delta_n(\bar b)$ verification for $n=2,3,4,5$, $\bar b\in\{-0.5,0,0.5\}$ (to $< 10^{-12}$); global minimum inequality for $n=2,3,4$; finite-barrier $n=3$ benchmark at $x=1,\ell=60,\bar b=0$ reproducing $(\tilde k_{6A}/\tilde k_2)/(\tilde k_{4A}/\tilde k_2)^2 \approx 1.28$ and converging as $\mathcal{O}(\ell^{-1})$ across $\ell=60,180,540$ to the $\ell\to\infty$ limit $1.654$; large-$\chi$ IS-MC confirmation for $n=3,4$ at $\chi=500$; and leading-series radii $1/R(0)=2.6357387$, $1/R(\pm 0.5)=2.7904864$.
6. Drude pole, $S_{\rm Mats}$, zero-bias ratio prefactor, cyclic matrix identities and the $\mathcal A_{\tau\tau}$ integral.

---

## References

1. G. Trenins and J. O. Richardson, *Nonadiabatic instanton rate theory beyond the golden-rule limit*, J. Chem. Phys. **156**, 174115 (2022), doi:10.1063/5.0088518, arXiv:2202.08874.
2. R. A. Zarotiadis, J. E. Lawrence, and J. O. Richardson, *Nonadiabatic ring-polymer instanton rate theory: a generalised dividing-surface approach*, J. Chem. Phys. **163**, 044114 (2025), arXiv:2505.04770.
3. *Nonadiabatic ImF instanton rate theory*, J. Chem. Phys. **164** (2026), doi:10.1063/5.0294049.
4. *Kinetically constrained ring-polymer molecular dynamics extended to all regimes of electronic coupling*, J. Chem. Phys. **165** (2026), doi:10.1063/5.0346874.
5. *Uniform instanton theory for bridge-mediated nonadiabatic tunneling*, arXiv:2610.03462 (2026).
