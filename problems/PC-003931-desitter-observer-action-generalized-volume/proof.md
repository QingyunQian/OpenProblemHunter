# Action and Generalized Volume for Timelike Observer Anchoring in de Sitter Space (`PC-003931`)

## 1. Setup and Conventions

We work in pure $(d+1)$-dimensional de Sitter spacetime $\mathrm{dS}_{d+1}$ ($d \ge 2$) of curvature radius $L > 0$, governed by Einstein–Hilbert gravity with positive cosmological constant:
$$
R_{\mu\nu\rho\sigma} = \frac{1}{L^2}(g_{\mu\rho}g_{\nu\sigma} - g_{\mu\sigma}g_{\nu\rho}), \qquad R_{\mu\nu} = \frac{d}{L^2}g_{\mu\nu}, \qquad R = \frac{d(d+1)}{L^2}, \qquad \Lambda = \frac{d(d-1)}{2L^2}.
$$
In static-patch coordinates $(t, r, \Omega_{d-1})$ covering the right static patch $0 \le r < L$, the metric is
$$
ds^2 = -f(r)\,dt^2 + \frac{dr^2}{f(r)} + r^2\,d\Omega_{d-1}^2, \qquad f(r) = 1 - \frac{r^2}{L^2},
$$
where $d\Omega_{d-1}^2$ is the round metric on the unit $(d-1)$-sphere of area $\Omega_{d-1} = 2\pi^{d/2}/\Gamma(d/2)$. The Gibbons–Hawking entropy and temperature of the cosmological horizon $r = L$ are
$$
S_{\mathrm{dS}} = \frac{\Omega_{d-1} L^{d-1}}{4 G_N}, \qquad T_{\mathrm{dS}} = \frac{1}{2\pi L}.
$$
Along the central geodesic $r = 0$, $f(0) = 1$, so the static coordinate $t$ coincides with the observer's proper time. By time-translation invariance of the static patch, we place the two anchor events symmetrically at
$$
p = \left(t = -\frac{\tau}{2},\; r = 0\right), \qquad q = \left(t = +\frac{\tau}{2},\; r = 0\right), \qquad \tau > 0.
$$
We define the tortoise coordinate normalized at the central geodesic $r = 0$ and the associated Eddington–Finkelstein null coordinates:
$$
r_*(r) = \int_0^r \frac{dr'}{f(r')} = L\operatorname{artanh}\!\left(\frac{r}{L}\right) = \frac{L}{2}\ln\frac{L+r}{L-r}, \qquad u = t - r_*(r), \qquad v = t + r_*(r).
$$

---

## 2. Part I: Causal-Diamond Complexity = Action (`CA`) for All $d \ge 2$

### 2.1. Geometry of the Observer Causal Diamond $D(p,q)$

The causal diamond $D(p,q) = J^+(p) \cap J^-(q)$ consists of all static-patch points satisfying $u \ge -\tau/2$ and $v \le +\tau/2$:
$$
D(p,q) = \left\{(t, r, \Omega) : 0 \le r \le r_J(\tau),\; -\frac{\tau}{2} + r_*(r) \le t \le \frac{\tau}{2} - r_*(r)\right\},
$$
where the equatorial codimension-two null–null joint $\mathcal{J}$ lies at $t = 0$ and radius
$$
r_J(\tau) = L\tanh\!\left(\frac{\tau}{2L}\right) \in (0, L), \qquad x_J \equiv \frac{r_J(\tau)}{L} = \tanh\!\left(\frac{\tau}{2L}\right),
$$
with
$$
f(r_J) = 1 - x_J^2 = \operatorname{sech}^2\!\left(\frac{\tau}{2L}\right), \qquad \frac{dr_J}{d\tau} = \frac{f(r_J)}{2}.
$$
The boundary $\partial D(p,q)$ consists purely of two null light-cone segments—the future cone $\mathcal{N}_+ = \{v = \tau/2,\; 0 \le r \le r_J\}$ and the past cone $\mathcal{N}_- = \{u = -\tau/2,\; 0 \le r \le r_J\}$—intersecting smoothly on the $(d-1)$-sphere $\mathcal{J} = \{t = 0,\; r = r_J\}$. Crucially, the central geodesic segment $\{r = 0,\; |t| < \tau/2\}$ lies in the smooth interior of $D(p,q)$ and is **not** a spacetime boundary in any dimension $d \ge 2$.

To treat the conical vertices $p$ and $q$ rigorously without puncturing the smooth interior worldline $r = 0$, we regulate $D(p,q)$ by slicing off the tips with constant-$t$ spacelike disks $B_\delta^\pm = \{t = \pm(\tau/2 - \delta),\; 0 \le r \le r_\delta\}$ where $r_\delta = L\tanh(\delta/L)$ and $0 < \delta < \tau/2$, yielding the regulated domain $D_\delta(p,q)$, and then take $\delta \to 0^+$.

### 2.2. Exact Evaluation of the LMPS Gravitational Action

Following Lehner–Myers–Poisson–Sorkin (LMPS, `arXiv:1609.00207`, Appendix B and Appendix C), the gravitational action on $D_\delta(p,q)$ with fixed counterterm length scale $\ell_{\mathrm{ct}} > 0$ is
$$
I_{\mathrm{WDW}}[D_\delta] = I_{\mathrm{EH}+\Lambda} + I_{\mathrm{GHY}} + I_{\mathrm{NB}} + I_{\mathrm{joints}} + I_{\mathrm{ct}}.
$$

**1. Bulk Einstein–Hilbert + cosmological term $I_{\mathrm{EH}+\Lambda}$.**
Since $R - 2\Lambda = 2d/L^2$ and $\sqrt{-g} = r^{d-1}\sqrt{\gamma_{S^{d-1}}}$, the spacetime volume of $D(p,q)$ is
$$
V_{\mathrm{WDW}}(\tau) = 2\Omega_{d-1}\int_0^{r_J(\tau)} r^{d-1}\left(\frac{\tau}{2} - r_*(r)\right)dr.
$$
Integrating by parts (using $\tau/2 - r_*(r_J) = 0$ and $r^d|_{r=0} = 0$, with $r_*'(r) = 1/(1 - r^2/L^2)$) gives
$$
V_{\mathrm{WDW}}(\tau) = \frac{2\Omega_{d-1}}{d}\int_0^{r_J(\tau)} \frac{r^d\,dr}{1 - r^2/L^2} = \frac{2\Omega_{d-1} L^{d+1}}{d}\int_0^{x_J} \frac{x^d}{1 - x^2}\,dx.
$$
The bulk action is therefore
$$
I_{\mathrm{EH}+\Lambda}(\tau) = \frac{1}{16\pi G_N}\int_{D(p,q)} \sqrt{-g}\,(R - 2\Lambda)\,d^{d+1}x = \frac{d}{8\pi G_N L^2} V_{\mathrm{WDW}}(\tau) = \frac{S_{\mathrm{dS}}}{\pi} \int_0^{x_J} \frac{x^d}{1 - x^2}\,dx.
$$
Using the partial-fraction recursion $x^d/(1 - x^2) = x^{d-2}/(1 - x^2) - x^{d-2}$, this integral evaluates in elementary closed form for every integer $d \ge 2$:
$$
\int_0^{x_J} \frac{x^d}{1 - x^2}\,dx = \begin{cases}
\dfrac{\tau}{2L} - \displaystyle\sum_{k=0}^{m-1} \frac{x_J^{2k+1}}{2k+1}, & d = 2m \;\;(m \ge 1), \\[12pt]
\ln\cosh\!\left(\dfrac{\tau}{2L}\right) - \displaystyle\sum_{k=0}^{m-1} \frac{x_J^{2k+2}}{2k+2}, & d = 2m+1 \;\;(m \ge 1).
\end{cases}
$$
Moreover, the bulk action on $D_\delta$ differs from $I_{\mathrm{EH}+\Lambda}(\tau)$ by $O(\delta^{d+1}) \to 0$.

**2. Gibbons–Hawking–York term $I_{\mathrm{GHY}}$ on the tip caps $B_\delta^\pm$.**
Every constant-$t$ hypersurface in static de Sitter coordinates is time-reflection symmetric and therefore totally geodesic ($K_{ab} = 0$, $K = 0$). Hence
$$
I_{\mathrm{GHY}}(B_\delta^+) = I_{\mathrm{GHY}}(B_\delta^-) = 0 \qquad \text{identically for every } \delta > 0 \text{ and every } d \ge 2.
$$

**3. Null boundary term $I_{\mathrm{NB}}$.**
Choose future-directed null one-forms on $\mathcal{N}_+$ and $\mathcal{N}_-$ with arbitrary positive normalization constants $\alpha_+, \alpha_- > 0$:
$$
k_{+,\mu}\,dx^\mu = -\alpha_+ dv = -\alpha_+\!\left(dt + \frac{dr}{f(r)}\right), \qquad k_{-,\mu}\,dx^\mu = -\alpha_- du = -\alpha_-\!\left(dt - \frac{dr}{f(r)}\right).
$$
Raising indices gives the future-directed tangent vectors
$$
k_+^\mu\partial_\mu = \frac{\alpha_+}{f(r)}\partial_t - \alpha_+\partial_r, \qquad k_-^\mu\partial_\mu = \frac{\alpha_-}{f(r)}\partial_t + \alpha_-\partial_r.
$$
Because $k_{\pm,\mu}$ are exact one-forms, $\nabla_\mu k_{\pm,\nu} = \nabla_\nu k_{\pm,\mu}$, hence $k_\pm^\mu\nabla_\mu k_{\pm,\nu} = \frac{1}{2}\nabla_\nu(k_\pm^2) = 0$. Both null boundaries are affinely parametrized ($\kappa_\pm = 0$) with $d\lambda_+ = -dr/\alpha_+$ (increasing as $r$ decreases from $r_J$ to $r_\delta$) and $d\lambda_- = +dr/\alpha_-$ (increasing as $r$ increases from $r_\delta$ to $r_J$). Therefore
$$
I_{\mathrm{NB}} = 0.
$$

**4. Codimension-two joint terms $I_{\mathrm{joints}}$.**
- *Equatorial null–null joint $\mathcal{J}$ at $(t=0, r=r_J)$:* Since $D_\delta$ lies to the past of $\mathcal{N}_+$ and $\mathcal{J}$ is the past end of $\mathcal{N}_+$ (equivalently, $D_\delta$ lies to the future of $\mathcal{N}_-$ and $\mathcal{J}$ is the future end of $\mathcal{N}_-$), the LMPS sign rule gives $\mathrm{sign}(\mathcal{J}) = -1$. With $k_+ \cdot k_- = g^{\mu\nu} k_{+,\mu} k_{-,\nu} = -2\alpha_+\alpha_- / f(r_J)$, we obtain
  $$
  I_{\mathrm{joint}}(\mathcal{J}) = -\frac{\Omega_{d-1} r_J^{d-1}}{8\pi G_N}\ln\!\left|\frac{k_+\cdot k_-}{2}\right| = -\frac{\Omega_{d-1} r_J^{d-1}}{8\pi G_N}\ln\!\left(\frac{\alpha_+\alpha_-}{f(r_J)}\right).
  $$
- *Tip spacelike–null joints $\mathcal{J}_\delta^\pm = \partial B_\delta^\pm$ at $r = r_\delta$:* The future-directed unit normal to $B_\delta^\pm$ is $n_\mu dx^\mu = -\sqrt{f(r_\delta)}\,dt$, so $|n \cdot k_\pm| = \alpha_\pm/\sqrt{f(r_\delta)}$. At $\mathcal{J}_\delta^+$ ($\mathcal{J}_\delta^-$), $D_\delta$ lies to the past (future) of $\mathcal{N}_+$ ($\mathcal{N}_-$) and the joint is at the future (past) end of $\mathcal{N}_+$ ($\mathcal{N}_-$), giving $\mathrm{sign}(\mathcal{J}_\delta^\pm) = +1$. Thus
  $$
  I_{\mathrm{joint}}(\mathcal{J}_\delta^+) + I_{\mathrm{joint}}(\mathcal{J}_\delta^-) = +\frac{\Omega_{d-1} r_\delta^{d-1}}{8\pi G_N}\ln\!\left(\frac{\alpha_+\alpha_-}{f(r_\delta)}\right).
  $$

**5. Null reparametrization counterterm $I_{\mathrm{ct}}$.**
The null expansion scalars $\Theta_\pm = \frac{1}{\sqrt{\gamma}}\frac{d\sqrt{\gamma}}{d\lambda_\pm}$ are
$$
\Theta_+ = -\frac{(d-1)\alpha_+}{r} < 0, \qquad \Theta_- = +\frac{(d-1)\alpha_-}{r} > 0.
$$
With $\mathrm{sign}(\mathcal{N}_-) = +1$ and $\mathrm{sign}(\mathcal{N}_+) = -1$, the LMPS reparametrization counterterm at fixed length scale $\ell_{\mathrm{ct}} > 0$ is
$$
I_{\mathrm{ct}}[D_\delta] = \frac{1}{8\pi G_N}\left(\int_{\mathcal{N}_-} d\lambda_-\,d\Omega\,\sqrt{\gamma}\,\Theta_-\ln(\ell_{\mathrm{ct}}|\Theta_-|) - \int_{\mathcal{N}_+} d\lambda_+\,d\Omega\,\sqrt{\gamma}\,\Theta_+\ln(\ell_{\mathrm{ct}}|\Theta_+|)\right).
$$
Substituting $d\lambda_- = dr/\alpha_-$ (over $r \in [r_\delta, r_J]$) and $d\lambda_+ = -dr/\alpha_+$ (over $r: r_J \to r_\delta$, flipping limits to $[r_\delta, r_J]$), both boundaries contribute identically with positive sign:
$$
I_{\mathrm{ct}}[D_\delta] = \frac{\Omega_{d-1}}{8\pi G_N}\int_{r_\delta}^{r_J} (d-1) r^{d-2}\left[\ln\!\left(\frac{(d-1)\alpha_+\ell_{\mathrm{ct}}}{r}\right) + \ln\!\left(\frac{(d-1)\alpha_-\ell_{\mathrm{ct}}}{r}\right)\right]dr.
$$
Using the elementary antiderivative $\int (d-1)r^{d-2}\ln(C/r)\,dr = r^{d-1}\!\left(\ln\frac{C}{r} + \frac{1}{d-1}\right)$, we evaluate $I_{\mathrm{ct}}[D_\delta]$ in closed form:
$$
I_{\mathrm{ct}}[D_\delta] = \frac{\Omega_{d-1}}{8\pi G_N}\left[r^{d-1}\left(\frac{2}{d-1} + 2\ln((d-1)\ell_{\mathrm{ct}}) + \ln\frac{\alpha_+\alpha_-}{r^2}\right)\right]_{r_\delta}^{r_J}.
$$

**6. Exact reparametrization invariance at finite $\delta > 0$ and the $\delta \to 0^+$ limit.**
Summing $I_{\mathrm{joints}} + I_{\mathrm{ct}}$ at finite $\delta > 0$, all dependence on $(\alpha_+, \alpha_-)$ cancels **identically**:
$$
I_{\mathrm{joints}}[D_\delta] + I_{\mathrm{ct}}[D_\delta] = \frac{\Omega_{d-1}}{8\pi G_N}\left[r^{d-1}\left(\frac{2}{d-1} + \ln\frac{(d-1)^2 \ell_{\mathrm{ct}}^2\, f(r)}{r^2}\right)\right]_{r_\delta}^{r_J}.
$$
Since $d - 1 \ge 1$ for every $d \ge 2$, the lower endpoint $r_\delta = L\tanh(\delta/L) \sim \delta$ satisfies
$$
r_\delta^{d-1}\left(\frac{2}{d-1} + \ln\frac{(d-1)^2 \ell_{\mathrm{ct}}^2\, f(r_\delta)}{r_\delta^2}\right) = O(\delta^{d-1}\ln\delta) \xrightarrow{\delta\to 0^+} 0 \qquad \forall\, d \ge 2.
$$
Finally, noting that $\frac{f(r_J)}{r_J^2} = \frac{\operatorname{sech}^2(\tau/(2L))}{L^2\tanh^2(\tau/(2L))} = \frac{1}{L^2\sinh^2(\tau/(2L))}$ and $\frac{\Omega_{d-1} L^{d-1}}{8\pi G_N} = \frac{S_{\mathrm{dS}}}{2\pi}$, we obtain the exact Theorem 1.

---

### Theorem 1 (Causal-Diamond Gravitational Action in Pure $\mathrm{dS}_{d+1}$ for All $d \ge 2$)

For every integer $d \ge 2$, every fixed counterterm length scale $\ell_{\mathrm{ct}} > 0$, and every proper-time separation $\tau > 0$:

1. **Exact finite-$\tau$ closed form:**
   $$
   I_{\mathrm{WDW}}(\tau) = \frac{S_{\mathrm{dS}}}{\pi}\left\{\int_0^{x_J} \frac{x^d}{1 - x^2}\,dx + x_J^{d-1}\left[\frac{1}{d-1} + \ln\!\left(\frac{(d-1)\ell_{\mathrm{ct}}}{L}\right) - \ln\sinh\!\left(\frac{\tau}{2L}\right)\right]\right\}, \qquad x_J = \tanh\!\left(\frac{\tau}{2L}\right).
   $$
   In particular, $I_{\mathrm{WDW}}(\tau)$ is strictly finite and real-analytic on $(0, \infty)$.

2. **Exact action growth rate (identical bulk–boundary non-logarithmic cancellation):**
   $$
   \frac{dI_{\mathrm{WDW}}}{d\tau} = \frac{(d-1) S_{\mathrm{dS}}}{2\pi L}\tanh^{d-2}\!\left(\frac{\tau}{2L}\right)\operatorname{sech}^2\!\left(\frac{\tau}{2L}\right)\ln\!\left(\frac{(d-1)\ell_{\mathrm{ct}}}{L\sinh\!\left(\frac{\tau}{2L}\right)}\right).
   $$

3. **Small-$\tau$ and finite-$\tau$ profile:** As $\tau \to 0^+$,
   $$
   I_{\mathrm{WDW}}(\tau) = \frac{S_{\mathrm{dS}}}{\pi}\left(\frac{\tau}{2L}\right)^{d-1}\left[\ln\!\left(\frac{2(d-1)\ell_{\mathrm{ct}}}{\tau}\right) + \frac{1}{d-1} + O\!\left(\frac{\tau^2}{L^2}\right)\right] \xrightarrow{\tau\to 0^+} 0.
   $$
   For $d \ge 3$, $dI_{\mathrm{WDW}}/d\tau \to 0$ as $\tau \to 0^+$ ($I_{\mathrm{WDW}} \in C^1([0,\infty))$), whereas for $d = 2$, $dI_{\mathrm{WDW}}/d\tau \sim \frac{S_{\mathrm{dS}}}{2\pi L}\ln(2\ell_{\mathrm{ct}}/\tau) \to +\infty$ logarithmically while $I_{\mathrm{WDW}}(\tau) \to 0$ continuously. For every $d \ge 2$, $I_{\mathrm{WDW}}(\tau)$ rises monotonically from $0$ to a unique finite positive maximum at $\tau_* = 2L\operatorname{arsinh}((d-1)\ell_{\mathrm{ct}}/L)$ and decreases monotonically for all $\tau > \tau_*$.

4. **Exact finite late-time plateau and exponentially vanishing slope ($\tau \to \infty$):**
   $$
   I_\infty \equiv \lim_{\tau\to\infty} I_{\mathrm{WDW}}(\tau) = \frac{S_{\mathrm{dS}}}{\pi}\left[\frac{1}{d-1} - \frac{1}{2}\left(\psi\!\left(\frac{d+1}{2}\right) + \gamma_E\right) + \ln\!\left(\frac{(d-1)\ell_{\mathrm{ct}}}{L}\right)\right] < \infty,
   $$
   where $\psi$ is the digamma function and $\gamma_E$ is the Euler–Mascheroni constant (explicitly, $I_\infty = \frac{S_{\mathrm{dS}}}{\pi}\ln(2\ell_{\mathrm{ct}}/L)$ for both $d = 2$ and $d = 3$). The approach to $I_\infty$ is exponentially fast:
   $$
   I_{\mathrm{WDW}}(\tau) - I_\infty = \frac{(d-1) S_{\mathrm{dS}}}{\pi}\left[\frac{\tau}{L} + 1 - 2\ln\!\left(\frac{2(d-1)\ell_{\mathrm{ct}}}{L}\right)\right]e^{-\tau/L} + O(\tau e^{-2\tau/L}),
   $$
   $$
   \frac{dI_{\mathrm{WDW}}}{d\tau} = -\frac{(d-1) S_{\mathrm{dS}}}{\pi L}\left[\frac{\tau}{L} - 2\ln\!\left(\frac{2(d-1)\ell_{\mathrm{ct}}}{L}\right)\right]e^{-\tau/L} + O(\tau e^{-2\tau/L}) \xrightarrow{\tau\to\infty} 0.
   $$

*Proof of parts (2)–(4).* Set $u = \tau/(2L)$ so $x_J = \tanh u$, $dx_J/du = 1 - x_J^2$, and $(\ln\sinh u)' = 1/x_J$. Differentiating the curly bracket of part (1) with respect to $u$:
$$
\frac{d}{du}\left\{\int_0^{x_J}\frac{x^d\,dx}{1-x^2} + x_J^{d-1}\left[\frac{1}{d-1} + \ln\frac{(d-1)\ell_{\mathrm{ct}}}{L} - \ln\sinh u\right]\right\}
= x_J^d + (d-1)x_J^{d-2}(1 - x_J^2)\left[\frac{1}{d-1} + \ln\frac{(d-1)\ell_{\mathrm{ct}}}{L\sinh u}\right] - x_J^{d-2}.
$$
Since $x_J^d + x_J^{d-2}(1 - x_J^2) - x_J^{d-2} \equiv 0$, only the logarithmic term survives, giving part (2). For part (4), note that $\ln\sinh u = u - \ln 2 + \ln(1 - e^{-2u})$ and $x_J^{d-1} = 1 - 2(d-1)e^{-2u} + O(e^{-4u})$. In the even case $d = 2m$, $\int_0^{x_J}\frac{x^{2m}}{1-x^2}dx - \ln\sinh u \to \ln 2 - \sum_{k=0}^{m-1}\frac{1}{2k+1} = -\frac{1}{2}(\psi(m+\frac{1}{2}) + \gamma_E)$ (using $\psi(\frac{1}{2}) = -\gamma_E - 2\ln 2$ and $\psi(z+1) = \psi(z) + 1/z$). In the odd case $d = 2m+1$, $\ln\cosh u - \ln\sinh u \to 0$, so $\int_0^{x_J}\frac{x^{2m+1}}{1-x^2}dx - \ln\sinh u \to -\frac{1}{2}\sum_{j=1}^m\frac{1}{j} = -\frac{1}{2}(\psi(m+1) + \gamma_E)$. Thus both parities unify to the digamma expression for $I_\infty$. Expanding part (2) with $\operatorname{sech}^2 u = 4e^{-2u} + O(e^{-4u})$ and integrating from $\tau$ to $\infty$ yields the exact exponential tails. $\square$

### 2.3. Resolution of the $d = 2$ Central-Limit Subtlety in Fang et al. (`2606.03049`, Appendix A)

In Fang et al. (`arXiv:2606.03049`, Appendix A), pure $\mathrm{dS}_{d+1}$ is first anchored at a stretched radius $r_{\mathrm{st}} > 0$; for $\tau > \tau_c = 2r_*(r_{\mathrm{st}})$, the left null sheets reach $r = 0$, and the authors regulate $r = 0$ by excising a timelike cylinder $r = \varepsilon \to 0^+$ with outward normal $s_\mu dx^\mu = -dr/\sqrt{f(\varepsilon)}$ (pointing toward smaller $r$) and extrinsic curvature
$$
K(\varepsilon) = \nabla_\mu s^\mu = -\frac{1}{\sqrt{f(\varepsilon)}}\left(\frac{f'(\varepsilon)}{2} + \frac{(d-1)f(\varepsilon)}{\varepsilon}\right).
$$
Evaluating the GHY integral on this excised worldtube over $t \in [-\tau/2 + r_*(\varepsilon),\, \tau/2 - r_*(\varepsilon)]$ gives
$$
I_{\mathrm{GHY}}(r = \varepsilon) = \frac{1}{8\pi G_N}\int dt\,d\Omega_{d-1}\,\varepsilon^{d-1}\sqrt{f(\varepsilon)}\,K(\varepsilon) = -\frac{\Omega_{d-1}}{8\pi G_N}\left(\tau - 2r_*(\varepsilon)\right)\left[(d-1)\varepsilon^{d-2}f(\varepsilon) + \frac{1}{2}\varepsilon^{d-1}f'(\varepsilon)\right].
$$
- **For $d \ge 3$:** $\varepsilon^{d-2} \to 0$, so $\lim_{\varepsilon\to 0^+} I_{\mathrm{GHY}}(r = \varepsilon) = 0$. Fang et al.'s Eq. (108) holds verbatim, and taking their central limit $r_{\mathrm{st}} \to 0^+$ reproduces Theorem 1 with zero late-time slope.
- **For $d = 2$ ($\mathrm{dS}_3$):** $\varepsilon^{d-2} = 1$, $f(0) = 1$, and $\Omega_1 = 2\pi$, so
  $$
  \lim_{\varepsilon\to 0^+} I_{\mathrm{GHY}}(r = \varepsilon) = -\frac{2\pi}{8\pi G_N}\tau = -\frac{\tau}{4G_N} \neq 0!
  $$
  Thus Fang et al.'s Eq. (108) fails literally in $d = 2$ if a worldtube $r < \varepsilon$ is excised without restoring its interior. However, this $-\tau/(4G_N)$ term is purely a **2D Gauss–Bonnet puncture artifact** (independent of $L$, surviving identically in flat $\mathbb{R}^{2,1}$): by LMPS additivity (`arXiv:1609.00207`, Sec. 2.6), the true causal diamond satisfies $I[D] = I[D \setminus C_\varepsilon] + I[C_\varepsilon]$, where the smooth excised solid cylinder $C_\varepsilon = \{r \le \varepsilon,\, |t| \le \tau/2 - r_*(\varepsilon)\}$ has opposite outward normal $+dr/\sqrt{f(\varepsilon)}$ and contributes
  $$
  \lim_{\varepsilon\to 0^+} I[C_\varepsilon] = \lim_{\varepsilon\to 0^+} I_{\mathrm{GHY}}(\partial C_\varepsilon) = +\frac{\tau}{4G_N},
  $$
  cancelling the excised-tube GHY term identically. Our non-puncturing constant-$t$ tip cutoff $D_\delta$ avoids this artifact completely and confirms that the true gravitational action of $D(p,q)$ satisfies Theorem 1—finite at finite $\tau$ with finite late-time plateau $I_\infty(d=2) = \frac{L}{2G_N}\ln(2\ell_{\mathrm{ct}}/L)$ and **zero late-time slope**—in **every** dimension $d \ge 2$.

---

## 3. Part II: Codimension-One Observer-Anchored Complexity = Anything (`CAny`) for All $d \ge 2$

### 3.1. Branch, Normalization, and Exact Hypersurface Geometry

Consider a codimension-one Complexity = Anything (`CAny`) prescription (Belin–Myers–Ruan–Sárosi–Speranza, `arXiv:2111.02429`, `arXiv:2210.09647`) adapted to observer-anchored timelike hypersurfaces $\Sigma$ in pure $\mathrm{dS}_{d+1}$ ending at $p = (-\tau/2, 0)$ and $q = (+\tau/2, 0)$ (Mohan–Sybesma, `arXiv:2508.10093`).

**Branch and normalization:** For any timelike codimension-one hypersurface $\Sigma$ with induced metric $h_{ab}$ of signature $(-, +, \dots, +)$, $\det h_{ab} < 0$. We fix:
1. The positive square-root branch $\sqrt{h} \equiv +i\sqrt{-h}$ (choosing $\sqrt{-1} = +i$);
2. The canonical outward-pointing spacelike unit normal $n^\mu$ ($n_\mu n^\mu = +1$), uniquely determined as the normal pointing away from the enclosed central worldline segment $r = 0$ toward the cosmological horizon $r = L$;
3. The imaginary reference length scale $\ell_r = i\ell_{\mathrm{ref}}$ ($\ell_{\mathrm{ref}} > 0$), chosen either as the dS curvature scale $\ell_{\mathrm{ref}} = L$ or as Mohan–Sybesma's min-max horizon-to-accumulation proper distance $\ell_{\mathrm{ref}} = L\arccos(r_a/L)$ (both yield identical qualitative behavior and differ only by the $O(1)$ dimensionless factor $\arccos(r_a/L)$).

With this branch choice, the factors of $i$ cancel identically, yielding the manifestly real codimension-one observables
$$
\mathcal{C}_{F_1, F_2}(\tau) = \frac{1}{G_N \ell_{\mathrm{ref}}} \int_{\Sigma_{F_2}(\tau)} d^d\sigma\,\sqrt{-h}\,F_1(g_{\mu\nu}; X^\mu), \qquad \delta_X \mathcal{W}_{F_2}[\Sigma] = 0, \qquad \mathcal{W}_{F_2}[\Sigma] = \int_\Sigma d^d\sigma\,\sqrt{-h}\,F_2(g_{\mu\nu}; X^\mu),
$$
where $\Sigma_{F_2}(\tau)$ is the smooth, time-reflection-symmetric, $S^{d-1}$-symmetric timelike extremal hypersurface anchored at $p, q$ ($r(\pm\tau/2) = 0$) lying inside the static patch $0 \le r < L$.

**Necessity of intrinsic/extrinsic embedding dependence:** Because pure $\mathrm{dS}_{d+1}$ is maximally symmetric, every bulk spacetime curvature scalar ($R$, $R_{\mu\nu}R^{\mu\nu}$, $C_{\mu\nu\rho\sigma}C^{\mu\nu\rho\sigma} = 0$, etc.) is a constant independent of the embedding $X^\mu(\sigma)$. Hence any prescription with genuinely embedding-dependent $F_1$ or $F_2$ must incorporate intrinsic and/or extrinsic geometric invariants of $\Sigma$, built from $h_{ab}$, $K_{ab}$, $K = h^{ab}K_{ab}$, $K_{ab}K^{ab}$, and the intrinsic Ricci scalar $\mathcal{R}[h]$.

**Exact intrinsic and extrinsic geometry of $S^{d-1}$-symmetric timelike hypersurfaces:**
Parametrize $\Sigma$ by $r = r(t)$ for $t \in [-\tau/2, \tau/2]$ with $r(\pm\tau/2) = 0$, $r(-t) = r(t)$, and turning radius $r_{\max} = r(0) \in (0, L)$ where $\dot r(0) = 0$. Writing $\dot r \equiv dr/dt$, the induced metric is
$$
ds_\Sigma^2 = -N^2\,dt^2 + r^2\,d\Omega_{d-1}^2, \qquad N \equiv \sqrt{f(r) - \frac{\dot r^2}{f(r)}} = \sqrt{f(r)(1 - v_r^2)} > 0, \qquad v_r \equiv \frac{\dot r}{f(r)} \in (-1, 1),
$$
where $|v_r| < 1$ is the strict timelike condition, and $\sqrt{-h} = r^{d-1} N\sqrt{\gamma_{S^{d-1}}}$. The outward-pointing spacelike unit normal ($n_\mu n^\mu = +1$) is
$$
n_\mu dx^\mu = \frac{dr - \dot r\,dt}{N}, \qquad n^t = \frac{\dot r}{f N}, \qquad n^r = \frac{f}{N}.
$$
Direct computation from the Christoffel symbols of $ds^2$ ($\Gamma^t_{tr} = \frac{f'}{2f}$, $\Gamma^r_{tt} = \frac{1}{2}ff'$, $\Gamma^r_{rr} = -\frac{f'}{2f}$, $\Gamma^r_{\theta\theta} = -rf$) gives the exact principal curvatures $\kappa_t = K^t{}_t$ (multiplicity $1$) and $\kappa_\theta = K^\theta{}_\theta$ (multiplicity $d-1$):
$$
\kappa_t = \frac{1}{N^3}\left(\ddot r + \frac{1}{2}f f' - \frac{3 f'}{2 f}\dot r^2\right), \qquad \kappa_\theta = \frac{f(r)}{r N},
$$
so that
$$
K = \kappa_t + (d-1)\kappa_\theta, \qquad K_{ab}K^{ab} = \kappa_t^2 + (d-1)\kappa_\theta^2.
$$
By the Gauss–Codazzi identity for a timelike hypersurface ($\varepsilon \equiv n_\mu n^\mu = +1$) in pure $\mathrm{dS}_{d+1}$ ($R - 2R_{\mu\nu}n^\mu n^\nu = d(d-1)/L^2$), the intrinsic Ricci scalar of $(\Sigma, h_{ab})$ is
$$
\mathcal{R}[h] = \frac{d(d-1)}{L^2} + K^2 - K_{ab}K^{ab} = \frac{(d-1)(d-2)}{r^2}\left(1 + \frac{\dot r^2}{N^2}\right) + \frac{2(d-1)}{r N}\frac{d}{dt}\!\left(\frac{\dot r}{N}\right).
$$
Furthermore, we establish two **exact total-derivative reductions** valid for every smooth timelike profile $r(t)$ and every $d \ge 2$:
1. **Linear mean-curvature identity:** Since $\frac{d}{dt}\operatorname{artanh}\!\left(\frac{\dot r}{f}\right) = \frac{\ddot r - (f'/f)\dot r^2}{N^2}$, subtracting from $N\kappa_t$ cancels $\dot r$ identically to leave $N\kappa_t - \frac{d}{dt}\operatorname{artanh}(\dot r/f) = \frac{1}{2}f'(r)$. Multiplying by $r^{d-1}$, adding $(d-1)r^{d-1}N\kappa_\theta = (d-1)r^{d-2}f$, and integrating the $\operatorname{artanh}$ term by parts gives (using $f = 1 - r^2/L^2$, $f' = -2r/L^2$)
   $$
   \sqrt{-h}\,K = \left\{\frac{d}{dt}\!\left[r^{d-1}\operatorname{artanh}\!\left(\frac{\dot r}{f}\right)\right] - (d-1)r^{d-2}\dot r\operatorname{artanh}\!\left(\frac{\dot r}{f}\right) + (d-1)r^{d-2} - \frac{d\, r^d}{L^2}\right\}\sqrt{\gamma_{S^{d-1}}}.
   $$
2. **Intrinsic Ricci identity:** Integrating the second term of $\sqrt{-h}\,\mathcal{R}[h] = r^{d-1}N\,\mathcal{R}[h]$ by parts gives
   $$
   \sqrt{-h}\,\mathcal{R}[h] = \left\{(d-1)(d-2)r^{d-3}\left(N - \frac{\dot r^2}{N}\right) + \frac{d}{dt}\!\left(2(d-1)r^{d-2}\frac{\dot r}{N}\right)\right\}\sqrt{\gamma_{S^{d-1}}}.
   $$

---

### 3.2. Theorem 2: Primary All-$d$ Construction ($F_2 = 1 + \alpha L K$, $F_1 = 1 + \alpha_1 L K$, Valid for Every $d \ge 2$)

Consider the genuinely embedding-dependent codimension-one pair
$$
F_2 = 1 + \alpha L K, \qquad F_1 = 1 + \alpha_1 L K, \qquad \alpha > 0, \qquad \alpha_1 \ge 0,
$$
covering both the self-extremizing observable $F_1 = F_2$ ($\alpha_1 = \alpha > 0$) and distinct pairs $F_1 \neq F_2$ ($\alpha_1 \neq \alpha$).

#### Theorem 2 (Global Existence, Finiteness, Positivity, and Linear Growth for All $d \ge 2$)
For every integer $d \ge 2$, every $\alpha > 0$, and every $\alpha_1 \ge 0$:

1. **Exact second-order covariant Euler–Lagrange equation and pointwise positivity of $K$:**
   Varying $\mathcal{W}_{F_2}[\Sigma] = \int_\Sigma d^d\sigma\,\sqrt{-h}\,(1 + \alpha L K)$ under normal displacements $\delta X^\mu = \psi\,n^\mu$ (using $\delta\sqrt{-h} = \sqrt{-h}\,K\,\psi$ and $\delta(\sqrt{-h}\,K) = \sqrt{-h}[(K^2 - K_{ab}K^{ab} - R_{\mu\nu}n^\mu n^\nu)\psi - D^2\psi]$ with $R_{\mu\nu}n^\mu n^\nu = d/L^2$) yields the strictly second-order covariant equation
   $$
   K + \alpha L\left(K^2 - K_{ab}K^{ab} - \frac{d}{L^2}\right) = 0.
   $$
   On every $S^{d-1}$-symmetric solution $\Sigma_K$, substituting $K = \kappa_t + (d-1)\kappa_\theta$ and $K^2 - K_{ab}K^{ab} = 2(d-1)\kappa_t\kappa_\theta + (d-1)(d-2)\kappa_\theta^2$ solves uniquely for $\kappa_t$ and yields the exact pointwise positivity identity
   $$
   K = \frac{\alpha\left(\dfrac{d}{L} + L d(d-1)\kappa_\theta^2\right)}{1 + 2\alpha L(d-1)\kappa_\theta} > 0 \qquad \text{at every point of } \Sigma_K.
   $$
   Consequently, $F_1 = 1 + \alpha_1 L K > 1 > 0$ pointwise everywhere on $\Sigma_K$.

2. **Exact first-order reduction, vanishing boundary term, and branch-free Noether momentum:**
   On any timelike curve $r(t)$ anchored at $r(\pm\tau/2) = 0$ with $1 - v_r^2 \gtrsim r^k$ ($k \ge 0$), the total-derivative term satisfies $|r^{d-1}\operatorname{artanh}(v_r)| = O(r^{d-1}\ln r) \to 0$ as $r \to 0^+$ for every $d \ge 2$. Thus $\mathcal{W}_{F_2}$ equals **identically** (with zero boundary correction) the first-order action $\Omega_{d-1}\int_{-\tau/2}^{\tau/2}\mathcal{L}_K(r, \dot r)\,dt$, where
   $$
   \mathcal{L}_K(r, \dot r) = r^{d-1}\sqrt{f(r)(1 - v_r^2)} + \alpha L\left[-(d-1)r^{d-2}f(r)\,v_r\operatorname{artanh}(v_r) + (d-1)r^{d-2} - \frac{d\,r^d}{L^2}\right].
   $$
   The conserved $t$-translation Killing momentum $P \equiv \mathcal{L}_K - \dot r\frac{\partial\mathcal{L}_K}{\partial\dot r}$ eliminates the $\operatorname{artanh}$ identically and yields a strictly convex quadratic equation in $s \equiv (1 - v_r^2)^{-1/2} \in [1, \infty)$:
   $$
   \alpha L(d-1) r^{d-2} f(r)\, s^2 + r^{d-1}\sqrt{f(r)}\, s - \left(P + \alpha\frac{r^d}{L}\right) = 0.
   $$
   At the turning point $r = r_{\max}$ ($v_r = 0$, $s = 1$), $P = U_\alpha(r_{\max}) \equiv L^{d-1} u_\alpha(x_{\max})$, where $x = r/L \in [0, 1)$ and
   $$
   u_\alpha(x) \equiv x^{d-1}\sqrt{1 - x^2} + \alpha\left[(d-1)x^{d-2} - d\, x^d\right].
   $$
   For every $r \in (0, r_{\max})$ satisfying $U_\alpha(r) < P$, the quadratic has a **unique** positive root $s(r; P) > 1$ (zero branch ambiguity), given explicitly by
   $$
   s(r; P) = 1 + y(r; P), \qquad y(r; P) = \frac{2[P - U_\alpha(r)]}{B_1(r) + \sqrt{B_1(r)^2 + 4 A(r)[P - U_\alpha(r)]}} > 0,
   $$
   where $A(r) = \alpha L(d-1) r^{d-2} f(r) > 0$ and $B_1(r) = 2A(r) + r^{d-1}\sqrt{f(r)} > 0$.

3. **Uniqueness of the accumulation radius $r_a(\alpha) = L x_a(\alpha)$ for all $d \ge 2$ and $\alpha > 0$:**
   The effective potential $u_\alpha(x)$ possesses a **unique** critical point $x_a(\alpha) \in \left(\frac{\sqrt{(d-1)(d-2)}}{d},\, \sqrt{\frac{d-1}{d}}\right)$, which is its strict global maximum on $[0, 1)$: $u_\alpha'(x) > 0$ on $(0, x_a(\alpha))$ and $u_\alpha'(x) < 0$ on $(x_a(\alpha), 1)$, with $u_\alpha''(x_a(\alpha)) < 0$.
   In $d = 2$, $x_a(\alpha)$ and the critical potentials have exact closed forms:
   $$
   x_a(\alpha) = \sqrt{\frac{1}{2}\left(1 - \frac{2\alpha}{\sqrt{1 + 4\alpha^2}}\right)}, \qquad u_{\alpha_1}(x_a(\alpha)) = \frac{1 + 4\alpha_1\alpha}{2\sqrt{1 + 4\alpha^2}} \qquad (d = 2).
   $$

4. **Tip regularity, all-$\tau$ existence, and finite-time behavior ($\tau \in (0, \infty)$):**
   For every $r_{\max} \in (0, L x_a(\alpha))$, $U_\alpha(r) < U_\alpha(r_{\max}) = P$ on $[0, r_{\max})$, defining a unique smooth timelike extremal hypersurface $\Sigma_K(\tau)$ with proper-time separation
   $$
   \tau(r_{\max}) = 2\int_0^{r_{\max}} \frac{dr}{f(r)\,|v_r(r; P)|}, \qquad |v_r| = \frac{\sqrt{y(y+2)}}{1 + y} \in (0, 1).
   $$
   - In $d = 2$: $s(0) = \sqrt{P/(\alpha L)} > 1$ is finite, so $\Sigma_K$ is **strictly timelike all the way to the endpoints $p, q$** ($|v_r(0)| = \sqrt{1 - \alpha L/P} < 1$). As $r_{\max} \to 0^+$, $\tau \sim 4\sqrt{\alpha L r_{\max}} \to 0^+$ and $\mathcal{C}_{\alpha_1, \alpha}(\tau) = \frac{2\pi \alpha_1 L}{G_N\ell_{\mathrm{ref}}}\tau + O(\tau^3)$.
   - In $d \ge 3$: $1 - v_r^2 \sim \frac{\alpha L(d-1)}{P} r^{d-2}$ as $r \to 0^+$, $\tau \sim 2 I_d r_{\max} \to 0^+$ where $I_d = \int_0^1 \frac{du}{\sqrt{1 - u^{d-2}}} = \frac{\sqrt{\pi}\,\Gamma(\frac{1}{d-2})}{(d-2)\Gamma(\frac{1}{d-2} + \frac{1}{2})}$, and for $\alpha_1 = \alpha$, $\mathcal{C}_{\alpha, \alpha}(\tau) = \frac{\Omega_{d-1}\alpha L (2I_d)^{-(d-2)}}{G_N \ell_{\mathrm{ref}}}\tau^{d-1} + O(\tau^d)$.
   - For **every** $d \ge 2$ and every finite $\tau > 0$, $\mathcal{C}_{\alpha_1, \alpha}(\tau)$ is strictly finite, smooth, and strictly positive, vanishing continuously as $\tau \to 0^+$. Moreover, for $F_1 = F_2$ ($\alpha_1 = \alpha$), the exact Hamilton–Jacobi growth rate holds at every finite $\tau > 0$:
     $$
     \frac{d\mathcal{C}_{\alpha, \alpha}}{d\tau} = \frac{\Omega_{d-1}}{G_N \ell_{\mathrm{ref}}}\,P(\tau) = \frac{\Omega_{d-1} L^{d-1}}{G_N \ell_{\mathrm{ref}}}\,u_\alpha(x_{\max}(\tau)) > 0.
     $$

5. **Nonzero asymptotic linear growth ($\tau \to \infty$, all $d \ge 2$):**
   As $x_{\max} \to x_a(\alpha)^-$, $\tau(x_{\max}) = \frac{2L}{\gamma_\alpha}\ln\frac{1}{x_a - x_{\max}} + O(1)$, where
   $$
   \gamma_\alpha \equiv (1 - x_a^2)\sqrt{\frac{|u_\alpha''(x_a)|}{2\alpha(d-1) x_a^{d-2}(1 - x_a^2) + x_a^{d-1}\sqrt{1 - x_a^2}}} > 0
   $$
   (with the exact identity $\gamma_\alpha \equiv \sqrt{2}$ independent of $\alpha \ge 0$ for $d = 2$!). Hence $x_a - x_{\max}(\tau) \sim C\,e^{-\gamma_\alpha \tau/(2L)}$, and for every $d \ge 2$, $\alpha > 0$, $\alpha_1 \ge 0$:
   $$
   \lim_{\tau\to\infty}\frac{d\mathcal{C}_{\alpha_1, \alpha}}{d\tau} = \frac{\Omega_{d-1} L^{d-1}}{G_N \ell_{\mathrm{ref}}}\,u_{\alpha_1}(x_a(\alpha)) = \frac{8\pi L}{\ell_{\mathrm{ref}}}\,u_{\alpha_1}(x_a(\alpha))\, S_{\mathrm{dS}} T_{\mathrm{dS}} > 0.
   $$
   The slope converges exponentially fast at rate $O(e^{-\gamma_\alpha \tau/L})$ when $\alpha_1 = \alpha$ and $O(e^{-\gamma_\alpha \tau/(2L)})$ when $\alpha_1 \neq \alpha$. Moreover, when $\alpha_1 = \alpha > 0$, $u_\alpha(x_a(\alpha)) > u_\alpha(x_a(0)) = u_0(x_a(0))$, so the asymptotic slope strictly exceeds the pure timelike volume slope.

*Proof of parts (3)–(5).*
Differentiating $u_\alpha(x)$ gives
$$
u_\alpha'(x) = x^{d-3}\left[\frac{x((d-1) - d x^2)}{\sqrt{1 - x^2}} + \alpha\left((d-1)(d-2) - d^2 x^2\right)\right].
$$
For $d = 2$, $u_\alpha'(x) = \frac{1 - 2x^2}{\sqrt{1 - x^2}} - 4\alpha x$ is strictly decreasing on $[0, 1)$ from $+1$ to $-\infty$, giving the unique root $(1 - 2x_a^2)^2 = 16\alpha^2 x_a^2(1 - x_a^2) \implies x_a^2 = \frac{1}{2}(1 - 2\alpha/\sqrt{1+4\alpha^2})$, $x_a\sqrt{1-x_a^2} = \frac{1}{2\sqrt{1+4\alpha^2}}$, and $1 - 2x_a^2 = \frac{2\alpha}{\sqrt{1+4\alpha^2}}$, whence $u_{\alpha_1}(x_a) = \frac{1 + 4\alpha_1\alpha}{2\sqrt{1+4\alpha^2}}$. For $d \ge 3$, both bracketed terms in $u_\alpha'(x)$ are strictly positive on $(0, \frac{\sqrt{(d-1)(d-2)}}{d}]$ and non-positive (with at least one strictly negative) on $[\sqrt{\frac{d-1}{d}}, 1)$. On the open interval $t = x^2 \in (\frac{(d-1)(d-2)}{d^2}, \frac{d-1}{d})$, $u_\alpha'(x) = 0 \iff \Psi_d(t) = \alpha$, where
$$
\Psi_d(t) \equiv \frac{\sqrt{t}\,(d - 1 - d t)}{\sqrt{1 - t}\,(d^2 t - (d-1)(d-2))} > 0.
$$
Its logarithmic derivative is
$$
\frac{\Psi_d'(t)}{\Psi_d(t)} = \left(\frac{1}{2t} - \frac{d^2}{d^2 t - (d-1)(d-2)}\right) + \left(\frac{1}{2(1 - t)} - \frac{d}{d - 1 - d t}\right) = -\frac{d^2 t + (d-1)(d-2)}{2t(d^2 t - (d-1)(d-2))} - \frac{d + 1 - d t}{2(1-t)(d-1-dt)} < 0,
$$
since $d t < d - 1 < d + 1$. Thus $\Psi_d$ decreases strictly from $+\infty$ to $0$, proving uniqueness of $x_a(\alpha)$ and $u_\alpha''(x_a(\alpha)) < 0$ for all $d \ge 3$ and $\alpha > 0$.

For the Hamilton–Jacobi identity at $\alpha_1 = \alpha$, writing $p_r = -\frac{\partial\mathcal{L}_K}{\partial\dot r} > 0$ on the upper branch ($\dot r = -f|v_r| < 0$) gives
$$
\frac{\mathcal{W}_{\alpha, \alpha}}{2\Omega_{d-1}} = P\frac{\tau}{2} - \int_0^{r_{\max}} p_r(r; P)\,dr, \qquad p_r = \frac{r^{d-1}|v_r| s}{\sqrt{f}} + \alpha L(d-1)r^{d-2}\left[\operatorname{artanh}(|v_r|) + |v_r| s^2\right].
$$
Since $r^{d-2} s^2 \to P/(\alpha L(d-1))$ as $r \to 0^+$, $p_r$ is integrable down to $r = 0$ for every $d \ge 2$; since $p_r(r_{\max}; P) = 0$ and the Legendre relation gives $\partial p_r/\partial P = 1/(f|v_r|)$, differentiating with respect to $P$ yields $\frac{d}{dP}(\frac{\mathcal{W}_{\alpha,\alpha}}{2\Omega_{d-1}}) = P\frac{d(\tau/2)}{dP}$, i.e., $\frac{d\mathcal{W}_{\alpha,\alpha}}{d\tau} = \Omega_{d-1} P(\tau)$.

For the large-$\tau$ asymptotics, as $\epsilon \equiv x_a - x_{\max} \to 0^+$, $u_\alpha(x_{\max}) - u_\alpha(x) = \frac{1}{2}|u_\alpha''(x_a)|[(x_a - x)^2 - \epsilon^2] + O((x_a - x)^3)$, so $y \approx [u_\alpha(x_{\max}) - u_\alpha(x)]/B_1(x_a)$ and $|v_r| \approx \sqrt{2y} \approx \sqrt{|u_\alpha''(x_a)|/B_1(x_a)}\sqrt{(x_a - x)^2 - \epsilon^2}$. Integrating $2\int_0^{x_{\max}} \frac{dx}{(1 - x^2)|v_r|}$ produces the logarithmic divergence $\frac{2L}{\gamma_\alpha}\ln(1/\epsilon) + O(1)$. For $d = 2$, substituting $s_0 = \sqrt{1+4\alpha^2}$, $1 - x_a^2 = \frac{s_0 + 2\alpha}{2s_0}$, $x_a\sqrt{1 - x_a^2} = \frac{1}{2s_0}$, and $3 - 2x_a^2 = \frac{2(s_0 + \alpha)}{s_0}$ into $(1 - x_a^2)^2|u_\alpha''(x_a)| = x_a\sqrt{1 - x_a^2}(3 - 2x_a^2) + 4\alpha(1 - x_a^2)^2$ simplifies algebraically to $s_0 + 2\alpha = 2 B_1(x_a)$, proving $\gamma_\alpha \equiv \sqrt{2}$ identically in $d = 2$. Finally, for general $\alpha_1 \ge 0$, as $x_{\max} \to x_a^-$ the integrand ratio $\mathcal{L}_K(\alpha_1)/\frac{1}{f|v_r|}$ at the logarithmic singularity $x \to x_a$ evaluates to $L^{d-1} u_{\alpha_1}(x_a)$, yielding $\lim_{\tau\to\infty} d\mathcal{C}_{\alpha_1, \alpha}/d\tau = \frac{\Omega_{d-1} L^{d-1}}{G_N \ell_{\mathrm{ref}}} u_{\alpha_1}(x_a(\alpha)) > 0$. Since $K_{\mathrm{cyl}}(x_a(\alpha)) > 0$ for $x_a(\alpha) < \sqrt{(d-1)/d}$, $u_{\alpha_1}(x_a(\alpha)) > 0$ for all $\alpha_1 \ge 0$. $\square$

---

### 3.3. Theorem 3: Volume-Extremized $F_2 = 1$ with Embedding-Dependent $F_1(K_{ab}K^{ab})$ — Tip-Divergence Criterion and All-$d$ Finite Construction

Now take $F_2 = 1$, so $\Sigma_1(\tau) = \Sigma_{\mathrm{vol}}(\tau)$ is the Mohan–Sybesma timelike extremal-volume hypersurface (`arXiv:2508.10093`) satisfying $K = 0$ and conserved momentum $P = r^{d-1}f(r)/N(r) = r_{\max}^{d-1}\sqrt{f(r_{\max})}$ for $r_{\max} \in (0, r_a^{(0)})$, $r_a^{(0)} = L\sqrt{\frac{d-1}{d}}$.

**Exact invariants on $\Sigma_{\mathrm{vol}}$:** From $N = r^{d-1}f/P$ and $K = \kappa_t + (d-1)\kappa_\theta = 0$, we obtain the exact identities
$$
N(r) = \frac{r^{d-1} f(r)}{P}, \qquad \kappa_\theta = \frac{f(r)}{r N(r)} = \frac{P}{r^d}, \qquad \kappa_t = -(d-1)\frac{P}{r^d},
$$
$$
K_{ab}K^{ab} = \kappa_t^2 + (d-1)\kappa_\theta^2 = \frac{d(d-1) P^2}{r^{2d}}, \qquad \mathcal{R}[h] = \frac{d(d-1)}{L^2} - \frac{d(d-1) P^2}{r^{2d}}.
$$
Notice that because $N(r) \sim r^{d-1}/P \to 0$ as $r \to 0^+$, $\Sigma_{\mathrm{vol}}$ becomes **asymptotically null** at the observer endpoints $p$ and $q$, causing $K_{ab}K^{ab}$ to blow up as $r^{-2d}$. Meanwhile, the volume element scales as $\sqrt{-h}\,dt = \frac{r^{2d-2}}{\sqrt{P^2 - r^{2d-2}f(r)}}dr \sim \frac{r^{2d-2}}{P}\,dr$.

#### Theorem 3 (Tip-Integrability Threshold and All-$d$ Finite Volume-Extremized `CAny`)
1. **Sharp power-law tip-integrability threshold (all $d \ge 2$):** On $\Sigma_{\mathrm{vol}}(\tau)$ (for any finite $\tau > 0$, hence $P > 0$),
   $$
   \sqrt{-h}\,(L^2 K_{ab}K^{ab})^p\,dt \sim \left[d(d-1) L^2\right]^p P^{2p - 1}\, r^{2d - 2 - 2dp}\,dr \qquad (r \to 0^+).
   $$
   The integral converges at $p$ and $q$ **if and only if**
   $$
   2d - 2 - 2dp > -1 \iff p < 1 - \frac{1}{2d}.
   $$
   In particular, naive quadratic curvature evaluators $F_1 = 1 + \lambda L^2 K_{ab}K^{ab}$ and $F_1 = 1 + \lambda L^2 \mathcal{R}[h]$ ($p = 1$) **diverge linearly** ($\propto \int_\varepsilon dr/r^2 = 1/\varepsilon \to \infty$) at the endpoints $p, q$ in **every** dimension $d \ge 2$.

2. **All-$d$ finite embedding-dependent prescriptions ($d \ge 2$):** Evaluating $\Sigma_{\mathrm{vol}}(\tau)$ with either the smooth bounded rational local geometric density
   $$
   F_1^{(\mathrm{rat})} = 1 + \gamma\frac{L^2 K_{ab}K^{ab}}{1 + \mu L^2 K_{ab}K^{ab}} \qquad (\mu > 0,\;\; \gamma > -\mu)
   $$
   or the sub-critical extrinsic norm density ($p = \frac{1}{2} < 1 - \frac{1}{2d}$ for all $d \ge 2$)
   $$
   F_1^{(\mathrm{sqrt})} = 1 + \gamma L\sqrt{K_{ab}K^{ab}} \qquad (\gamma > 0)
   $$
   produces a strictly finite, smooth, strictly positive complexity $\mathcal{C}_{F_1, 1}(\tau)$ for **every** finite $\tau > 0$ and **every** $d \ge 2$. As $\tau \to 0^+$, $\mathcal{C}_{F_1^{(\mathrm{rat})}, 1}(\tau) \propto (1 + \gamma/\mu)\tau^d \to 0$ and $\mathcal{C}_{F_1^{(\mathrm{sqrt})}, 1}(\tau) \propto \gamma L\tau^{d-1} \to 0$. At late times ($\tau \to \infty$), since $K_{ab}K^{ab}|_{r = r_a^{(0)}} = d(d-1)\frac{(r_a^{(0)})^{2d-2}f(r_a^{(0)})}{(r_a^{(0)})^{2d}} = \frac{d}{L^2}$, both observables exhibit exact nonzero asymptotic linear growth:
   $$
   \lim_{\tau\to\infty}\frac{d\mathcal{C}_{F_1, 1}}{d\tau} = F_1\!\left(K_{ab}K^{ab} = \frac{d}{L^2}\right)\left.\frac{d\mathcal{C}_V}{d\tau}\right|_\infty = \begin{cases}
   \left(1 + \dfrac{\gamma d}{1 + \mu d}\right)\left.\dfrac{d\mathcal{C}_V}{d\tau}\right|_\infty, & F_1 = F_1^{(\mathrm{rat})}, \\[10pt]
   \left(1 + \gamma\sqrt{d}\right)\left.\dfrac{d\mathcal{C}_V}{d\tau}\right|_\infty, & F_1 = F_1^{(\mathrm{sqrt})},
   \end{cases}
   $$
   where $\left.\frac{d\mathcal{C}_V}{d\tau}\right|_\infty = \frac{\Omega_{d-1} L^{d-1}}{G_N \ell_{\mathrm{ref}}}\left(\frac{d-1}{d}\right)^{\frac{d-1}{2}}\frac{1}{\sqrt{d}} = \frac{8\pi L}{\ell_{\mathrm{ref}}}\left(\frac{d-1}{d}\right)^{\frac{d-1}{2}}\frac{1}{\sqrt{d}} S_{\mathrm{dS}} T_{\mathrm{dS}} > 0$.

*Proof.* At $r \to 0^+$, $F_1^{(\mathrm{rat})} \to 1 + \gamma/\mu$ is bounded and $F_1^{(\mathrm{sqrt})} \sqrt{-h}\,dt = \frac{r^{2d-2} + \gamma L\sqrt{d(d-1)}P r^{d-2}}{\sqrt{P^2 - r^{2d-2}f}}dr$, which is finite at $r = 0$ for every $d \ge 2$ (for $d = 2$ it approaches $\gamma L\sqrt{2}\,dr$). Both integrands are strictly positive since $\gamma > -\mu \implies 1 + \gamma K^2/(1+\mu K^2) > \min(1, 1+\gamma/\mu) > 0$. As $r_{\max} \to r_a^{(0)-}$, the integral for $\tau(r_{\max}) = 2\int_0^{r_{\max}}\frac{P\,dr}{f\sqrt{P^2 - r^{2d-2}f}}$ and the integral for $\mathcal{C}_{F_1, 1}(r_{\max}) = \frac{2\Omega_{d-1}}{G_N\ell_{\mathrm{ref}}}\int_0^{r_{\max}}\frac{r^{2d-2} F_1(r)\,dr}{\sqrt{P^2 - r^{2d-2}f}}$ both diverge logarithmically at the upper endpoint $r \to r_a^{(0)}$ with ratio $\frac{\Omega_{d-1}}{G_N\ell_{\mathrm{ref}}}\frac{(r_a^{(0)})^{2d-2} f(r_a^{(0)})}{P_{\mathrm{crit}}} F_1(r_a^{(0)}) = \frac{\Omega_{d-1}}{G_N\ell_{\mathrm{ref}}} P_{\mathrm{crit}} F_1(K_{ab}K^{ab} = d/L^2)$. $\square$

---

### 3.4. Theorem 4: Intrinsic Einstein–Hilbert / Lovelock Prescription ($F_2 = F_1 = 1 + \lambda L^2 \mathcal{R}[h]$, $\lambda > 0$) — Exact Dimensional Taxonomy

Finally, consider extremizing and evaluating the intrinsic Lovelock (Einstein–Hilbert) density $F_2 = F_1 = 1 + \lambda L^2 \mathcal{R}[h]$ with $\lambda > 0$. Since $\delta(\sqrt{-h}\,\mathcal{R}[h]) = -\sqrt{-h}\,G_{ab}\,\delta h^{ab}$ (up to total divergence) and $\delta h_{ab} = 2\psi K_{ab}$, the covariant Euler–Lagrange equation is strictly second-order:
$$
K - 2\lambda L^2 G^{ab} K_{ab} = 0, \qquad G_{ab} = \mathcal{R}_{ab}[h] - \frac{1}{2}\mathcal{R}[h]\,h_{ab}.
$$
Using the exact total-derivative reduction of Section 3.1, $\sqrt{-h}(1 + \lambda L^2\mathcal{R}[h]) = \left[\mathcal{L}_{\mathrm{eff}}(r, \dot r) + \frac{d}{dt}(2\lambda L^2(d-1)r^{d-2}\dot r/N)\right]\sqrt{\gamma_{S^{d-1}}}$, where with $\tilde\lambda \equiv \lambda L^2(d-1)(d-2) = L^2\alpha_R$,
$$
\mathcal{L}_{\mathrm{eff}}(r, \dot r) = r^{d-1} N + \tilde\lambda r^{d-3}\left(N - \frac{\dot r^2}{N}\right).
$$
Its conserved $t$-momentum $P = \mathcal{L}_{\mathrm{eff}} - \dot r\frac{\partial\mathcal{L}_{\mathrm{eff}}}{\partial\dot r}$ gives a **depressed cubic with strictly positive coefficients** in $s = (1 - v_r^2)^{-1/2} \in [1, \infty)$:
$$
\tilde\lambda f(r)\, s^3 + r^2\left(1 + \frac{\tilde\lambda}{L^2}\right) s = \frac{P}{r^{d-3}\sqrt{f(r)}}, \qquad P = U_{\mathrm{eff}}(r_{\max}) \equiv r_{\max}^{d-3}\sqrt{f(r_{\max})}\left(r_{\max}^2 + \tilde\lambda\right).
$$
Because all cubic coefficients are positive for $\lambda > 0$ and $d \ge 3$, $s \mapsto P(r, s)$ is strictly increasing from $U_{\mathrm{eff}}(r)$ (at $s = 1$) to $+\infty$ (as $s \to \infty$), guaranteeing a unique real root $s(r; P) > 1$ whenever $U_{\mathrm{eff}}(r) < P$.

#### Theorem 4 (Exact Dimensional Classification of $F_2 = F_1 = 1 + \lambda L^2 \mathcal{R}[h]$, $\lambda > 0$)
1. **$d = 2$ (Gauss–Bonnet degeneracy & tip divergence):** $G_{ab} \equiv 0$ identically ($\tilde\lambda = 0$), so the extremality equation reduces to $K = 0$ ($\Sigma = \Sigma_{\mathrm{vol}}$), on which the topological boundary integral $2\lambda L^2[\dot r/N]_{-\tau/2}^{+\tau/2}$ diverges as $r \to 0^+$ because $N(r) \sim r/P \to 0$.
2. **$d = 3$, $0 < \lambda < 1$ (strictly timelike tips & exact bifurcation threshold $\tau_{\min}(\lambda)$):**
   Here $\tilde\lambda = 2\lambda L^2$, $U_{\mathrm{eff}}(0) = 2\lambda L^2 > 0$, and $U_{\mathrm{eff}}(r)$ rises strictly on $[0, r_a]$ to its unique maximum at $x_a = \sqrt{\frac{2(1-\lambda)}{3}}$ with $U_{\mathrm{eff}}(r_a) = 2 L^2\left(\frac{1 + 2\lambda}{3}\right)^{3/2}$. At $r = 0$, $s(0) = (P/(2\lambda L^2))^{1/3} > 1$ is finite, so $\Sigma$ is strictly timelike at $p$ and $q$, and the total-derivative boundary term $4\lambda L^2 r \dot r/N = O(r) \to 0$ vanishes identically. Expanding $r_{\max} \to 0^+$ yields $P - U_{\mathrm{eff}}(r) \approx (1 - \lambda)(r_{\max}^2 - r^2)$ and $v_r^2 \approx \frac{1-\lambda}{3\lambda L^2}(r_{\max}^2 - r^2)$, giving an **exact positive lower threshold** on proper-time separation:
   $$
   \tau_{\min}(\lambda) \equiv \lim_{r_{\max}\to 0^+} \tau(r_{\max}) = \pi L\sqrt{\frac{3\lambda}{1 - \lambda}} > 0.
   $$
   For $\tau \le \tau_{\min}(\lambda)$, only the degenerate central worldline $r \equiv 0$ exists (and for $\lambda \ge 1$, $U_{\mathrm{eff}}$ is strictly decreasing on $[0, L]$, so no interior accumulation surface exists). For every $\tau > \tau_{\min}(\lambda)$, a unique smooth timelike extremal surface exists with finite positive complexity (starting at $\mathcal{C}(\tau_{\min}^+) = \frac{8\pi\lambda L^2}{G_N\ell_{\mathrm{ref}}}\tau_{\min}(\lambda)$), exact growth rate $d\mathcal{C}/d\tau = \frac{4\pi}{G_N\ell_{\mathrm{ref}}} P(\tau) > 0$, and nonzero asymptotic linear slope
   $$
   \lim_{\tau\to\infty}\frac{d\mathcal{C}}{d\tau} = \frac{8\pi L^2}{G_N\ell_{\mathrm{ref}}}\left(\frac{1 + 2\lambda}{3}\right)^{3/2} = \frac{16\pi L}{\ell_{\mathrm{ref}}}\left(\frac{1 + 2\lambda}{3}\right)^{3/2} S_{\mathrm{dS}} T_{\mathrm{dS}} > 0.
   $$
3. **$d \ge 4$, all $\lambda > 0$ (all-$\tau$ existence, finiteness, and linear growth):**
   Here $U_{\mathrm{eff}}(0) = 0$, and $U_{\mathrm{eff}}'(r) = 0$ reduces to $d x^4 - [(d-1) - (d-2)\alpha_R]x^2 - (d-3)\alpha_R = 0$ ($\alpha_R = \lambda(d-1)(d-2)$), which has a unique root $x_a(\lambda) \in (0, 1)$ for every $\lambda > 0$:
   $$
   x_a^2(\lambda) = \frac{(d-1) - (d-2)\alpha_R + \sqrt{\left[(d-1) - (d-2)\alpha_R\right]^2 + 4 d(d-3)\alpha_R}}{2d}.
   $$
   Near $r = 0$, $N(r) \sim (\tilde\lambda/P)^{1/3} r^{(d-3)/3}$, so the boundary term $2\lambda L^2(d-1) r^{d-2}\dot r/N = O(r^{(2d-3)/3}) \to 0$ vanishes identically and $\mathcal{L}_{\mathrm{eff}} = O(r^{\frac{2}{3}(d-3)})$ is integrable. As $r_{\max} \to 0^+$, $\tau(r_{\max}) \sim 2 r_{\max}\int_0^1 \frac{du}{\sqrt{1 - u^{2(d-3)/3}}} \to 0^+$ (no threshold gap). For every $\tau > 0$, a unique finite smooth timelike extremal hypersurface exists with strictly positive complexity $\mathcal{C}(\tau) = \int_0^\tau \frac{\Omega_{d-1}}{G_N\ell_{\mathrm{ref}}} P(\tau')\,d\tau' > 0$ ($\mathcal{C}(0^+) = 0$) and nonzero asymptotic linear slope
   $$
   \lim_{\tau\to\infty}\frac{d\mathcal{C}}{d\tau} = \frac{\Omega_{d-1} L^{d-1}}{G_N\ell_{\mathrm{ref}}}\, x_a^{d-3}\sqrt{1 - x_a^2}\,(x_a^2 + \alpha_R) > 0.
   $$

---

## 4. Summary of Independent Numerical Verification

All analytic claims in Theorems 1–4 are independently verified in `verify_all.py` (exact output recorded in `verification_output.txt`) across dimensions $d \in \{2, 3, 4, 5\}$ with zero hand-algebra trust:
- **Part I (`CA`):** Direct numerical quadrature of bulk + equatorial null joint + reparametrization counterterm agrees with Theorem 1 to $\le 4.4 \times 10^{-15}$; invariance under null normal rescalings $(\alpha_+, \alpha_-)$ holds to $\le 4.9 \times 10^{-15}$; exact complex-step derivative agrees with the single-term $dI_{\mathrm{WDW}}/d\tau$ formula to $\le 2.2 \times 10^{-16}$; late-time plateau $I_\infty$ and $O(\tau e^{-\tau/L})$ exponential tail match to $< 10^{-6}$; and the excised-tube GHY artifact equals $-\tau/(4G_N)$ for $d = 2$ while vanishing for $d \ge 3$.
- **Raw Tensor Checks:** Direct numerical Christoffel symbols and induced metric verify $\kappa_t$, $\kappa_\theta$, Gauss–Codazzi $\mathcal{R}[h] = d(d-1)/L^2 + K^2 - K_{ab}K^{ab}$, and both exact total-derivative identities to $\le 6.8 \times 10^{-12}$.
- **Theorem 2 ($F_2 = 1 + \alpha L K$, $F_1 = 1 + \alpha_1 L K$, $d = 2, 3, 4, 5$):** Direct `DOP853` integration of the raw 2nd-order covariant ODE agrees with cancellation-free first-order quadrature to $\le 3.2 \times 10^{-14}$ in $\tau$ and $\le 7.0 \times 10^{-12}$ in $\mathcal{W}$ (evaluating $\int \sqrt{-h}(1 + \alpha_1 L K)\,dt$ without integration by parts); pointwise $K > 0$ holds everywhere; $\tau(r_{\max})$ is strictly increasing; exact $d=2$ closed forms ($x_a$, $u_{\alpha_1}(x_a)$, $\gamma_\alpha = \sqrt{2}$) match to $10^{-14}$; and late-time slopes match exact predictions to $\le 6.5 \times 10^{-12}$ ($F_1 = F_2$) and $\le 5.8 \times 10^{-11}$ ($F_1 \neq F_2$).
- **Theorem 3 ($F_2 = 1$, $F_1(K_{ab}K^{ab})$, $d = 2, 3, 4, 5$):** Raw $K = 0$ ODE verifies $K_{ab}K^{ab} = d(d-1)P^2/r^{2d}$ to $\le 4.6 \times 10^{-12}$; quadratic tip divergence matches $2 d(d-1) P/\varepsilon$; and both $F_1^{(\mathrm{rat})}$ and $F_1^{(\mathrm{sqrt})}$ are finite at finite $\tau$ and converge to exact late-time linear slopes to $\le 2.6 \times 10^{-11}$.
- **Theorem 4 ($F_2 = F_1 = 1 + \lambda L^2 \mathcal{R}[h]$, $d = 3, 4, 5$):** Direct `DOP853` integration of the raw covariant ODE $K - 2\lambda L^2 G^{ab}K_{ab} = 0$ agrees with depressed-cubic quadrature to $\le 1.7 \times 10^{-13}$ in $\tau$ and $\le 2.8 \times 10^{-10}$ in $\mathcal{W}$; exact $d = 3$ bifurcation threshold $\tau_{\min}(\lambda) = \pi L\sqrt{3\lambda/(1-\lambda)}$ and threshold value $\mathcal{W}(\tau_{\min}^+)$ match to $< 10^{-6}$; $d = 4, 5$ extend down to $\tau \to 0^+$; and late-time slopes match exact closed forms to $\le 9.4 \times 10^{-12}$.

---

## 5. References

1. V. Mohan and W. Sybesma, *De Sitter Complexity Grows Linearly in the Static Patch*, Phys. Rev. D 113, L121902 (2026), arXiv:2508.10093.
2. C. Fang, J. Yang, S.-W. Wei, M. Zhang, and R. B. Mann, *Holographic complexity of de Sitter black holes*, JHEP 10 (2026) 243, arXiv:2606.03049.
3. L. Lehner, R. C. Myers, E. Poisson, and R. D. Sorkin, *Gravitational action with null boundaries*, Phys. Rev. D 94, 084046 (2016), arXiv:1609.00207.
4. A. Belin, R. C. Myers, S.-M. Ruan, G. Sárosi, and A. J. Speranza, *Does Complexity Equal Anything?*, Phys. Rev. Lett. 128, 081602 (2022), arXiv:2111.02429.
5. A. Belin, R. C. Myers, S.-M. Ruan, G. Sárosi, and A. J. Speranza, *Complexity Equals Anything II*, JHEP 01 (2023) 154, arXiv:2210.09647.
