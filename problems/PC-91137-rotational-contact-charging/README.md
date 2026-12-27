# PC-91137: Joint Functional Limit Theorem for First-Contact Charging under Rotational Diffusion

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou), https://github.com/QingyunQian)  
**Problem:** Physics Commons PC-91137 (issue #10034: https://github.com/OpenRSI-Foundation/physics-commons/issues/10034)  
**Result:** **Affirmative (Full Solution).**

## Main Theorem

On the unit sphere $S^2$ with normalized area $\sigma$, each contact depletes the geodesic cap $C_x$ of angular radius $2\arcsin h$ (area fraction $m = h^2$), with stationary contact centers $(X_i)_{i \ge 1}$ evolving by $P_h = e^{\kappa h \Delta_{S^2}}$ ($\kappa > 0$). Let $V_h(nm) = \sigma(S^2 \setminus \bigcup_{i=1}^n C_{X_i})$, $Y_h(nm) = e^{nm}(V_h(nm) - \mathbb{E}V_h(nm))/h$, and $Z_{h,j}(nm) = \sqrt{\kappa\lambda_j/2}\,h^{3/2}\sum_{i=1}^n \phi_j(X_i)$ (linearly interpolated from times $nm$), where $\{\phi_j\}_{j \ge 1}$ is a complete orthonormal real spherical harmonic basis of $L^2_0(\sigma)$ with $-\Delta_{S^2}\phi_j = \lambda_j\phi_j$.

We prove that for every $\kappa, T > 0$ and every finite mode set $J$, as $h \downarrow 0$,
$$
\bigl(Y_h, (Z_{h,j})_{j \in J}\bigr) \;\Longrightarrow\; \left( W(H(\cdot)) + \frac{1}{\kappa}\sum_{j \ge 1}\frac{B_j(\cdot)^2 - \cdot}{\lambda_j},\; (B_j(\cdot))_{j \in J} \right)
$$
in $C([0, T], \mathbb{R}^{1+|J|})$ with the uniform topology, where $W$ and $(B_j)_{j \ge 1}$ are mutually independent standard real Brownian motions and $H(t) = 2\int_0^2 x(e^{t L(x)} - 1 - t L(x))\,dx$ with $L(x) = (2\arccos(x/2) - x\sqrt{1 - x^2/4})/\pi$.

## Proof Summary

1. **Exact Doob–Meyer & harmonic-evolution decomposition (`proof.md`, §3):** Exponential rescaling $a_n = (1-m)^{-n}$ yields $a_{k+1}V_h((k+1)m) - a_k V_h(km) = -m a_{k+1} g_k(X_{k+1})$ ($g_k = \Pi_0 S_h U_k$), giving $\widetilde{Y}_h(n) = M_h(n) + A_h(n)$ with a zero-mean martingale $M_h$ and predictable compensator $A_h$. Exact Fourier recursion of $\hat{u}_k(j) = a_k\langle U_k, \phi_j\rangle$ decomposes $A_h(n) = \widetilde{A}_h(n) + I_n + II_n$, exposing $\widetilde{A}_h(n) = \frac{h^3}{2(1-m)^2}\sum_{\ell \ge 1} p_\ell\mu_\ell^2\sum_{\deg(j)=\ell}(S_{n-1,j}^2 - \mathbb{E}[S_{n-1,j}^2])$ algebraically.
2. **Uniform vanishing of remainders $I_n + II_n$ (`proof.md`, §4):** An exact Poisson-equation telescoping identity splits $I_n + II_n$ into diagonal terms $\alpha_h\widetilde{Y}_h(n-1) + \beta_h\widetilde{Y}_h(n-2)$ ($|\alpha_h| + |\beta_h| = O(h A_h)$, absorbed algebraically), an $\mathcal{F}_n$-martingale controlled by Doob's maximal inequality and $m_0$-step heat-kernel mixing ($m_0 = \lceil\frac{10}{\kappa h}\log(1/h)\rceil$), and an endpoint term controlled uniformly in $H^{3/2}(S^2) \hookrightarrow L^\infty(S^2)$ via a Hilbert-space dyadic maximal inequality.
3. **Uniform $L^2$ tail tightness (`proof.md`, §5):** By the spherical harmonic addition formula $\sum_{\deg(j)=\ell}\phi_j^2 \equiv 2\ell+1$, the degree-summed predictable quadratic variation of the Poisson-equation martingales $N_{n,j} = \sum_{k=2}^n(\phi_j(X_k) - p_\ell\phi_j(X_{k-1}))$ is identically deterministic ($(n-1)(1-p_\ell^2)(2\ell+1)$), making the centered degree-summed square an exact zero-mean martingale and giving $\limsup_{h \downarrow 0}\mathbb{E}[\max_{n \le N_T}(\widetilde{A}_h^{(>L)}(n))^2] \le \frac{8(T+1)^2}{\kappa^2(L+1)^2} \to 0$.
4. **Joint Martingale FCLT & $L \to \infty$ passage (`proof.md`, §§6–7):** Using uniform first-order $r$-cap avoidance ($1 \le r \le 4$), we prove $\langle M_h\rangle_{\lfloor t/m\rfloor} \to H(t)$, $\langle M_{h,j}, M_{h,q}\rangle_{\lfloor t/m\rfloor} \to \delta_{jq} t$, and $\langle M_h, M_{h,j}\rangle_{\lfloor t/m\rfloor} \to 0$, apply the multidimensional martingale FCLT for each cutoff $L$, and pass $L \to \infty$ in the uniform metric via continuous mapping and the Portmanteau approximation lemma (Billingsley Theorem 3.2).

## Repository Contents

- `proof.md` — Complete, self-contained mathematical proof of Theorem 1.
- `verify_all.py` — Independent Python verification script testing analytic identities, spectral/Sobolev lemmas, $r$-cap perturbation ($1 \le r \le 4$), exact discrete algebraic identities (to $< 10^{-12}$), and direct $S^2$ rotational-diffusion Monte Carlo checks of the coupled joint law, residual Gaussianity (4th cumulant collapse), orthogonal increments, and three negative controls.
- `verification_output.txt` — Saved output from running `python3 verify_all.py`.
- `log.md` — Chronological derivation and verification log.
- `trace/session_trajectory_redacted.jsonl` — Timestamped redacted AI research trajectory.
- `SHA256SUMS` — SHA-256 checksums of all tracked files in this directory.

## Reproduce Verification

```bash
python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```
