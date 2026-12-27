# Research and Verification Log — PC-91137

**Problem:** PC-91137 (*Does rotational memory leave an independent Gaussian residual in first-contact charging?*, Physics Commons issue #10034).  
**Contributor:** Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou).

## Chronological Summary

1. **Duplicate check and proposer material audit (`2026-12-27T09:57Z`–`10:00Z`):**
   - Verified zero competing submissions on `OpenRSI-Foundation/physics-commons` for `PC-91137`.
   - Fetched and read issue `#10034` and the proposer's pinned repository `DelicateNorman/contact-memory` at commit `c0f9578abc8742d19994f1c24316611bda8dc7a1` (`README.md`, `proof.md`, `readout.py`, `operator_check.py`).
   - Noted the proposer's partial results (mean $e^{-t} + O(h\log(1/h))$, two-time covariance $H(s) + 2s^2/\kappa^2$, and fixed-time conditional mean given modes) and the exact open obstructions: identifying the joint process law including independence and Gaussianity of the residual $W(H(t))$, and establishing uniform-topology tightness on $[0, T]$.

2. **Exact recursion and Doob–Meyer / harmonic-evolution decomposition (`2026-12-27T10:00Z`–`10:05Z`):**
   - Derived the exact exponentially rescaled one-step recursion $a_{k+1}V_h((k+1)m) - a_k V_h(km) = -m a_{k+1} g_k(X_{k+1})$ ($a_n = (1-m)^{-n}$, $g_k = \Pi_0 S_h U_k$), yielding $\widetilde{Y}_h(n) = M_h(n) + A_h(n)$ with zero-mean martingale $M_h$ and predictable compensator $A_h$.
   - Derived the exact one-step harmonic evolution of $\hat{u}_k(j) = a_k\langle U_k, \phi_j\rangle$, which preserves exact zero spatial mean $\int W_{i,j}\,d\sigma = 0$ and splits $A_h(n) = \widetilde{A}_h(n) + I_n + II_n$.
   - Observed that in $\widetilde{A}_h(n)$, $\sum_{k=1}^{n-1} S_{k,j}\phi_j(X_k) = \frac{1}{2} S_{n-1,j}^2 + \frac{1}{2}\sum_{k=1}^{n-1}\phi_j(X_k)^2$, where summing over $\deg(j)=\ell$ turns the diagonal into the deterministic constant $\frac{1}{2}(n-1)(2\ell+1)$ (explaining both the $O(h\log(1/h))$ shift in $\mathbb{E}V_h$ and its zero fluctuation!).

3. **Uniform tail tightness and exact Poisson-equation martingale structure (`2026-12-27T10:05Z`–`10:11Z`):**
   - Discovered that for the Poisson-equation martingales $N_{n,j} = \sum_{k=2}^n(\phi_j(X_k) - p_\ell\phi_j(X_{k-1}))$, the spherical harmonic addition formula $\sum_{\deg(j)=\ell}\phi_j^2 \equiv 2\ell+1$ makes $\sum_{\deg(j)=\ell}\langle N_{\cdot, j}\rangle_n = (n-1)(1-p_\ell^2)(2\ell+1)$ identically deterministic. Thus the degree-summed centered square $Q_r^{(>L)}$ is an exact zero-mean martingale.
   - Proved $\limsup_{h \downarrow 0}\mathbb{E}[\max_{n \le N_T}(\widetilde{A}_h^{(>L)}(n))^2] \le \frac{8(T+1)^2}{\kappa^2(L+1)^2}$ via Doob's $L^2$ maximal inequality, $m_0$-step heat-kernel mixing ($m_0 = \lceil\frac{10}{\kappa h}\log(1/h)\rceil$), and an elementary $H^{5/2}$ gradient Sobolev bound on $S^2$.
   - Derived an exact Poisson-equation telescoping identity (Lemma 3.2) reducing $I_n + II_n$ to algebraically absorbable diagonal terms $\alpha_h\widetilde{Y}_h(n-1) + \beta_h\widetilde{Y}_h(n-2)$ ($|\alpha_h| + |\beta_h| = O(h A_h)$), an $\mathcal{F}_n$-martingale ($O(h^{1/2} A_h^3)$), and an endpoint term controlled uniformly over $0 \le n \le N_T$ via a self-contained Hilbert-space dyadic maximal inequality in $H^{3/2}(S^2) \hookrightarrow L^\infty(S^2)$ ($O(h A_h^{7/2})$).
   - Verified that a single self-contained first-order $r$-cap avoidance lemma ($1 \le r \le 4$) suffices for all variance, cross-variation, and remainder estimates uniformly on $0 \le n \le N_T$, including the 4-line physical-space proof of $\langle M_h, M_{h,j}\rangle \to 0$ and the direct proof of $\langle M_h\rangle_{\lfloor t/m\rfloor} \to H(t)$.

4. **Independent numerical verification and citation audit (`2026-12-27T10:11Z`–`10:20Z`):**
   - Verified all exact discrete algebraic identities (one-step recursion, Doob–Meyer identity, $A = \widetilde{A} + I + II$, Poisson telescoping) to $< 10^{-12}$ machine precision in Python.
   - Verified all analytic identities, cap-averaging eigenvalue bounds, gradient addition formulas, all six spectral-sum scalings, and $r$-cap spectral perturbation ($1 \le r \le 4$).
   - Performed high-statistics path-level $S^2$ rotational-diffusion checks ($M_0 = 48$, $16{,}000$ paths, and standalone `verify_all.py` suite at $M_0 = 24$, $1{,}600$ paths) confirming residual Gaussianity (fourth cumulant collapsing from $+5.38$ to $-0.011$ at $M_0 = 48$ and from $+3.96$ to $-0.13$ at $M_0 = 24$ after subtracting degrees $\ell \le 3$), two-time orthogonal increments, fourth-moment independence, and three negative controls (iid contacts, shuffled/decoupled modes, wrong sign / wrong clock).
   - Verified exact textbook references and DOIs (Billingsley 1999, Ethier–Kurtz 1986, Jacod–Shiryaev 2003).
   - Packaged all materials cleanly, verified `SHA256SUMS`, repository CI checks, and zero-leak hygiene.
