# PC-4187 (`PC-004187`): Physical Origin of Negative-$\operatorname{Re}(s)$ Second-Sheet Regge Trajectories in 4D Scalar Bootstrap Amplitudes

Complete analytic and numerical solution to Physics Commons problem **PC-4187** (`PC-004187`), posed in J. Elias Miró, A. Guerrieri, and M. A. Gümüş, *"The Phases of the Scalar S-Matrix Island"* (https://arxiv.org/abs/2605.06613).

## Summary of Solution

We establish a complete two-layer explanation of both the $\operatorname{Re} s < 0$ zero band (between the left-hand cut and the order-one $|S_\ell|$ region) and the complex-spin Regge-like trajectories at cusp $B$ of the 4D identical-scalar S-matrix island:

1. **Universal Analytic Mechanism (Theorems 1–3 in `proof.md`):** Writing $S_\ell(s) = 1 + \mathcal{T}_\ell(s)$ continued to complex spin $\ell$ via the exact Froissart–Gribov representation:
   - **Equimodulus Band Localization (Theorem 1):** Every physical-sheet zero (second-sheet pole across $s \ge 4$) is strictly localized on the anti-Stokes / equimodulus boundary $\Gamma_\ell = \{|\mathcal{T}_\ell(s)| = 1\}$ separating the left-cut blowup dome ($|\mathcal{T}_\ell| > 1$) from the order-one exterior ($|\mathcal{T}_\ell| < 1$).
   - **Cauchy–Riemann Phase-Gradient / Bead-Spacing Law (Theorem 2):** Along $\Gamma_\ell$, holomorphic Cauchy–Riemann duality forces $|d\Phi_\ell / d\sigma| = |\nabla \log|\mathcal{T}_\ell(s)|| > 0$, producing an ordered chain of zeros with exact quantization $\frac{1}{2\pi}\int_{\Gamma_\ell(s_k \to s_{k+1})} |\nabla \log|\mathcal{T}_\ell||\, d\sigma = 1$ and spacing $\Delta\sigma \approx 2\pi / |\nabla \log|\mathcal{T}_\ell||$.
   - **Joukowsky–Cauchy–Riemann Complex-Spin Regge Flow (Theorem 3):** Because $z(s, t') = 1 + \frac{2t'}{s-4}$ lies strictly in the lower half-plane for $s \in \mathbb{C}_+$ and $t' \ge 4$, the effective Joukowsky exponent $\xi_{\text{eff}} = -\partial_\ell \log \mathcal{T}_\ell = \operatorname{Re}\xi_{\text{eff}} - i\varphi_{\text{eff}}$ universally satisfies $\operatorname{Re}\xi_{\text{eff}} > 0$ and $\varphi_{\text{eff}} \in (0, \pi)$ ($\varphi_{\text{eff}} \approx 1.33 \approx \pi/2$). Implicit differentiation gives $\frac{ds_k}{d\ell} = \frac{\xi_{\text{eff}}}{u_x - i u_y}$, proving strictly leftward motion ($\operatorname{Re}(ds_k/d\ell) < 0$) and upward-left Regge-like trajectories along the upper-right flank of the left-cut dome (with downward hooks on folded right flanks).

2. **Sharp Origin Decomposition at Cusp $B$ (Continuum $\chi_0$ Physics vs. Primal $\rho$-Ansatz Bernstein–Walsh Amplification):**
   - **Genuine continuum component:** Crossing of the spin-0 threshold state $\chi_0$ ($\operatorname{Disc}_t T \sim 64\pi/\sqrt{t'-4}$) generates the exact virtual-state tower ($s_V(2) = 0.3954$, $s_V(4) = 0.1257$, $s_V(6) = 0.0607$) and a **single genuine, $N_{\max}$-converged, basis-independent** complex zero per even spin ($\ell = 2$: $s = -7.43 \pm 0.05 + (0.87 \pm 0.05)i$; pure $\chi_0$ model $-7.8786 + 0.8583i$) that continues smoothly back to $s = 4$ ($\chi_0$) as $\ell \to 0^+$ and emerges from the left cut only near cusp $B$ ($m_V^2 \to 4^-$, explaining its absence along $AB$ away from $B$).
   - **Primal $\rho$-ansatz Bernstein–Walsh wall (Theorem 4):** Because cusp $B$ has $\alpha(0) = 0$ and the exact 1st-order Mandelstam elastic double-spectral density $\rho_{tu}^{(1)}(t, u)$ vanishes identically outside the Karplus curve $(t-4)(u-16) = 64$ (for all $\operatorname{Re} s > -32$) and stays bounded ($\max \rho_{tu}^{(1)} \approx 129.2$), the continuum amplitude has **no** $|S_2| \gg 1$ dome in $\operatorname{Re} s \in [-25, -4]$. In the unconstrained high-$N$ primal $\rho$-bootstrap, pushing elastic saturation $|S_\ell| \to 1$ against the non-analytic Karplus edge and Aks's obstruction activates high-degree $\rho_\sigma(s)^a \rho_\sigma(t)^b$ combinations that suffer exponential **Bernstein–Walsh amplification** $\mathcal{G}_{\text{BW}}(\sigma)^N$ ($\mathcal{G}_{\text{BW}}(20/3) = 6.75 > \mathcal{G}_{\text{BW}}(12) = 4.61 > \mathcal{G}_{\text{BW}}(30) = 3.26$) from the physical interval $I_\sigma = (-1, \rho_\sigma(0)]$ to the unphysical double-spectral torus $|\rho_\sigma(t)| = |\rho_\sigma(u)| = 1$ ($s \le -4$). This creates a Szegő–Jentzsch left-cut dome whose height stabilizes at $\mathcal{O}(N^0)$ while its zero count proliferates with $N$ ($1 \to 2 \to 4$ for $N = 14 \to 16 \to 18$). Shifting $\sigma = 20/3 \to 30$, adding a tiny ridge $\lambda = 10^{-8}$, or imposing the exact physical Karplus constraint $|\rho_{tu}| \le 1$ on the forbidden square all preserve cusp $B$ and the single genuine $\chi_0$ zero while completely eliminating the $|S_2| \gg 1$ dome and all extra band zeros in $[-25, -4]$. By contrast, a pure continuum Regge-growth model ($\alpha(t) > 1$, representative of cusp $C$) genuinely produces a continuum $|S_2| \gg 1$ dome reaching all the way to $s = 0$.

## Repository Contents

- `proof.md` — Complete mathematical proofs of Theorems 1–4, exact continuum $\chi_0$ and Mandelstam analysis, numerical comparison, and verified references.
- `verify_all.py` — Standalone Python (`numpy`, `scipy`) verification suite independently reproducing all 6 checks (pure $\chi_0$ continuum model & Mandelstam $\rho_{tu}^{(1)}$, Bernstein–Walsh vs. SVD scaling, full SVD-whitened SOCP primal bootstrap across $N$, $\sigma$, ridge, Karplus, and $AB$ arc, Froissart–Gribov vs. direct Legendre equivalence to $< 10^{-11}$, quantitative verification of Theorems 1–3, and continuum Regge-growth contrast).
- `verification_output.txt` — Recorded output of `verify_all.py`.
- `log.md` — Chronological research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Full redacted AI session trajectory exported directly from the solver transcript.
- `SHA256SUMS` — SHA-256 integrity manifest for all tracked files.

## Reproducing the Verification

```bash
python3 verify_all.py
```
