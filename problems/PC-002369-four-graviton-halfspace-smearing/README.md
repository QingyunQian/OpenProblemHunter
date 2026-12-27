# PC-002369: Positive Crossing-Symmetric Wave-Packet Smearing Functional for Four-Graviton Elastic Scattering in 4D Half-Space

Complete, rigorously certified solution to Physics Commons open problem **PC-002369** (posed in Z. Dong, `arXiv:2610.19149`).

## Summary of Main Results

We construct an explicit $\mathrm{ISO}(1,2)$-covariant, $1 \leftrightarrow 3$ crossing-symmetric, $\omega$-shifted twice-subtracted dispersion functional for helicity-preserving four-graviton elastic scattering ($++ \to ++$, all-incoming $++--$) in a 4D Dirichlet-Dirichlet (DD) gapped reflecting strip $y \in [0, Y_0]$ with explicit transfer cutoff $q_{\max} = \Lambda_{\mathrm{EFT}}/\sqrt{2}$, meromorphic tangential TT spin-2 polarizations $H_{i,+} = e_{i,+} \otimes e_{i,+}$, and correlated normal-mode wave packets.

- **Exact Neumann radion decoupling & dipole wall-layer suppression:** First-principles 4D Einstein-Hilbert cubic $\Gamma\Gamma$ calculations prove that the massless Neumann $n = 0$ mode decouples as $O(s_\parallel^0)$ (zero contribution to the twice-subtracted dispersion relation), leaving the gapped odd Dirichlet graviton tower ($m_1 = \pi/Y_0$). The correlated two-mode $\{1, 3\}$ dipole wave packet $\psi_{\mathrm{dip}} = (u_1 - u_3)/\sqrt{2}$ cancels $\psi_+(0) = \psi_+(Y_0) = 0$, giving $\rho_{\mathrm{eff}}(y) = \frac{2}{Y_0}\sin^2(\pi y/Y_0)$, wall-layer fraction $\epsilon_{\mathrm{wall}}(Y_0\Lambda_{\mathrm{EFT}} = 45) = 5.618 \times 10^{-7} < 10^{-6}$, and $O(n^{-8})$ heavy KK exchange convergence.
- **Theorem 1 (Single-mode $n = 1$, $p = 2$, $q_{\max} = \Lambda_{\mathrm{EFT}}/\sqrt{2}$):** Strictly positive for **every** $\ell \in \mathbb{Z}$ and **every** $s_\parallel, u_\parallel \ge \Lambda_{\mathrm{EFT}}^2$ on both UV cuts for $\omega = 0.60\Lambda_{\mathrm{EFT}}^2$ ($Y_0\Lambda_{\mathrm{EFT}} \ge 15$) and $\omega = 0.65\Lambda_{\mathrm{EFT}}^2$ ($Y_0\Lambda_{\mathrm{EFT}} \ge 20$).
- **Theorem 2 (Two-mode $\{1, 3\}$ dipole $4 \times 4$ Hermitian matrix at $Y_0\Lambda_{\mathrm{EFT}} = 45$, $p = 3$, $\omega = 0.60\Lambda_{\mathrm{EFT}}^2$):** The full $4 \times 4$ Hermitian weight matrix $K^{(2)}_\ell(s_\parallel)$ on the joint normal-mode $\times$ polarization space is **strictly positive definite** for **every** $\ell \in \mathbb{Z}$ and **every** $s_\parallel, u_\parallel \ge \Lambda_{\mathrm{EFT}}^2$ on both UV cuts (certified via 123 dyadic $z$-slices, 3-step IBP Gershgorin tail $\min\text{-margin} = +0.2524$, and 11,310 compact-box ortho-Sylvester evaluations with $\min \Delta_{\mathrm{anti}} = +8.9037 \times 10^{-3}$ and $\min \Delta_3 = +5.6312 \times 10^{-9}$).
- **Theorem 3 (4D bulk $d^J_{00} = P_J$ and $d^J_{44}$ corollary):** By the exact $SO(3) \to SO(2)$ identity $d^J_{h,h}(\theta) = \sum_{m=-J}^J [d^J_{m,h}(\pi/2)]^2 e^{-im\theta}$ with exact nonnegative rational weights summing to $1$, every allowed 4D bulk partial wave — all even $J \ge 0$ ($d^J_{00} = P_J$) on the direct cut and all integer $J \ge 4$ ($d^J_{44}$) on the crossed cut — is strictly positive definite for all UV masses $M \ge \Lambda_{\mathrm{EFT}}$.
- **Certified IR-finite bulk four-graviton EFT bounds ($q_{\max} = \Lambda_{\mathrm{EFT}}/\sqrt{2}$, $M_{\mathrm{Pl}}^2 = (8\pi G_N)^{-1}$):**
  - **Primary two-mode $\{1, 3\}$ dipole benchmark ($Y_0\Lambda_{\mathrm{EFT}} = 45$, $\omega = 0.60\Lambda_{\mathrm{EFT}}^2$, $p = 3$, $\epsilon_{\mathrm{wall}} = 5.618 \times 10^{-7}$):**
    $$\frac{g_4\Lambda_{\mathrm{EFT}}^6}{8\pi G_N} + 0.01125\,|\hat{g}_3|^2\Lambda_{\mathrm{EFT}}^8 - 0.08763\,\frac{g_5\Lambda_{\mathrm{EFT}}^8}{8\pi G_N} + \Delta_{\mathrm{other}} \le 200.3184 + \Delta_{\mathrm{KK}}^{\mathrm{EH}} + \Delta_{\mathrm{KK}}^{R^3} + \Delta_{\mathrm{wall}},$$
    with $\Delta_{\mathrm{KK}}^{\mathrm{EH}} \le 2.13 \times 10^{-4}$ and $\Delta_{\mathrm{KK}}^{R^3} \le 1.43 \times 10^{-3}$.
  - **Single-mode $n = 1$ ground state ($Y_0\Lambda_{\mathrm{EFT}} = 15$, $\omega = 0.60\Lambda_{\mathrm{EFT}}^2$, $p = 2$):** $g_4\Lambda_{\mathrm{EFT}}^6/(8\pi G_N) \in [27.9435, 27.9681]$.

## Files

- `proof.md` — Complete self-contained mathematical derivation and rigorous proofs of Theorems 1, 2, and 3, EFT bounds, and negative controls.
- `verify_all.py` — Standalone pure Python 3 standard-library verifier (zero external dependencies) executing all 6 exact interval-arithmetic verification stages.
- `verification_output.txt` — Verbatim stdout and JSON summary from a complete passing run of `python3 -IS verify_all.py` (`46.65s`).
- `log.md` — Technical derivation and engineering log, including dead ends and bugs caught and resolved.
- `trace/session_trajectory_redacted.jsonl` — Redacted session transcript.
- `SHA256SUMS` — SHA-256 integrity checksums for all committed files.

## Reproduction

Requires only Python 3 (standard library only, no third-party packages):

```bash
python3 -IS verify_all.py
```
