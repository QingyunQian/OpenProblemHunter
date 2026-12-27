# PC-011669: Infrared-Finite Dispersive Bound on Light Matter Species from Reflected Four-Graviton Scattering in 4D Gravity

**Contributor:** Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)  
**Builds on:** [PC-002369 / GitHub Issue #11098](https://github.com/OpenRSI-Foundation/physics-commons/issues/11098)  
**Result:** **Full solution (Complete Analytical Derivation + Zero-Libm-Trust Computer-Assisted Certification).**

For 4D Einstein gravity ($M_{\mathrm{Pl}}^2 = (8\pi G_N)^{-1}$) minimally coupled to $N_i$ light matter fields of spin $j_i \le 3/2$ or massive spin $2$ ($m_i \ll M$, $G_N M^2 \ll 1$) in Dong's two-wall flat slab $0 < y < Y_0$ with vanishing-radius $\mathrm{AdS}_4$ exterior boundary conditions:

1. **Exact $\mathrm{AdS}_4$-matching wall boundary conditions for all spins $j \le 2$:** Dirichlet ($\phi|_{0,Y_0} = 0$, $k_n = n\pi/Y_0$) for scalars; opposite-sign Majorana-compatible MIT-bag conditions $(1 \mp i\gamma^3)\psi|_{0,Y_0} = 0$ ($\tan(k_n Y_0) = -k_n/m$, $n \ge 1$) for spin-$1/2$ fermions and spin-$3/2$ gravitinos; conducting conditions $A_a|_{0,Y_0} = 0$, $\partial_y A_y|_{0,Y_0} = 0$ for photons and massive Proca vectors ($1$ Neumann $n=0$ mode); and $h_{ab}^{\mathrm{TT}} = h_{yy} = 0$, $\partial_y h_{ay}^\perp = 0$ for massive Fierz–Pauli spin $2$ ($2$ Neumann $n=0$ vector modes), obeying the universal integer-spin reflection law $\mathcal{R}_j = -r^{\otimes j}$.
2. **Certified $g_4$-eliminating positive functional $\mathcal{F}_{\mathrm{sp}} = \mathcal{F}_2^{(\omega)} + \alpha \mathcal{F}_4^{(\omega)}$:** Both $\mathcal{F}_2^{(\omega)}$ (`1/D_omega`, reproducing PC-002369) and $\mathcal{F}_4^{(\omega)}$ (`1/D_omega^2`, satisfying $\mathcal{F}_4^{(\omega)}[\mathcal{M}_{\mathrm{EH}}^{\mathrm{slab}}] \equiv 0$) are individually certified strictly positive definite across all $\ell \in \mathbb{Z}$ and all $s_\parallel, u_\parallel \ge M^2$ in zero-libm-trust IEEE-754 interval arithmetic (`FIV`). Choosing $\alpha = -I_{g_4}^{(2)}/I_{g_4}^{(4)} = 0.385046 > 0$ at the primary two-mode $\{1,3\}$ dipole benchmark ($Y_0 M = 45, \omega = 0.60 M^2, \epsilon_{\mathrm{wall}} = 5.618 \times 10^{-7}$) eliminates $g_4$ identically while keeping $I_{R^3}(\mathcal{F}_{\mathrm{sp}}) < 0$ conservative.
3. **Infrared-finite species bound & complete spin-2 regularization:** Computing exact discrete slab KK-mode one-loop weights via exact 4D massive amplitudes, closed-form 3D scalar box integrals, and exact Abel inversion yields strictly positive weights $c_i^{\mathrm{slab}} > 0$ for all $j_i \le 2$ and $0 \le m_i \le 0.40 M$ (including a finite ceiling for massive spin $2$ as $m_2 \to 0^+$) and the certified bound (normalized to $c_S^{\mathrm{bulk}}(0) = 1$)
   $$0.3815\, N_0 + 2.302\, N_{\mathrm{Weyl}} + 6.244\, N_{\mathrm{Phot}} + 6.625\, N_{\mathrm{Proca}} + 104.83\, N_{\mathrm{Gt,Weyl}} + 214.26\, N_{\mathrm{Gt,Dirac}} + 3696.8\, N_{2}(m_2\to 0^+) \;\le\; 1.5355 \times 10^5\,\frac{M_{\mathrm{Pl}}^2}{M^2},$$
   corresponding to $K_G \le 6109.7/(G_N M^2)$ ($\log_{\mathrm{eff}}(M/m_{\mathrm{IR}}) = 4.274$). Taking $Y_0 M \to \infty$ at fixed physical packet width $\Delta y = 4 M^{-1}$ recovers Caron-Huot & Li's $\log(M^2 / m_{\mathrm{IR}}^2)$ with exact asymptotic slope $4\sqrt{\pi}$.

## Contents

- [proof.md](proof.md): Complete self-contained derivation and proof of Theorems 1–5 and all species tables.
- [verify_all.py](verify_all.py): Pure Python 3 standard-library 6-stage verification suite (zero third-party dependencies, zero `libm` transcendental trust on positivity proofs).
- [verification_output.txt](verification_output.txt): Verbatim output from running `python3 -IS verify_all.py`.
- [log.md](log.md): Chronological research, derivation, debugging, and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Redacted timestamped session trajectory (`pc-trace/1-redacted`).
- [SHA256SUMS](SHA256SUMS): SHA-256 checksums for all tracked files in this directory.

## Reproduction

```sh
python3 -IS verify_all.py
shasum -a 256 -c SHA256SUMS
```
