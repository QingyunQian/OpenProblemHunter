# PC-91147: Reaching the Spherical Dark-Trap Bound to Relative Order $R^{-2/3}$

**Contributor:** Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)  
**Problem:** [Physics Commons PC-91147 / GitHub Issue #10160](https://github.com/OpenRSI-Foundation/physics-commons/issues/10160)  
**Result:** **Full solution (Affirmative — YES).** There exist finite constants $C, R_0 > 0$ such that for every real $R \ge R_0$,
$$1 - \frac{B(R)}{U(R)} \le C R^{-2/3}.$$

## Overview

Zhang and Cui proved $0 < 1 - B(R)/U(R) \le C' R^{-2/3}\log R$ using a single axisymmetric family and showed that any field with power concentrated in low azimuthal orders $|m| \le \rho R$ about even one axis incurs a $\log(1/\rho)$ penalty. Here we resolve the full problem in the affirmative by constructing an explicit coherent **two-axis quadrature** Maxwell angular spectrum:

- Two perpendicular zonal-axis families (along $\hat z$ and $\hat x$) are modulated by fixed $C^\infty$ complementary envelopes $g_1, g_2 \in C^\infty(S^2; \mathbb{R})$ with $\chi_1^2 + \chi_2^2 \equiv 1$, each vanishing identically on open polar caps around its own axis ($\sin\theta_z \ge \sqrt{7}/4$ on $\operatorname{supp}(g_1)$, $\sin\theta_x \ge 1/2$ on $\operatorname{supp}(g_2)$).
- Truncating $g_1, g_2$ at spherical harmonic degree $M = \lfloor c_0 R^{1/3} \rfloor$ produces exact finite-bandwidth scalar targets $u_j = \tilde g_j Y_n^{(j)}$ ($|\ell - n| \le M$) with $O(1)$ degree variance and super-polynomially decaying spectral tails $\|\tilde\phi_{j, n+k}\|_{L^2} \le C_q (1 + |k|)^{-q}$.
- Combining the two real fields in $90^\circ$ complex quadrature ($\tilde\phi_{1,\ell} + i \tilde\phi_{2,\ell}$) ensures **exact orthogonality** between axes in both the input power $\|a\|_{L^2}^2$ and the pointwise output intensity $|E_a(R\omega)|^2$.
- A three-term polynomial expansion of the TM tangential leakage multiplier $W_\ell = \sqrt{\lambda_n}(R j_\ell(R))'/(\lambda_\ell j_\ell(R))$ in $s_\ell = (\lambda_\ell - \lambda_n)/(2n+1)$, combined with the commutator identity $[-\Delta_S, L_a] = 0$, bounds the entire TM tangential leakage uniformly by $O(R^{-2/3})$ across all radii $R \ge R_0$, including transitions between maximizing degrees.

## Contents

- [proof.md](proof.md): Complete self-contained proof of Theorem 1 and asymptotic analysis.
- [verify_all.py](verify_all.py): Independent 5-suite numerical verification script (NumPy/SciPy).
- [verification_output.txt](verification_output.txt): Recorded output from running `verify_all.py`.
- [log.md](log.md): Chronological research and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Redacted timestamped session trajectory.
- [SHA256SUMS](SHA256SUMS): SHA-256 checksums for all tracked files in this directory.

## Reproduction

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```

### Summary of Verification Results

| Suite | Scope | Key Verified Outcome |
|---|---|---|
| Suite 1 | Direct 2D plane-wave integration ($R = 32, 64, 96$) | $\max |s\cdot a|/\max|a| \le 2.4 \times 10^{-15}$, $|\int a\, d\sigma|/\sqrt{P} \le 6.1 \times 10^{-15}$, $|P_{\mathrm{dir}}/P_{\mathrm{form}}-1| \le 2.3\times 10^{-12}$, $\max|E_{\mathrm{dir}}-E_{\mathrm{mul}}| \le 4.7\times 10^{-12}$ |
| Suite 2 | Bessel bounds & Lemma 3.2 ($R \in [200, 50000]$, regular & switch radii) | $\min j_\ell^2/U \ge 0.674$, $\max|\gamma_1| R^{2/3} \le 1.73$ ($\to 2^{2/3}u_* = 1.617$), remainder constant $\le 1.62$ |
| Suite 3 | Polar asymptotics on $\sin\theta \ge 1/2$ ($n = 64 \dots 4096$) | $n\max|(\pi\sin\theta/4)(Y_n^2+Y_n'^2/\lambda_n)-1| \le 0.86$, $\max|\partial_\theta^r Y_n|/n^r \le 1.64$ ($r \le 3$) |
| Suite 4 | $C^\infty$ proof family scaling ($R = 192 \dots 6144$) | Super-polynomial harmonic decay, bounded degree variance $\to 3.588$, power constant $\to 12.41$ |
| Suite 5 | Sharp $p=3/2$ two-axis scaling ($R = 96 \dots 3072$) & azimuthal tails | $B(3072)/U(3072) \approx 0.9849$, flat $R^{2/3}D_R \in [3.19, 4.00]$, $R^{2/3}(UP-1)=2.8565$ (theory $2.856$), $T_e(\hat a, 0.1) > 0.45$ along $\hat x, \hat y, \hat z, (1,1,1)/\sqrt{3}$ |

## License

Text and data are licensed under CC BY 4.0; code (`verify_all.py`) is licensed under Apache-2.0.
