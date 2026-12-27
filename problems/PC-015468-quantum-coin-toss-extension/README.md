# PC-15468: Impossibility of Information-Theoretically Composable Quantum Coin-Toss Extension

**Contributor:** Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)  
**Problem:** Physics Commons `PC-15468` (`PC-015468`) — *Information-theoretically composable coin-toss extension with quantum communication* (Portmann & Renner, *Rev. Mod. Phys.* 94, 025008 (2022), `arXiv:2102.00021`, Section IV.C.2)  
**Result:** **Full solution (Negative — Proved).** For all integers $n > m \ge 1$ and every quantum protocol (arbitrary round count, arbitrary Hilbert-space dimension, arbitrary entanglement, and arbitrary adaptive scheduling) constructing an ideal $n$-bit coin-toss resource $CT'_n$ (with adversarial early-learning and delivery/delay/abort control) from an ideal $m$-bit coin-toss resource $CT_m$ (or $CT'_m$) and bidirectional quantum communication $\leftrightarrow_Q$, the composable distinguishing advantage satisfies
$$
\varepsilon \;\ge\; \frac{1 - 2^{-(n-m)}}{4} \;\ge\; \frac{1}{8}.
$$

## Summary of Theorems

| Result | Assumed Resource | Target Resource | Lower Bound on $\varepsilon$ | Dependence on Rounds / Dim |
|---|---|---|---|---|
| **Theorem 1** | $[CT_m \mid \leftrightarrow_Q]$ (or $[CT'_m \mid \leftrightarrow_Q]$) | Unfair/aborting $CT'_n$ | $\frac{1 - 2^{-(n-m)}}{4} \ge \frac{1}{8}$ (and $\varepsilon_{\mathrm{corr}} + 2\varepsilon_B + \varepsilon_A \ge 1 - 2^{-(n-m)}$) | Completely independent |
| **Corollary 1b** | $[CT_m \mid \leftrightarrow_Q]$ | $p$-biased unfair $CT'_{n,p}$ ($p \in [0, 1)$) | $\frac{(1-p)^2(1 - 2^{-(n-m)})}{4} \ge \frac{(1-p)^2}{8}$ | Completely independent |
| **Corollary 1c** | $[P_X \mid \leftrightarrow_Q]$ | Unfair $[P_Y]'$ ($|\operatorname{supp}(P_X)| < 2^{H_\infty(P_Y)}$) | $\frac{1 - |\operatorname{supp}(P_X)| 2^{-H_\infty(P_Y)}}{4}$ | Completely independent |
| **Proposition 1** | $[CT_m \mid \leftrightarrow_Q]$ | Unfair/aborting $CT'_n$ | Achievable upper bound $\varepsilon^*(m, n) \le \frac{1 - 2^{-(n-m)}}{2}$ (tight within factor $< 2$) | 1-message split-seed protocol |
| **Theorem 2** | Synchronized $[CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q]$ (arbitrary pre- & post-comm) | Unfair/aborting $CT'_n$ | $\frac{1 - 2^{-(n-m)}}{2^m + 2} > 0$ ($\ge \frac{1}{8}$ at $m = 1$) | Independent of rounds & dim |
| **Theorem 3** | Synchronized $[CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q]$ (one-sided quantum pre-comm) | Unfair/aborting $CT'_n$ | $\frac{1 + 3\Delta - \sqrt{1 + 6\Delta - \Delta^2}}{10} \ge \frac{5 - \sqrt{15}}{20} \approx 0.05635$ | Independent of $m, n$, rounds & dim |

## Contents

- [proof.md](proof.md): Complete self-contained mathematical proof of Theorems 1–3, Corollaries 1a–1c, and Proposition 1.
- [verify_all.py](verify_all.py): Independent 6-suite numerical and exact density-matrix verification script (NumPy/SciPy).
- [verification_output.txt](verification_output.txt): Recorded output from executing `verify_all.py`.
- [log.md](log.md): Chronological research, proof-development, and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Redacted timestamped session trajectory (`pc-trace/1-redacted`).
- [SHA256SUMS](SHA256SUMS): SHA-256 checksums for all tracked files in this directory.

## Reproduction

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```
