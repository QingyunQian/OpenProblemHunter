# PC-15468: Impossibility of Information-Theoretically Composable Quantum Coin-Toss Extension

**Contributor:** Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)  
**Problem:** Physics Commons `PC-15468` (`PC-015468`) — *Information-theoretically composable coin-toss extension with quantum communication* (Portmann & Renner, *Rev. Mod. Phys.* 94, 025008 (2022), `arXiv:2102.00021`, Section IV.C.2)  
**Result:** **Full solution for the on-request seed model (Negative — Proved); partial for the synchronous both-requested seed model.**
- **On-request seed model ($[CT_m \mid \leftrightarrow_Q]$ or unfair $[CT'_m \mid \leftrightarrow_Q]$):** When the ideal $m$-bit seed is **available on request before any quantum communication** (the standard Constructive Cryptography model of Seiler & Maurer 2016), for all integers $n > m \ge 1$ and every quantum protocol (arbitrary round count, arbitrary Hilbert-space dimension, arbitrary entanglement, and arbitrary adaptive scheduling) constructing an ideal $n$-bit coin-toss resource $CT'_n$ (with adversarial early-learning and delivery/delay/abort control), the composable distinguishing advantage satisfies the universal constant bound
$$
\varepsilon \;\ge\; \frac{1 - 2^{-(n-m)}}{4} \;\ge\; \frac{1}{8}.
$$
- **Synchronous both-requested seed model ($[CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q]$):** When the $m$-bit seed is released **only after both parties ask for it** (allowing quantum pre-communication before the seed is generated), every quantum protocol satisfies $\varepsilon \ge \frac{1 - 2^{-(n-m)}}{2^m + 2} > 0$ (ruling out vanishing error for every fixed $m \ge 1$, and recovering $\varepsilon \ge 1/8$ at $m = 1$), and every protocol with one-sided quantum pre-communication satisfies the $m$-independent universal floor $\varepsilon \ge \frac{5 - \sqrt{15}}{20} \approx 0.05635$. However, **two-sided pre-communication with growing $m$ in the synchronous both-requested seed model is not settled**, since $\frac{1 - 2^{-(n-m)}}{2^m + 2} \to 0$ as $m \to \infty$.

## Summary of Theorems

| Result | Assumed Resource | Target Resource | Bound on $\varepsilon$ | Scope / Dependence on $m$, Rounds & Dim |
|---|---|---|---|---|
| **Theorem 1** | On-request $[CT_m \mid \leftrightarrow_Q]$ (or $[CT'_m \mid \leftrightarrow_Q]$) | Unfair/aborting $CT'_n$ | $\varepsilon \ge \frac{1 - 2^{-(n-m)}}{4} \ge \frac{1}{8}$ (and $\varepsilon_{\mathrm{corr}} + 2\varepsilon_B + \varepsilon_A \ge 1 - 2^{-(n-m)}$) | Completely independent of $m, n$, rounds & dim |
| **Corollary 1b (Part I)** | On-request $[CT_m \mid \leftrightarrow_Q]$ | $p$-biased $CT'_{n,p}$ ($p \in [0, 1)$, coin-oblivious seed simulators) | $\varepsilon \ge \frac{(1-p)^2(1 - 2^{-(n-m)})}{4} \ge \frac{(1-p)^2}{8}$ | Completely independent of $m, n$, rounds & dim |
| **Corollary 1b (Part II)** | On-request $[CT_m \mid \leftrightarrow_Q]$ | $p$-biased $CT'_{n,p}$ (unrestricted simulators) | Sharp threshold at $p = 1/2$: $\varepsilon \ge \max\bigl(\frac{1 - 2p - (1-p)^2 d}{6 - (1-p)d}, \frac{(1-2p)(1+\sqrt{1-2d})^2}{4(7+\sqrt{1-2d}+1/p)}\bigr) > 0$ for all $p \in [0, 1/2)$ ($d = 2^{-(n-m)}$); exact $\varepsilon = 0$ achievable for all $p \in [1/2, 1]$ | Impossible $\forall p \in [0, 1/2)$ (independent of $m, n$, rounds, dim); exact dictator protocol $\forall p \in [1/2, 1]$ |
| **Corollary 1c** | On-request $[P_X \mid \leftrightarrow_Q]$ | Unfair $[P_Y]'$ ($|\operatorname{supp}(P_X)| < 2^{H_\infty(P_Y)}$) | $\varepsilon \ge \frac{1 - |\operatorname{supp}(P_X)| 2^{-H_\infty(P_Y)}}{4}$ | Completely independent of rounds & dim |
| **Proposition 1** | On-request $[CT_m \mid \leftrightarrow_Q]$ | Unfair/aborting $CT'_n$ | Achievable upper bound $\varepsilon^*(m, n) \le \frac{1 - 2^{-(n-m)}}{2}$ (tight within factor $< 2$) | 1-message split-seed protocol |
| **Theorem 2** | Synchronized both-requested $[CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q]$ (two-sided pre- & post-comm) | Unfair/aborting $CT'_n$ | $\varepsilon \ge \frac{1 - 2^{-(n-m)}}{2^m + 2} > 0$ ($\ge \frac{1}{8}$ at $m = 1$) | Independent of rounds & dim; **vanishes as $m \to \infty$ (growing-$m$ two-sided case open)** |
| **Theorem 3** | Synchronized both-requested $[CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q]$ (one-sided quantum pre-comm) | Unfair/aborting $CT'_n$ | $\varepsilon \ge \frac{1 + 3\Delta - \sqrt{1 + 6\Delta - \Delta^2}}{10} \ge \frac{5 - \sqrt{15}}{20} \approx 0.05635$ | Independent of $m, n$, rounds & dim |

## Contents

- [proof.md](proof.md): Complete self-contained mathematical proof of Theorems 1–3, Corollaries 1a–1c (including both coin-oblivious and unrestricted $p$-biased analyses), and Proposition 1.
- [verify_all.py](verify_all.py): Independent 7-suite numerical and exact density-matrix verification script (NumPy/SciPy).
- [verification_output.txt](verification_output.txt): Recorded output from executing `verify_all.py`.
- [log.md](log.md): Chronological research, proof-development, revision, and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Redacted timestamped session trajectory (`pc-trace/1-redacted`).
- [SHA256SUMS](SHA256SUMS): SHA-256 checksums for all tracked files in this directory.

## Reproduction

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```
