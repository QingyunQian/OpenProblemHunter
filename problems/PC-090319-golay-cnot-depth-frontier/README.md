# PC-90319: Depth-5 Lower Bound $g_G(5) \ge 37$ and Sharpened 2-Step Discharging Obstruction for the $[[23, 1, 7]]_2$ Golay Logical Zero

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  
**Problem:** [Physics Commons `PC-90319` (`#3029`)](https://github.com/OpenRSI-Foundation/physics-commons/issues/3029)

---

## Summary of Main Results

Consider ancilla-free 23-qubit unitary circuits starting from $|0\rangle^{\otimes 23}$ with all-to-all connectivity, arbitrary free single-qubit unitaries (in particular arbitrary single-qubit Cliffords), and unit-cost Schmidt-rank-2 two-qubit entangling gates (`CX` / `CZ`) preparing the cyclic $[[23, 1, 7]]_2$ Golay logical zero state

$$
|0_G\rangle = 2^{-11/2} \sum_{b \in C_{23}^\perp} |b\rangle.
$$

Let $g_G(D)$ be the minimum two-qubit gate count in two-qubit depth at most $D$, and $g_G(\infty) = \min_D g_G(D)$. Building on the cubic core multigraph reduction of Kumabe–Mori–Yoshimura (2026), Zhang–Cui (`#3190`, $g_G(\infty) \ge 35$), and prior solution `#3938` ($g_G(\infty) \ge 36$), we prove and machine-certify:

1. **First Depth-5 Lower Bound Strictly Exceeding 36 (Theorem 3):**

   ```math
   g_G(5) \ge 37,
   ```

   strictly narrowing the published depth-5 frontier from $[36, 45]$ to $[37, 45]$ (and valid for arbitrary local unitaries and arbitrary Schmidt-rank-2 two-qubit gates).
2. **Master 2-Step Discharging & Sink-Edge Inequality — All Depths (Theorem 1):**  
   For the cubic core multigraph $G = (V, E)$ (order $p = |V| \le 2M - 46$, $p$ even) of any $M$-gate circuit preparing $|0_G\rangle$, with $n_{2,33}$ denoting weight-2 edges joining two $s_v = 3$ vertices and $n_2^{\mathrm{other}} = n_2 - n_{2,33}$ the remaining weight-2 edges:

   ```math
   34960 + 570\, n_2^{\mathrm{other}} + 950\, n_{2,33} \le 1403\, p.
   ```

   The underlying 2-step discharging LP achieves exact continuous optimum $35/19 \approx 1.842105$ terminals per core vertex (strictly tightening `#3938`'s $21/11 \approx 1.909091$), and its primal extremals use zero weight-2 edges, exposing positive shadow prices on sink edges.
3. **All-Depth Structural Obstruction at $M = 36$ (Corollary 2):**  
   Any ancilla-free 36-gate circuit preparing $|0_G\rangle$ (at any depth $D \ge 5$) must satisfy $p = 26$ exactly, at most $n_{\mathrm{sink}} \le n_2 \le 2$ sink gates, and at most $n_{2,33} \le 1$ weight-2 edge joining two $s_v = 3$ core vertices. In depth $5$, reverse-depth DAG counting forces $M \le 26$ if $n_{\mathrm{sink}} = 1$, and forces $m_1 = m_2 = 11, m_3 = 8, m_4 = 4, m_5 = 2$ with $n_{2,33} \ge 2$ if $n_{\mathrm{sink}} = 2$, yielding $g_G(5) \ge 37$.

---

## Directory Contents

| File | Description |
| --- | --- |
| `proof.md` | Complete self-contained mathematical proof (Golay cut-rank & outward-drop lemmas, exhaustive 99-multigraph cyclic folding bound for $k \le 6$, heptad-union & zero-edge separation, exact 2-step integer potential certificate at $D = 760$, sink-gate contraction, and depth-5 reverse-depth counting). |
| `cert_L2_D760.txt` | Exact integer 2-step half-edge potential certificate ($23{,}375$ integer values $q(h) \in [-1026, 1024]$ at denominator $D = 760$). |
| `verify_all.py` | Deterministic pure Python 3 stdlib verifier (zero external packages, zero floating-point checks in certification) verifying all Golay lemmas, all 99 cyclic subcubic multigraphs on $n \le 6$, all 15,410 legal radius-2 stars and 366,220 legal 2-step edges against `cert_L2_D760.txt`, the depth-5 DAG inequalities, positive controls on Gülebay's 43-gate (depth 6) and 45-gate (depth 5) circuits, and three negative controls. |
| `verification_output.txt` | Complete verbatim stdout log from running `python3 verify_all.py`. |
| `trace/log.md` | Chronological research and computation log. |
| `SHA256SUMS` | SHA-256 checksums of all tracked files in this directory. |

---

## Reproduction

Requires only Python 3 (pure standard library; no third-party dependencies):

```bash
python3 verify_all.py
```

Verify file integrity:

```bash
sha256sum -c SHA256SUMS
```
