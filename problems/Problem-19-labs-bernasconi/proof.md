# Technical Report & Verification Proof: Problem 19 (`labs-bernasconi`)

## 1. Problem Formulation & Exact Conventions

For a binary sequence $s = (s_0, \dots, s_{n-1}) \in \{-1, +1\}^n$ (encoded in `submission/sequences.json` via `'0' -> -1`, `'1' -> +1`), the aperiodic autocorrelations, Bernasconi energy, merit factor, and peak sidelobe level (PSL) are
$$C_k(s) = \sum_{i=0}^{n-1-k} s_i s_{i+k}, \qquad E(s) = \sum_{k=1}^{n-1} C_k(s)^2, \qquad F(s) = \frac{n^2}{2 E(s)}, \qquad \mathrm{PSL}(s) = \max_{1 \le k \le n-1} |C_k(s)|.$$
For odd length $n = 2m + 1$, the valid skew-symmetric subspace is defined by the shifted parity condition
$$s_{n-1-i} = (-1)^{i + m} s_i \qquad (0 \le i \le n - 1),$$
which is consistent at the midpoint $i = m$ for both $n \equiv 1$ and $n \equiv 3 \pmod 4$ and forces every odd-lag autocorrelation $C_{2r+1}(s) \equiv 0$ identically, reducing the free dimension to $m + 1$ spins ($m + 1 = 264$ for $n = 527$). Furthermore, for any odd $n = 2m+1$ and skew-symmetric $s$, every even lag satisfies $C_{2r}(s) \equiv n - 2r \equiv 1 \pmod 2$, so $C_{2r}^2 \equiv 1 \pmod 8$ and $E(s) \equiv m \pmod 8$ (for $n = 527$, $m = 263 \equiv 7 \pmod 8$, verified $18{,}727 \equiv 7 \pmod 8$).

**Strict First-Principles Compliance.** No published LABS sequence tables (including sequence tables in `arXiv:2409.07222` or prior community submissions `#85`, `#159`) were ever downloaded, inspected, or used as seeds. The entire search and deterministic replay proceeded strictly from mathematical prefix constructions and pseudorandom seeds.

---

## 2. Exact Zero-Excess Outer-Tail Potential Prefixes

Consider restricting the first $p$ spins $s_0, \dots, s_{p-1}$ of an odd-length skew-symmetric sequence (which simultaneously fixes the last $p$ spins $s_{n-p}, \dots, s_{n-1}$). Every even outer-tail lag $k \in \{n - p, \dots, n - 1\}$ is completely determined by the prefix alone, contributing the outer-tail potential
$$U(p) = \sum_{\substack{k = n - p \\ k \text{ even}}}^{n - 1} C_k^2 \ge \left|\{k \in [n-p, n-1] : k \text{ even}\}\right| =: \mathrm{lags}(p),$$
since each even lag $C_k$ is an odd integer and therefore $C_k^2 \ge 1$.

A key structural finding of our search is that 4-run chirp-modulated skew prefixes with run lengths $[a, a, c, d]$ where $a$ is odd and $c < d$ — specifically `[19, 19, 5, 7]` ($p = 50$) and `[19, 19, 5, 9]` ($p = 52$) — **saturate this exact theoretical lower bound**:
- `[19, 19, 5, 7]` ($p = 50$): `lags = 25`, $U = 25$, **$U / \mathrm{lags} = 1.0000$** ($|C_k| = 1$ for all 25 prefix-determined even lags).
- `[19, 19, 5, 9]` ($p = 52$): `lags = 26`, $U = 26$, **$U / \mathrm{lags} = 1.0000$**.
- By contrast, shifting the leading pair from odd to even (`[20, 20, 5, 7]`, $p = 52$) yields `lags = 26`, $U = 250$, $U / \mathrm{lags} = 9.6154$ — nearly a $10\times$ outer-tail energy penalty (and even the 2-run even prefix `[20, 20]` already incurs $U / \mathrm{lags} = 5.00$).

Locking Stage 1 to a zero-excess-tail prefix restricts the high-dimensional search into a deep low-energy funnel while preserving low short-lag energy; releasing the lock ($p_{\text{fix}} = 0$) in Stage 2 allows the boundary runs to relax (for `18,727`, shifting cleanly from `[19, 19, 5, 7]` to `[19, 18, 7, 6, ...]`), triggering a $\sim 1{,}500$-point energy plunge.

---

## 3. GPU `__dp4a` Skew-SAW Solver & Bit-for-Bit Deterministic Replay

Our solver `labs_gpu_dp4a_saw.cu` runs 432 parallel memetic Self-Avoiding Walk (SAW) walkers on an NVIDIA A800 GPU (`nvcc -O3 -arch=sm_80`), using:
1. **Parity-split 4-way `int8` `__dp4a` inner products** to evaluate all $m + 1$ candidate skew-symmetric single-bit flip deltas in parallel per block (exactness verified by `--selftest`: `dp4a == scalar == CPU O(n^2)` on all four benchmark lengths `451, 455, 493, 527`);
2. **Per-block 32 KB shared-memory Bloom filter** for self-avoiding memory with periodic memetic elite selection and multi-mode perturbation (`kmode`);
3. **Exact two-stage bit-for-bit deterministic replay** (`38.6 s` total wall time on A800):
   - **Stage 1** (`pref_fin09_191957.txt`, `[19, 19, 5, 7]`, $p_{\text{fix}} = 50$, seed `35009`, 65 generations, `21.8 s`): converges to $E = 20{,}295$.
   - **Stage 2** ($p_{\text{fix}} = 0$, seed `36009`, 45 generations, `16.8 s`): hits **$E = 18{,}727$** at generation `10`, walker `342`, `kmode = 6` (`4.1 s` into Stage 2).
   - **Independent Secondary Replay** (`pref2_p19_19_5_9.txt`, `[19, 19, 5, 9]`, $p_{\text{fix}} = 52$, Stage-1 seed `5108` $\to E = 20{,}639$, Stage-2 seed `6108` $\to$ **$E = 19{,}263$** at gen `23`, walker `315`), yielding a second completely distinct record-beating sequence at 8-symmetry Hamming distance `200 / 527` from `18,727`.

---

## 4. Exact Verification & Deep Local-Optimality Certificates

Running `python3 verify_all.py` (pure Python standard library, exact arbitrary-precision integers) certifies:
- **Primary Champion (`n = 527`)**:
  - $E = 18{,}727$, $F = 277{,}729 / 37{,}454 \approx 7.41520265$, `skew = True`, `odd_lag_E = 0`, `PSL = 29`, $E \bmod 8 = 7$.
  - Margin vs frozen record $R_{527} = 19{,}343$: **`-616`**; margin vs accepted community record `#159` ($E = 19{,}199$): **`-472`**.
  - Exact official Problem 19 score:
    $$\mathrm{score}(527, 18727) = 30 + 70 \cdot \frac{19343 - 18727}{19343 - 15429} = 30 + 70 \cdot \frac{616}{3914} = 41.016863 \quad (\text{milestone } \mathrm{L3}).$$
  - **Exhaustive 1-flip and 2-flip local minimality in full unrestricted space**: $\min_{d_H(s', s) = 1} E(s') \ge 18{,}727$ and $\min_{d_H(s', s) = 2} E(s') \ge 18{,}727$ across all $527$ single-bit flips and all $\binom{527}{2} = 138{,}601$ two-bit flips.
- **Extended GPU Optimality Audits on `18,727`**:
  - Full unrestricted batched GPU `impxLast` (`labs_gpu_impxlast_full.cu`): `2,000,301` pivots / `33,444,011` unique full-space states explored up to `popE = 22,399` (`+3,672` energy barrier, zero improving states found), supplemented by `130M` full-space SAW steps and sliding-window shifts $k \in \{1..4\}$.
  - 136-bit exact skew LNS (`labs_gpu_exact_lns_saw.cu`): independently reconstructed `18,727` (`ham = 0`) from noise across `ODD_PARITY`, `OUTER_136`, `INNER_136`, `MID_136`, `BLK2OF4`, and `RND_SUB_136`, plus `194M` steps of 128 KB Bloom plunge (`labs_gpu_128kb_plunge.cu`) and `648M` steps of basin-hopping SAW (`labs_gpu_bh_saw.cu`).
- **Secondary Independent Champion (`n = 527`)**: $E = 19{,}263$ ($F = 7.20887193$, `skew = True`, `PSL = 25`, margin `-80` vs $R_{527}$, `score = 31.430761`), 8-symmetry Hamming distance `200 / 527` from `18,727`.
- **Best First-Principles Discoveries on Other Lengths** (documented in `data/all_lengths_summary.json`, not included in `submission/sequences.json` since above frozen records): `n = 493`: $E = 17{,}606$ ($F = 6.9024$); `n = 455`: $E = 15{,}035$ ($F = 6.8848$); `n = 451`: $E = 14{,}673$ ($F = 6.9311$).
