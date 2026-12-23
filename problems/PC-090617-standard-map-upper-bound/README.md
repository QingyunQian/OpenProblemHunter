# PC-090617: Rigorous Continuum Upper Bound $`K^* \le 521643105 / 2^{29} < 0.971636`$ for the Chirikov Standard Map

**Sole contributor:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou), `QingyunQian`)  
**Problem:** Physics Commons `PC-090617` (Community Issue `#4982`) — Upper-side six-digit milestone ($`K^* \le 0.971636`$)

## Main Theorem

For the Chirikov standard map on $\mathbb{T} \times \mathbb{R}$ ($`\mathbb{T} = \mathbb{R}/\mathbb{Z}`$),

$$
T_K(x, y) = \left(x + y',\; y'\right), \qquad y' = y - \frac{K}{2\pi}\sin(2\pi x),
$$

there exists **no rotational invariant circle (RIC)** for **every real parameter**

$$
K \ge U := \frac{521643105}{536870912} = \frac{521643105}{2^{29}} = 0.97163599915802478790283203125 < 0.971636.
$$

Hence

$$
K^* := \sup\{K \ge 0 : T_K \text{ has a RIC}\} \le \frac{521643105}{2^{29}} < 0.971636.
$$

The proof is **100% self-contained over the entire continuum $`[U, \infty)`$**: the interval $`[U, 2]`$ is certified by a finite binary-tree computer-assisted proof (`cert_pc090617.bin`) verified with zero `libm` trigonometric calls, and $`[2, \infty)`$ is excluded analytically in one line ($`\xi_1 = 1 - K/2 \le 0`$). Combined with Theorem 6.1 of Figueras, Haro, and Luque (2017) ($`K_{\mathrm{gold}} \ge 0.9716`$), this gives the certified continuum bracket

$$
0.9716 \le K_{\mathrm{gold}} \le K^* \le \frac{521643105}{2^{29}} < 0.971636,
$$

enclosing Greene's numerical critical value $`K_c \approx 0.971635406`$.

## Method Highlights

1. **Elementary Symmetry-Line Sturm Cone-Crossing Theorem (`proof.md`, Theorem 1):** Using Birkhoff's theorem, symmetries $`S(x,y)=(x,y+1)`$ and $`I(x,y)=(-x,-y)`$, and the reversing involution $`R_0(x,y) = (-x, y - \frac{K}{2\pi}\sin(2\pi x))`$ fixing $\{x=0\}$, any RIC intersecting $`(0, y_0)`$ must satisfy $`\xi_n > 0`$ strictly for all $n \ge 1$, where $`\xi_0 = 1`$, $`\xi_1 = 1 - K/2`$, $`\xi_{n+1} = (2 - K\cos(2\pi x_n))\xi_n - \xi_{n-1}`$. No smoothness of the RIC is assumed.
2. **Exact Dyadic Sheared Coordinates:** Reparameterizing $`y_0(u, K) = u + s_g(K - U)`$ with exact 35-bit dyadic slope $`s_g = 21104505495 / 2^{40}`$ aligns the box axes with the critical golden-cantorus manifold, cutting $`K`$-sensitivity from $\sim 7 \times 10^7$ down to $`O(1)`$–$`O(10^2)`$ while covering $`[0, 1/2] \times [U, 2]`$ strictly inside $`[-1/32, 1/2] \times [U, 2]`$.
3. **2D Double-Double Abel-Wronskian Taylor Model + $16 \times 16$ Zero-Wave Sweeper:** Total-degree $D \in \{2, 4, 6, 8\}$ bivariate double-double polynomial enclosures propagate $`x_n, y_n, \xi_n, \psi_n`$ with zero-`libm` octant-reduced degree-24/25 Taylor $\sin/\cos$, exact discrete Abel-Wronskian variation-of-parameters remainders against the growing basis $`\psi_n \approx B_n`$ (eliminating matrix wrapping over $10^6$ steps), and a $16 \times 16$ exact dyadic subcell sweeper.

## Repository Contents

| File | Description |
| :--- | :--- |
| `proof.md` | Complete self-contained mathematical proof of Theorems 0–3, Lemmas 1–4, and error bounds |
| `pc090617_engine.hpp` | Self-contained C++20 verification engine (IEEE-754 outward rounding, double-double, zero-`libm` trig, Tiers 0–4) |
| `verify_pc090617.cpp` | Standalone zero-oracle parallel C++20 verifier replaying `cert_pc090617.bin` |
| `prove_pc090617.cpp` | Adaptive prover generating `cert_pc090617.bin` from scratch |
| `cert_pc090617.bin` | Compact binary preorder partition certificate covering $`[-1/32, 1/2] \times [U, 2]`$ |
| `verify_independent.py` | Standard-library Python 3 independent auditor (exact rational tree/area, 70-digit constant/trig checks, negative controls, full C++20 replay) |
| `verification_output.txt` | Full output log of `verify_independent.py` and `verify_pc090617` |
| `trace/log.md` | Concise chronological research and derivation summary |
| `trace/session_trajectory_redacted.jsonl` | Redacted genuine AI reasoning trajectory of this session |
| `SHA256SUMS` | SHA-256 integrity checksums for all tracked files |

## How to Reproduce and Verify

Requires only a C++20 compiler (`g++` with OpenMP recommended, or single-threaded fallback) and Python 3 (stdlib only):

```bash
# Full 6-stage independent audit (exact rationals, 70-digit constants, trig check,
# negative controls at K=0.9716 & K=0.971635, and complete C++20 certificate replay):
python3 verify_independent.py

# Or compile and run the standalone C++20 certificate verifier directly:
g++ -O3 -fno-fast-math -ffp-contract=off -fopenmp -std=c++20 verify_pc090617.cpp -o verify_pc090617
./verify_pc090617 cert_pc090617.bin

# Verify checksums:
sha256sum -c SHA256SUMS
```

## Certificate & Verification Summary

- **Certified rational bound:** $`U = 521643105 / 2^{29} = 0.97163599915802478790283203125 < 0.971636`$ (continuum $`[U, 2]`$ certified + $`[2, \infty)`$ analytic).
- **Certificate size:** `78,383` bytes (`78,295` binary tree nodes, `39,148` leaves: `T0=1,296`, `T1=10,097`, `T2=17,441`, `T3=8,203`, `T4=2,111`).
- **Verification result:** `0 / 39,148` failed leaves, exact rational area residual `0/1` (`0.000e+00` in 106-bit `dd`), max kill step `N = 1,002,528`, `982,564,084` total orbit steps, replay time `230.6s` (`192.4s` standalone) on 80 OpenMP threads.
- **Negative controls:** Confirmed `verify_tier_dd` returns `0` (does NOT exclude) on boxes enclosing the existing golden circle at $K = 0.9716$ (Figueras–Haro–Luque 2017) and $K = 0.971635$.

## License

Text and proof materials are provided under CC BY 4.0; source code is provided under Apache-2.0.
