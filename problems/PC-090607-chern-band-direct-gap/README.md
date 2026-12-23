# PC-090607: Uniform Direct-Gap Positivity ($`h \ge 1/5`$), $B=\pi$ Dirac-Cone Resolution, and Super-Linear $`O(h^{2/3})`$ Small-$`h`$ Positivity for the Infinite Chern Band Model

**Problem:** `PC-90607` ([Problem proposal #4485](https://github.com/OpenRSI-Foundation/physics-commons/issues/4485), building on [earlier partial solution #5234](https://github.com/OpenRSI-Foundation/physics-commons/issues/5234)) — Conjecture 1 of Tyler Guo (`arXiv:2610.21462v2`, p. 33) and the companion "cone going up" Dirac-cone question of Tyler Guo and Maciej Zworski (`arXiv:2605.08481v2`, p. 6).

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou), https://github.com/QingyunQian)

**Claim:** Partial result (major extension in all three parameter directions: $25\times$ coupling expansion in $h^{-2}$ across all $`B \in [0, \pi)`$, $8{,}000\times$ sharper quantitative $h \ge 1$ bound, complete resolution of the $B=\pi$ Dirac-cone problem for all $h \ge 1/5$, and super-linear $`O(h^{2/3})`$ small-$`h`$ positivity breaking the linear $B \le h/2$ barrier by an unbounded factor $`\sim 4 h^{-1/3} \to \infty`$).

---

## Operator and Question

On $`\ell^2(\mathbb{Z}^2)`$, for $`h > 0`$, $`B \in [0, \pi]`$, and $`k = (k_1, k_2) \in [0, 1)^2`$:

$$
(H_B(k) u)_{m,n} = h^2\big[(m - k_1)^2 + (n - k_2)^2\big] u_{m,n} + \frac{1}{2}\big(e^{i B n} u_{m+1,n} + e^{-i B n} u_{m-1,n} + u_{m,n+1} + u_{m,n-1}\big).
$$

Does $`E_2(k; B, h) - E_1(k; B, h) > 0`$ hold for every $`h > 0`$, $`B \in [0, \pi)`$, and $`k \in [0, 1)^2`$?

---

## Summary of Main Results

| Regime | Prior State (`#5234` / Guo–Zworski) | This Submission | Method |
|---|---|---|---|
| $h \ge 4$, all $`B \in [0, \pi)`$, all $k$ | $`\ge \cos(B/2)/400000`$ | **$`\ge \frac{9}{100}\cos(B/2)`$** ($`36{,}000\times`$ sharper) | **Theorem 1** (pure analytic, exact rational) |
| $1 \le h \le 4$, all $`B \in [0, \pi)`$, all $k$ | $`\ge \cos(B/2)/400000`$ | **$`\ge \frac{1}{50}\cos(B/2)`$** ($`8{,}000\times`$ sharper) | **Theorem 2** (C++20 directed-rounding CAP) |
| $`1/5 \le h < 1`$, all $`B \in [0, \pi)`$, all $k$ | Open (except $B \le h/2$ or axes) | **$`\ge \frac{1}{18000}\cos(B/2)`$** ($`25\times`$ coupling range $`\gamma = h^{-2} \le 25`$) | **Theorem 2** (Cubic Weyl Cone + 4D Affine CAP) |
| $B = \pi$ Dirac cone ("cone going up") | Open for general $h$ (only small $h$ known) | **Completely resolved for all $`h \ge 1/5`$**: unique touching at $`(1/2, 1/2)`$, $`E_3 - E_1 \ge 0.188`$, $`v(h) \ge 3.72\times 10^{-3}`$, $`b(h) \ge 2.31\times 10^{-4}`$ | **Theorems 1 & 2** ($`\mathcal{T} = e^{i\pi(xy+y)}\mathcal{K}`$ + Grushin) |
| $`0 < h \le 1/5`$, small $B$, all $k$ | Linear wedge $B \le \frac{1}{2} h$ | **Super-linear $`O(h^{2/3})`$ wedge** up to $`B_{\max}(h) \sim 2 h^{2/3}`$; explicitly $`B \le \frac{6}{5} h^{2/3} \implies E_2 - E_1 \ge \frac{1}{40} h^{4/3}`$ ($`B \le \frac{9}{5} h^{2/3}`$ for $`h \le 1/100`$) | **Theorem 3** (pure analytic magnetic-covariant bilinear FEM) |
| Benchmark $`(h=\frac{3}{10}, B=\frac{\pi}{2}, k=(\frac12,\frac12))`$ | $`0.09765253 < E_2 - E_1 < 0.09765256`$ | **Rigorous 12-digit enclosure:** $`E_2 - E_1 \in [0.097652551222, 0.097652551223]`$ | C++20 directed-rounding enclosure |

### Remaining Open Regime
Only the deep semiclassical strong-flux corner $`0 < h < 1/5`$ with $`B_{\max}(h) < B < \pi`$ ($`B \gg h^{2/3}`$) remains open for a rigorous proof.

---

## Key Technical Innovations

1. **Exact Anti-Unitary Involution $`\mathcal{T} = e^{i\pi(xy+y)}\mathcal{K}`$ and Cubic-Remainder 3D Weyl-Cone Theorem:** On the centered symmetric-gauge lattice $`(\mathbb{Z}+\frac12)^2`$, $\mathcal{T}^2 = +I$, $`\mathcal{T} H_0 \mathcal{T}^{-1} = H_0`$, $\mathcal{T} Q \mathcal{T}^{-1} = -Q$, $`\mathcal{T}(X,Y)\mathcal{T}^{-1} = (X,Y)`$, and $`\mathcal{T} C_4 \mathcal{T}^{-1} = -i C_4`$. This forces every quadratic Schur-complement operator in $`(\kappa, \delta)`$ to be a pure scalar multiple of $`I_2`$, pushing the leading non-scalar cone error to cubic order $`O(|\kappa|^3 + \delta^3)`$ and expanding certified cone radii by over an order of magnitude.
2. **Exact 4D Affine Convexity in $`(p_0, p_1, p_2, \delta) = (h^2, h^2\kappa_1, h^2\kappa_2, \pi - B)`$:** After dropping the pure scalar $`h^2|\kappa|^2 I`$ and bounding the quadratic $`\delta`$-remainder on $`F_M`$ by $`\pm\frac{d_\delta^2}{8} R^2`$, certifying the reduced pencil at only the 16 box corners via banded interval $`LDL^*`$ (with zero-bloat congruence fallback $`\|I - Z B Z^*\|_\infty < 1`$ on deep near-cone boxes) certifies the entire 4D domain $`[1/5, 4] \times [0, \pi] \times [0, 1)^2`$ in ~26 seconds with 0 failed boxes.
3. **Exact Magnetic-Covariant Bilinear FEM Embedding $`\mathcal{I}_B : \ell^2(\mathbb{Z}^2) \hookrightarrow H^1(\mathbb{R}^2)`$:** Parallel-transported bilinear interpolation eliminates the cell center identically and reduces the lattice-to-continuum Fock–Darwin comparison to four $4 \times 4$ Hermitian circulant matrices simultaneously diagonalized by the 4-point DFT, proved rigorously on $`B \in [0, 3/5]`$ via exact rational Maclaurin series and a 5-line Poisson-summation proof of $`E_1 + 2 < \omega`$.

---

## Files & Reproduction

| File | Description |
|---|---|
| `proof.md` | Complete self-contained mathematical proof of Theorems 1, 2, and 3 |
| `certify_cap_affine.cpp` | Standalone C++20 directed-rounding (`FE_UPWARD`) CAP verifier (no external libraries beyond C++20 stdlib + OpenMP; zero `libm` trig trust) |
| `verify_all.py` | End-to-end verification suite checking exact rational arithmetic (Theorems 1 & 3), compiling and running the C++20 CAP (Theorem 2), and running independent eigenvalue/symmetry cross-checks |
| `verification_output.txt` | Captured clean stdout from a full execution of `verify_all.py` |
| `trace/log.md` | Chronological research, counterexample-search, derivation, and verification log |
| `SHA256SUMS` | SHA-256 manifest of all tracked files in this directory |

### How to Reproduce All Checks
Requires `python3` (with `numpy`) and `g++` (C++20 + OpenMP):
```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
```
To verify checksums:
```bash
sha256sum -c SHA256SUMS
```
