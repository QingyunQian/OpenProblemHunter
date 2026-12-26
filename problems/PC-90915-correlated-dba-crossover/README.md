# PC-90915: Asymptotically Sharp Crossover Boundaries and Exclusion of Flickering Resonance in a Correlated Quantum-Bath DBA Chain

Complete solution to Physics Commons problem **PC-90915** (issue [#7892](https://github.com/OpenRSI-Foundation/physics-commons/issues/7892)), extending and completing the partial slow-bath bound of issue [#9116](https://github.com/OpenRSI-Foundation/physics-commons/issues/9116).

## Main Results

1. **Exact limiting log-rate exponent (Part 1):** Throughout $\tilde{\delta} > 0$, $\tilde{g} \le 0$, $\tilde{\beta} > 0$, $\rho \in [0, 1)$, $\alpha > 0$, and $N \ge 4$,
   $$\Phi(\tilde{\delta}, \tilde{g}, \tilde{\beta}, \rho, \alpha; N) = \Phi_{\mathrm{cand}}(\tilde{\delta}, \tilde{g}, \tilde{\beta}, \rho, \alpha; N).$$
   No missing normal-region Drude, hybrid classical–Lorentzian, bridge-dressed, or non-Markovian hot-bridge channel lowers $\Phi$ below $\Phi_{\mathrm{cand}}$. In particular, the global slow-bath collapse $\Phi \equiv 2N - 1$ ($\mathrm{L\text{-}SE}$) holds sharply for all $\alpha \ge 2N - 1$ (sharpening the $\alpha \ge 4N - 2$ bound of issue #9116).

2. **Global exclusion of flickering resonance (Part 2):** Using the exact tridiagonal inverse of $R_{jk} = \rho^{|j-k|}$, we obtain the exact closed-form simultaneous $N$-site activation exponent $I_{\mathrm{FR}}^{(1)}$ (recovering $99/8 = 12.375$ at $(3,0,3,0,1)$), prove $I_{\mathrm{FR}}^{(1)} \ge \max_{1 \le j < k \le N}[\tilde{\beta}\tilde{E}_j + a_{j\to k}]$ (with exact sharpness at $N=4, \tilde{g}=0, \tilde{\delta}=\frac{1}{2}\tilde{\beta}(1-\rho^2)$), and prove via the exact Lindblad drain cap $\Gamma_{\mathrm{A}} = V/\hbar$ and $(N-1)$-dimensional Newtonian capacity that no coherent multi-site resonance mechanism (for any detuning window $\epsilon = \sigma_E \theta^\gamma$, $\gamma \ge 0$, or partial $K$-site resonance) can match or beat $\min(\Phi_{\mathrm{SH}}, \Phi_{\mathrm{L\text{-}SE}})$ for any $N \ge 4$ and $\alpha > 0$.

3. **Complete 9-class / 36-pair crossover classification (Part 3):**
   - Exact $O(N^2)$ reduction of all $2^{N-2}$ ordered partitions to Direct + Topologies I–III.
   - Exact necessary and sufficient $\alpha$-existence intervals for all 9 classes, uncovering two sharp $\rho$-dependent splits: $\mathrm{L\text{-}SH}$ is strictly open iff $1 < \alpha < 4$ ($\rho = 0$) vs $1 < \alpha < 5$ ($\rho > 0$), and $\mathrm{MRH}$ is strictly open iff $0 < \alpha < N$ ($\rho = 0$) vs $0 < \alpha < 2N - 3$ ($\rho > 0$). All three Drude classes $\{\mathrm{D\text{-}SE}, \mathrm{D\text{-}MRH}, \mathrm{D\text{-}SH}\}$ are strictly open iff $0 < \alpha < 1$.
   - Complete partition of all $\binom{9}{2} = 36$ regime pairs into **21 active fixed-$(\rho,\alpha)$ codimension-1 boundaries**, **3 additional 5D boundaries exclusively on $\alpha = 1$** ($(\mathrm{D\text{-}SE}, \mathrm{L\text{-}SE})$, $(\mathrm{D\text{-}MRH}, \mathrm{L\text{-}MRH})$, and $(\mathrm{D\text{-}SH}, \mathrm{L\text{-}SH})$), and **12 rigorously excluded pairs**.

## Repository Contents

- [`proof.md`](proof.md) — Complete mathematical proof of Parts 1, 2, and 3, plus verified literature references.
- [`verify_all.py`](verify_all.py) — Self-contained Python/NumPy/SciPy verification suite (~20–35s on CPU) covering exact quantum detailed balance, Drude–Lorentz lineshape quadrature, converged Padé HEOM ($N=2$ and $N=4$), FR closed form & exclusion bounds, $O(N^2)$ reduction vs brute force, and interior/boundary witnesses for all 9 classes and 24 active boundaries.
- [`verification_output.txt`](verification_output.txt) — Full recorded output of `verify_all.py`.
- [`log.md`](log.md) — Chronological research and verification log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl) — Redacted AI research trajectory (`pc-trace/1`).
- [`SHA256SUMS`](SHA256SUMS) — SHA-256 checksums for all files.

## Reproduction

```bash
python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```
