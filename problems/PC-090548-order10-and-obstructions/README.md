# Exact Exclusion Through Order Ten, General Factorization Theorems, and Structural Obstructions for PC-90548

For [PC-90548](https://github.com/OpenRSI-Foundation/physics-commons/issues/3859) (following the upheld scope clarification in [#5145](https://github.com/OpenRSI-Foundation/physics-commons/issues/5145) and building on the order-9 exclusion in [#4714](https://github.com/OpenRSI-Foundation/physics-commons/issues/4714)), we establish:

1. **Exhaustive exact integer exclusion through order $`n = 10`$:** No connected simple undirected unweighted graph of order $`3 \le n \le 10`$ with simple adjacency spectrum has $`\operatorname{rank}_+(M) = n`$. This raises the minimum order of any possible witness from $`n \ge 10`$ to **$`n \ge 11`$**, certifying **11,989,762** connected unlabeled graphs (**10,217,702** with simple spectrum — a **47-fold** increase over [#4714](https://github.com/OpenRSI-Foundation/physics-commons/issues/4714)'s 217,398 simple-spectrum instances) with **0 unresolved cases** and zero floating-point acceptance tolerances.
2. **Theorem 1 (Bipartite, paired-eigenvector, and symmetry exclusion, all $`n \ge 3`$):** Every simple-spectrum bipartite graph (including every simple-spectrum tree) satisfies $`\operatorname{rank}_+(M) \le \operatorname{cp-rank}(M) \le \lceil n/2 \rceil \le n - 1`$; every simple-spectrum graph with a nontrivial automorphism or cospectral vertex pair has duplicate rows in $`M`$ and hence $`\operatorname{rank}_+(M) \le n - 1`$.
3. **Theorem 2 (Explicit inscribed-cone CP-rank bounds, all $`n \ge 3`$):** Any $`n \times n`$ doubly stochastic symmetric PSD matrix of rank $`\le n - 1`$ satisfying $`\max_i M_{ii} \le \frac{n-1}{n(n-2)}`$ (or second-largest eigenvalue $`\mu_{n-2}(M) \le \frac{1}{(n-1)(n-2)}`$) satisfies $`\operatorname{rank}_+(M) \le \operatorname{cp-rank}(M) \le n - 1`$ via an explicit closed-form orthogonal factorization $`R = S Q_0 \ge 0`$; a weighted generalization replaces $`\mathbf{1}`$ by any $`y`$ with $`M y \ge 0`$ and $`(n-1)(My)_i^2 \ge (n-2)(y^T M y) M_{ii}`$.
4. **Theorem 3 (General bipartite spanning-tree transport criterion, all $`n \ge 3`$):** Generalizes the two-center (double-star) condition of [#4714](https://github.com/OpenRSI-Foundation/physics-commons/issues/4714) from the $`|P||N|`$ diameter-$`\le 3`$ double stars to **all** $`|P|^{|N|-1}|N|^{|P|-1}`$ spanning trees $`\mathcal{T}`$ of $`K_{P, N}`$ (corresponding bijectively to the full-dimensional vertex simplices of $`\Delta_{|P|-1} \times \Delta_{|N|-1}`$). Already at $`n = 6`$ and $`n = 7`$, Theorem 3 more than doubles structural certification over double-star (4 vs 2 at $`n = 6`$; 57 vs 25 at $`n = 7`$).
5. **Theorem 4 (Sharp structural obstructions characterizing the proof boundary):**
   - **Proposition 4a:** An explicit exact $`4 \times 4`$ orthogonal matrix $`V_4 \in O(4)`$ (with $`u = 1 + \sqrt{2}`$) and an explicit **simple-spectrum integer** $`4 \times 4`$ zero-diagonal symmetric matrix $`A_{\mathrm{int}}`$ both satisfy **$`\operatorname{rank}_+(B) = 4 = n`$** while **$`\operatorname{cp-rank}(M) = \operatorname{rank}_+(M) = 3 = n - 1`$**, proving that any general negative resolution of PC-90548 cannot proceed via $`\operatorname{rank}_+(M) \le \operatorname{rank}_+(B)`$ alone and must exploit the Gram squaring $`M = B B^T`$.
   - **Proposition 4b:** An explicit exact $`8 \times 8`$ orthogonal matrix $`V_8 \in O(8)`$ yields a rank-5 orthostochastic matrix $`B_8 = V_8^{\circ 2}`$ whose Gram matrix $`M_8 = B_8 B_8^T`$ satisfies **$`\operatorname{cp-rank}(M_8) = 8 = n`$** (proved via Cauchy-Schwarz equality and a quadratic-moment parity argument on $`\{-1, +1\}^4`$) while **$`\operatorname{rank}_+(M_8) = 6 < 8`$** (certified by an explicit exact integer $`8 \times 6`$ by $`6 \times 8`$ factorization), proving that a general $`\operatorname{cp-rank}(M) \le n - 1`$ bound cannot hold from orthostochasticity and rank deficiency alone without spectral simplicity / strict positivity.

The unrestricted existence question for unweighted simple-spectrum connected graphs of order $`n \ge 11`$ remains open (supporting non-exhaustive exploration across 418,444 sampled non-bipartite simple-spectrum graphs on $`11 \le n \le 18`$ and continuous adversarial search on $`4 \le n \le 12`$ found zero counterexamples).

## Summary of Exhaustive Exact Integer Verification ($`3 \le n \le 10`$)

All counts match OEIS A000088 (unlabeled simple graphs) and OEIS A001349 (connected unlabeled simple graphs) identically, and match [#4714](https://github.com/OpenRSI-Foundation/physics-commons/issues/4714) on orders $`3 \le n \le 9`$:

| Order $`n`$ | Unlabeled (A000088) | Connected (A001349) | Repeated spectrum | Simple spectrum | Bipartite (Thm 1) | Equal $`D`$-cols (Thm 1) | Double-star | Exact rational basis | Unresolved |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 4 | 2 | 1 | 1 | 1 | 0 | 0 | 0 | 0 |
| 4 | 11 | 6 | 3 | 3 | 1 | 2 | 0 | 0 | 0 |
| 5 | 34 | 21 | 10 | 11 | 3 | 8 | 0 | 0 | 0 |
| 6 | 156 | 112 | 58 | 54 | 4 | 42 | 2 | 6 | 0 |
| 7 | 1,044 | 853 | 314 | 539 | 20 | 378 | 24 | 117 | 0 |
| 8 | 12,346 | 11,117 | 3,798 | 7,319 | 27 | 4,048 | 254 | 2,990 | 0 |
| 9 | 274,668 | 261,080 | 51,609 | 209,471 | 293 | 83,755 | 3,200 | 122,223 | 0 |
| **10** | **12,005,168** | **11,716,571** | **1,716,267** | **10,000,304** | **529** | **2,613,605** | **64,763** | **7,321,407** | **0** |
| **Total (3..10)** | **12,293,431** | **11,989,762** | **1,772,060** | **10,217,702** | **878** | **2,701,858** | **68,243** | **7,446,743** | **0** |

## Repository Contents

- [`proof.md`](proof.md): Complete mathematical proofs of Lemma 1.1, Theorems 1-3, Propositions 4a-4b, and the exact certification pipeline.
- [`audit_exact.cpp`](audit_exact.cpp): Self-contained C++17 exhaustive graph generator, individualization-refinement canonicalizer, arbitrary-precision signed `BigInt` fraction-free Bareiss solver, and zero-tolerance integer verifier (zero external libraries beyond standard C++17 + OpenMP).
- [`verify_independent.py`](verify_independent.py): Pure-Python (`fractions.Fraction`, `sympy`, `networkx`, `numpy`) independent verifier checking all theorems, symbolic obstructions, Theorem 3 vs double-star on $`n = 6, 7`$, all 300 stratified $`n = 10`$ graphs in `sample_n10.txt`, and exact OEIS / `#4714` count consistency in `counts_n3_to_n10.txt`.
- [`counts_n3_to_n10.txt`](counts_n3_to_n10.txt): Verbatim output of `./audit_exact 10 <threads> sample_n10.txt`.
- [`sample_n10.txt`](sample_n10.txt): Stratified cross-check sample of 300 connected graphs on $`n = 10`$ vertices (50 per category `repeated`, `bipartite`, `equal`, `star`, `rational`, plus 50 low-rank $`\operatorname{rank}(M) \le 8`$ rational-basis instances with their exact integer certificate matrices $`T`$).
- [`verification_output.txt`](verification_output.txt): Full combined verification transcript of `audit_exact` ($`n = 3..10`$) and `verify_independent.py`.
- [`trace/log.md`](trace/log.md): Concise chronological summary of derivation, exploration, and verification milestones.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums for all tracked files in this directory.

## Reproduction

1. **Compile and run the exhaustive exact integer audit ($`3 \le n \le 10`$):**
   ```bash
   g++ -O3 -march=native -fopenmp audit_exact.cpp -o audit_exact
   ./audit_exact 10 60 sample_n10.txt > counts_n3_to_n10.txt
   ```
   *(Do not define `NDEBUG`, so all exact integer `assert` checks remain active. On 60 CPU cores the complete exhaustive audit through $`n = 10`$ takes ~3.8 minutes.)*
2. **Run the independent pure-Python verifier (assertions enabled):**
   ```bash
   OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_independent.py
   ```
3. **Check file integrity:**
   ```bash
   sha256sum -c SHA256SUMS
   ```

## Sources

- A. Berman and N. Shaked-Monderer, *Completely Positive Matrices*, World Scientific (2003), https://doi.org/10.1142/5273.
- C. Godsil, *Average mixing of continuous quantum walks*, J. Combin. Theory Ser. A **120**(7), 1649-1662 (2013), https://arxiv.org/abs/1103.2578.
- G. Coutinho, C. Godsil, K. Guo, and H. Zhan, *A new perspective on the average mixing matrix*, Electron. J. Combin. **25**(4), P4.14 (2018), https://arxiv.org/abs/1709.03591.
- G. Coutinho and K. Guo, *Selected Open Problems in Continuous-Time Quantum Walks* (2024), https://arxiv.org/abs/2404.02236 (Section 4.1, Open Problems 4.2 and 4.5).
- OEIS Foundation Inc., Sequences [A000088](https://oeis.org/A000088) (unlabeled graphs) and [A001349](https://oeis.org/A001349) (connected unlabeled graphs).
- Physics Commons proposal [#3859](https://github.com/OpenRSI-Foundation/physics-commons/issues/3859), scope clarification [#5145](https://github.com/OpenRSI-Foundation/physics-commons/issues/5145), and prior order-9 exclusion [#4714](https://github.com/OpenRSI-Foundation/physics-commons/issues/4714).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver
Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms.
