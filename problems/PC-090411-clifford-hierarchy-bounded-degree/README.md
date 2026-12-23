# PC-90411: Computational Intractability of Clifford-Hierarchy Level Determination for Bounded-Degree Permutation Gates ($`d \ge 3`$) and Structural Dichotomy at $d = 2$

Solution package for Physics Commons problem **PC-90411** (`OpenRSI-Foundation/physics-commons#3549`).

## Summary of Results

We resolve **PC-90411 negatively for every fixed integer degree bound $`d \ge 3`$** and establish a sharp algebraic and complexity phase transition separating $d = 2$ from $d \ge 3$:

| Theorem | Scope | Exact Result |
| :--- | :--- | :--- |
| **Theorem 1** | Fixed $d \ge 3$ (even strictly triangular controlled-linear $`\pi \in \mathcal{W}_n`$, $`U_\pi = S R \in \mathcal{C}_\infty(n)`$) | Deterministic $`O(m + K)`$-qubit reduction from 3-SAT producing degree-$`3`$ ANFs $`(\pi_\Phi, \pi_\Phi^{-1})`$ with $`\ell_n(U_{\pi_\Phi}) \le r + 2`$ (UNSAT) vs $`\ell_n(U_{\pi_\Phi}) = r + 3`$ (SAT), where $`r = 6 + \lceil \log_2(4K) \rceil`$. Deciding $`\ell_n \ge t`$ is **$`\mathsf{NP}`$-hard**, $`\ell_n \le t`$ is **$`\mathsf{coNP}`$-hard**, computing $`\ell_n`$ is **$`\mathsf{NP}`$-hard and $`\mathsf{coNP}`$-hard**, and under ETH requires **$`2^{\Omega(n)}`$ time**. |
| **Theorem 2** | All $n \ge 1$, fixed $d \ge 2$ | Exact permutation reduction $`U_\pi \in \mathcal{C}_\infty(n) \iff \pi \in \mathcal{S}_\infty(n)`$; Sylow-Triangularization $`G_1(\pi) = \langle T, \pi T \pi^{-1} \rangle`$ is a $`2`$-group $`\iff \exists A, C \in \mathrm{GL}(n, 2)`$ with $`A \circ \pi \circ C \in \mathcal{W}_n`$ (sufficient for $`\mathcal{C}_\infty(n)`$, necessary for $`\mathcal{C}_3(n)`$); decidable in deterministic **$`O(n^{d+3})`$** time via Confluent Greedy Flag-Extraction. |
| **Theorem 3** | General $`(2, 2)`$-permutations ($`d = 2`$) | Exact closed-form criterion $`U_\pi \in \mathcal{C}_k(n) \iff \forall a, b_1, \dots, b_{k-2},\; M_{k-2}(a; b_1, \dots, b_{k-3}) N_{b_{k-2}} = 0`$ (no invertibility assumption on the linear part of $`\pi`$); yields a deterministic **$`O(n^7)`$** algorithm for $`\mathcal{C}_4(n)`$ (and $`O(n^{2^{k-3}+k+1})`$ for every fixed $`k \ge 3`$). |
| **Theorem 4** | Controlled-affine $d = 2$ vs general $d = 2$ | **(a)** Every controlled-affine $`(2, 2)`$-permutation (even with non-commuting $`A_i, A_j`$) admits an exact deterministic **$`O(n^4 \log n)`$** algorithm for both $`U_\pi \in \mathcal{C}_\infty(n)`$ and $`\ell_n(U_\pi)`$ via central-operator Frobenius collapse (sharp phase transition against Theorem 1 at $`d = 3`$). **(b)** The generating-function $`(2, 2)`$-family $`\pi_{\mathrm{GF}}^{(L)} \in \mathcal{W}_{3L+1}`$ breaks multilinear collapse at $L = 4$ ($`n = 13`$): all single-basis $`B_{e_i} N_{e_p} B_{e_i} N_{e_q} = 0`$ yet $`\ell_{13} = 5`$ via a nonzero quadratic cross-term. |

## Files

- [`proof.md`](proof.md) — Complete, self-contained mathematical proofs of Theorems 1–4 and Lemmas 1–4.
- [`verify_all.py`](verify_all.py) — Standalone, zero-dependency Python 3 verification suite covering all theorems, lemmas, explicit SAT/UNSAT reductions (up to $n = 1610$ qubits), exact unitary-oracle cross-checks, and $d = 2$ algorithms and counterexamples.
- [`verification_output.txt`](verification_output.txt) — Exact output of `python3 -W error -B verify_all.py` (`ALL CHECKS PASSED` in $`9.54\text{ s}`$).
- [`log.md`](log.md) — Concise research and verification log.

## Reproduction

Requires Python 3.10+ (pure standard library, zero external packages):

```bash
python3 -W error -B verify_all.py
```

Expected final line: `ALL CHECKS PASSED`.
