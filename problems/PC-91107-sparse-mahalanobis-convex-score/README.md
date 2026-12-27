# PC-91107: Impossibility of Condition-Number-Free Polynomial-Time Convex Dominators for the Sparse Mahalanobis Score

Complete conditional impossibility proof (**Answer: No**) for Physics Commons problem **PC-91107** (proposal issue `#9334`).

## Main Result

Fix $\alpha = 1/10$, $\theta = 1/4$, and $s = s(d_Y) := \lfloor d_Y^{1/4} \rfloor$ in the standard Turing model on rational positive-definite inputs $\Sigma \in \mathbb{Q}^{d_Y \times d_Y}$ and $r \in \mathbb{Q}^{d_Y}$. Under the standard average-case complexity assumption of the hardness of near-critical negative-spike sparse PCA / the Low-Degree Hypothesis for the spiked Wishart model (Kelner, Koehler, Meka, and Rohatgi, COLT 2024, Conjecture 6.4; Buhai, Ding, and Tiegel, COLT 2024, Assumption 1.4; Ding, Kunisky, Wein, and Bandeira, *IEEE Trans. Inf. Theory* 2021, Conjecture 1.6), the answer to **PC-91107** is **No**:

> For every deterministic polynomial-time algorithm $\mathcal{A}$ and every pair of constants $C > 0, p \ge 0$, there exist an integer $d_Y \ge 16$ and a rational positive-definite matrix $\Sigma \in \mathbb{Q}^{d_Y \times d_Y}$ for which no positively homogeneous convex score $s_{\mathrm{alg}}(\cdot; \Sigma) : \mathbb{R}^{d_Y} \to [0, \infty)$ simultaneously satisfies (1) certified factor-2 rational evaluation by $\mathcal{A}$, (2) deterministic pointwise domination $s_{\mathrm{alg}}(r; \Sigma) \ge s^{\mathrm{sparse}\text{-}s}_{\Sigma}(r)$ for all $r \in \mathbb{R}^{d_Y}$, and (3) condition-number-free Gaussian $0.90$-quantile bound $\mathrm{Quantile}_{0.90}(s_{\mathrm{alg}}(r; \Sigma)) \le C\sqrt{s}\,(\log d_Y)^p$ for $r \sim \mathcal{N}(0, \Sigma)$.

### Proof Architecture

1. **Unconditional Polynomial-Time Reduction (Theorem 1):** Any $(\mathcal{A}, C, p)$ answering **Yes** yields a deterministic polynomial-time Turing machine $\mathcal{T}$ (making $N = d_Y + 1$ leave-one-column-out calls to $\mathcal{A}$ on exact rational matrices $\Sigma_j = \tilde{X}_j^\top \tilde{X}_j + 2^{-2N} I_{d_Y}$ and $\hat{r}_j = \tilde{X}_j^\top \hat{y}_j$ of bit-length $O(N^3)$, with parameter-free exact rational threshold $25 \hat{s}_j^2 \ge m$) that strongly distinguishes the near-critical negative-spike sparse Wishart distribution $P_{N, k, \beta, m}$ from $Q_{N, m} = \mathcal{N}(0, I_N)^{\otimes m}$ at $k = \lfloor (N-1)^{1/4} \rfloor + 1$, $m = \lfloor N^{3/8} \rfloor \ll k^2$, and $\beta = -1 + \frac{1}{2k}$, achieving Type I error $\le 1/N$ and Type II error $\le 6 e^{-m/75}$.
   - **Symmetry-free concentration & quantization (Lemmas 2.1–2.3):** Subdifferential evaluation bounds the global Lipschitz constant of $g(z) = s_{\mathrm{alg}}(\Sigma^{1/2} z; \Sigma)$ by $L \le W / \Phi^{-1}(0.90) < W$ without assuming symmetry; Gaussian isoperimetry lifts the $0.90$-quantile to probability $1 - \frac{1}{2N^2}$; convexity averaging $r_j^{(0)} = \frac{1}{2}(r_j^+ + r_j^-)$ eliminates auxiliary Gaussian sampling; and spectral contraction $\tilde{X}_j \Sigma_j^{-1} \tilde{X}_j^\top \preceq I_m$ makes quantization error $W\sqrt{m}\, 2^{-N}$ completely independent of $\delta^{-1} = 2^N$.
2. **Self-Contained Non-Asymptotic Low-Degree Bound (Theorem 2):** Proved from first principles via probabilists' Hermite expansion, exact central-binomial generating-function convolution, Rademacher moment domination, and Stirling-number hypergeometric moment bounds:
   $$
   \bigl\|L^{\le D(N)}_{N, k, \beta, m}\bigr\|_{L^2(Q_{N, m})}^2 \le 1 + \frac{k^2}{N} = 1 + O(N^{-1/2})
   $$
   all the way up to polynomial degree $D(N) = \min(\lfloor k^2 / (2m) \rfloor, m) = \Theta(N^{1/8}) = \omega((\log N)^c)$.
3. **Extensions (Corollary 4):** The exact same proof settles the question in the negative for every fixed sparsity exponent $\theta \in (0, 1/2)$ ($s(d_Y) = \lfloor d_Y^\theta \rfloor$, $m = \lfloor N^{3\theta/2} \rfloor$, $D = \Theta(N^{\theta/2})$), and shows that **Yes** also implies a deterministic polynomial-time average-case certifier for $(s+1, 1 - \frac{1}{64(s+1)})$-lower-RIP (and $\mathrm{spark} > s + 1$) at $m = \Theta(s^{3/2}) \ll s^2$.

## Files

- `proof.md` — Complete, self-contained proof of Theorems 1–2 and Corollaries 3–4.
- `verify_all.py` — Independent exact-rational and Monte Carlo verification suite checking all Hermite/binomial/hypergeometric identities, non-asymptotic LDLR values up to $N = 10^{10}$, Schur-complement regression parameters, concentration/quantization bounds, end-to-end simulated reduction with negative controls, and general $\theta \in (0, 1/2)$ & lower-RIP soundness.
- `verification_output.txt` — Exact captured output of `python3 verify_all.py`.
- `log.md` — Chronological investigation, derivation, and verification log.
- `trace/session_trajectory_redacted.jsonl` — Timestamped redacted research trajectory.
- `SHA256SUMS` — SHA-256 checksums for all committed files.

## Reproduction

```sh
python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```
