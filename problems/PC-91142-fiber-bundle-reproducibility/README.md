# PC-91142 · Joint survival law for all c > 0 via a tilted comparison bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** Yes. For every fixed c > 0, lim_{m -> infinity} Pr(both rings survive) = exp(-2 + exp(-c)). We prove the quantitative bound theta_m = O(1 / log m) -> 0 on the two-forced-site alternative-trigger fraction, which by Section 21 of the proposer's note establishes the limiting joint survival law for all fixed c > 0.

Full problem. The new uniform comparison for (27) uses a tilted barrier, exact cancellation on constants and a separate endpoint estimate. The exterior recurrence and the sum beyond the cutoff are also treated directly.

The review identified the varying-degree error near the diagonal. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10654#issuecomment-8135043242).

[Proof](proof.md) · [Research log](log.md) · [Evidence](trace/)

**Problem ID:** PC-91142 (Physics Commons proposal issue `#10119`)
**Result:** **YES** — for every fixed $c > 0$,
$$\lim_{m \to \infty} \Pr(\text{both rings survive}) = \exp(-2 + e^{-c}).$$
**Claim:** Full solution (complete rigorous proof).
**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou), https://github.com/QingyunQian)

## Summary of Proof

The proposer's note (`proof.md` in `DelicateNorman/fracture-twins`, commit `946125712fa194b039d9edd9e20a8135bc14cf21`, §§5–21) establishes the single-ring normalization, the reduction to independent anchored intervals of length $L = \lceil m \sqrt{\log m}\rceil$, the spectral-sample representation $R_m(c) = \mathbb{E}[e^{-c X_m}] + o(1)$ with $\mathbb{E}[X_m] \to 1$ and $\mathbb{E}[X_m^2] = 1 + 2\theta_m + o(1)$, and proves (§21) that the proposed joint survival law holds for every fixed $c > 0$ if and only if the two-forced-site alternative-trigger fraction $\theta_m \to 0$.

We prove the quantitative bound
$$\theta_m = O\!\left(\frac{1}{\log m}\right) \longrightarrow 0 \qquad (m \to \infty),$$
completely settling PC-91142 in the affirmative. The proof has five self-contained steps:

1. **Structural decomposition & Wall-Jump Lemma (§2):** For any ordered pair $1 \le i < j \le L$ in the alternative-trigger event $E_{i,j} = \{f(1_i, 1_j)=1,\; a < A < m,\; b < B < m\}$, the terminal survivor sets $S_j$ (holding $j$, deleting $i$) and $S_i$ (holding $i$, deleting $j$) contain only gaps of length $\le g = m - 3$ and isolate overlapping failing intervals $I_L = (u_1, j)$ and $I_R = (i, v_1)$ of lengths $\ell = \alpha + d + 1 \le g$ and $r = d + \beta + 1 \le g$ whose union $I = (u_1, v_1)$ has length $M = \alpha + d + \beta + 2$. Stability of $(S_j \cap [1, u_1]) \cup (S_i \cap [v_1, L])$ forces at least one boundary survivor ($u_1$ or $v_1$) to fail strictly upon merging $I_L$ and $I_R$, restricting its rank to a narrow interval of width $\beta + 1$ (or $\alpha + 1$) independently of the exterior configuration.
2. **Exact short-range generating-function identities (§3):** Extending the two-dimensional transfer algebra of §6 of the proposer's note via the holding operator identity $(1-x)S(x)T_x(G) = 1 + \frac{x}{m}(D_x S(x) - G S(x))$, we derive exact $m$-independent recurrences for one-sided pre-broken failure counts $f_k(\beta)$, two-sided single-site pre-broken counts $P_1(A, B)$, and position-summed block counts $g_M(n) = \sum_{a+b=n} P_M(a, b)$.
3. **Lemma A — One-sided growth decay (§4):** Strong induction on the exact recurrence for $f_k(\beta)$ (retaining the $j=0$ cancellation term) proves $f_k(\beta) \le C_1\!\left(\frac{(k+\beta+1)!}{(k+1)!} + s_\beta\right)$ uniformly for all $k \ge 1, \beta \ge 0$, demonstrating exponential suppression $e^{-2(\sqrt{k+\beta}-\sqrt{k})}$ relative to two-sided failure $s_{k+\beta}/s_k$.
4. **Lemma B — 2D positive super-solution bound for $P_1(A, B)$ (§5):** Factoring the exact 2D recurrence via the strictly positive operator $\mathcal{M}_A \mathcal{M}_B$ yields a positive Volterra-type induction using the tilted barrier $F=(1-N^{-1/4}/2)\Psi$ with $\Psi(A, B) = \frac{1}{N} + 10\frac{((A+1)(B+1))^2}{N^4}$ ($N = A + B + 1$), proving $P_1(A, B) \le C_2 \Psi(A, B) s_N$ for all $A, B \ge 0$.
5. **Lemma C — Exterior growth bound & triple summation (§§6–7):** A Riccati contraction analysis on the exact $g_M(n)$ recurrence proves $g_M(n) \le C_3 \sqrt{M}\, s_{M+n}/s_M$ and $g_M(g-M) - (g+1)g_M(g-1-M) \le C_3 \sqrt{M/g}\, s_g/s_M$. Combined with a leftmost-interval telescoping argument, this yields $q_L^{\mathrm{loc}}(M+1) \le C_4 \sqrt{(M+1)/m}\, w_g / w_{M+1}$ for $M + 1 \le g$. Substituting Lemmas A–C into the Wall-Jump bound and estimating $M\ge g$ separately via the product of the actual truncated factors gives $\sum_{i<j} m^{-2}\Pr(E_{i,j}) = O(p_L \log m)$, hence $\theta_m = O(1/\log m) \to 0$.

## Contents

- `README.md` — This overview and reproduction guide.
- `proof.md` — Complete, self-contained mathematical proof of $\theta_m = O(1/\log m) \to 0$ and the affirmative resolution of PC-91142.
- `verify_all.py` — Independent standard-library Python verification suite checking all exact generating-function recurrences against brute-force enumeration, exact cutoff DP for $q_L^{\mathrm{pre}}(M)$, induction closure for Lemmas A–C, and asymptotic convergence of the Wall-Jump bound.
- `verification_output.txt` — Recorded output of `python3 verify_all.py`.
- `log.md` — Chronological development and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted session trajectory with timestamps.
- `SHA256SUMS` — SHA-256 checksums for all tracked files in this directory.

## How to Reproduce

```sh
python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```
