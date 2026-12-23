# PC-003384: Daughter Regge Trajectories and Fixed-Spin Infinitude in Fully Crossing-Symmetric Higher-Spin Amplitudes

- **Problem**: OpenRSI Physics Commons `PC-3384` (*Daughter Regge trajectories in fully crossing-symmetric higher-spin amplitudes*)
- **Verdict**: **Resolution of both Part A and Part B in all $d \ge 3$ using only spacelike polynomial Regge boundedness at fixed $`u < 0`$** (with two literature audits of `arXiv:2412.17902` and `arXiv:2512.17828`, and a transparent characterization of the non-regular interleaved $`N(j)=2`$ / slow-$`j_{\min}`$ edge case).
- **Contributor**: Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) ([https://github.com/QingyunQian](https://github.com/QingyunQian))

## Summary of Main Results

1. **Exact $`stu`$-Crossing Kernel Sign Theorem & Literature Audits (Lemmas 0–1, Theorems 2–3)**:
   - Proves the unproved conjecture at line 1640 / Eq. `(3.24)` of Berman–Geiser (`arXiv:2412.17902`) in 3 lines ($`D_{j; N, k}^{(d)} = (-1)^N \binom{N}{k} f_{j; N, k}^{(d)} = 0`$ for even $`j \le N`$) and establishes strict sign definiteness $`(-1)^{k+1} D_{j; N, k}^{(d)} > 0`$ for all even $`j > N`$ in all $d \ge 3$ via Gegenbauer's positive connection formula and Rodrigues integration by parts.
   - Identifies and fixes a genuine bug in `2412.17902` Eq. `(3.32)` ($`\lim m^{2k+d-4}\Delta b = 0`$ fails on Virasoro–Shapiro: converges to $-1/2$ at even $k = 4$ and diverges as $`(4/3)^q`$ at odd $`k = 5`$), furnishing a gap-free proof of $`stu`$-SSC.
   - Proves exact convergence radius $`R_{\mathrm{conv}}(G_k) = \mu_k^2`$ with simple-pole bounds, automatic spacelike-to-timelike Regge continuation, **Linear Sequential Mass Concavity** ($`\mu_k`$ itself is concave in even $k \ge \hat{\jmath}$, strictly stronger than $`\log \mu_k^2`$ concavity), and universal $`\limsup J_p / (m_p \log m_p) = +\infty`$, $`\lim \mu_k / k = 0`$ (closing a gap in `2512.17828` Eq. `(3.16)` at $`m_n \sim n / \log n`$).
2. **Part A — Daughter Regge Trajectories (Theorems A1–A2)**:
   - Proves $`\mathcal{A}(\mathcal{S}) := \mathrm{Accum}\{j / (m_p \log m_p) : (p, j) \in \mathcal{S}\} \cap (0, \infty)`$ is infinite and unbounded.
   - Unconditionally excludes in all $d \ge 3$: (i) single Regge trajectory ($`N(j) \le 1`$, zero regularity assumptions); (ii) any finite $K$ parallel / bounded-mass-ratio trajectories ($`m_p \le C \mu_j`$); (iii) any finite $K$ regular trajectories; and (iv) decoupling below any super-logarithmic sister trajectory ($`j_{\min}(m^2)/(m\log m) \to \infty`$, analytically proving the numerical finding of `2512.17828` Sec. 4.2.2).
   - Transparently delineates the boundary of fixed-$`u`$ convergence-radius methods via an explicit interleaved $`N(j) = 2`$ positive spectral toy model.
3. **Part B — Fixed-Spin Resonance Infinitude (Theorems B1–B3)**:
   - **NO under the stated assumptions alone**: Explicit Spin-0 excision (`Theorem B1`) on 4-dilaton Virasoro–Shapiro $`A_{\mathrm{VS}}`$ in all $3 \le d \le 10$ preserves **every** axiom including the exact Froissart–Martin bound $\alpha = 2$ while setting $`\tilde{g}_{n,0}^2 = 0`$ for all $n \ge 1$. Universal Weierstrass excision (`Theorem B2`) removes **any** finite set of even spins $`F \subset 2\mathbb{Z}_{\ge 0}`$ from any valid base amplitude in $d \ge 3$.
   - **Sharp additional assumptions (`Theorem B3`)**: Adding **Forward-Peak Dominance** along a subsequence $`m_{n_k} \to \infty`$ (implied by spacelike Regge softening or non-negative forward-concentrated residues) forces $`g_{n_k, j}^2 > 0`$ for all large $k$ and every even $j \ge 0$, with universal degeneracy equipartition $`g_{n_k, j}^2 / g_{n_k, 0}^2 \to n_j^{(d)} / n_0^{(d)}`$.

## Files & Reproducibility

- [`proof.md`](proof.md) — Complete mathematical proofs (Lemmas 0–1, Theorems 2–3, A1–A2, B1–B3, and literature audits)
- [`verify_all.py`](verify_all.py) — Standalone 7-suite verification script (Python 3 with `numpy`, `scipy`, `mpmath`)
- [`verification_output.txt`](verification_output.txt) — Verbatim output (`7/7 VERIFICATION SUITES PASSED (0 FAILURES)`)
- [`log.md`](log.md) — Chronological research and verification log
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl) — Redacted AI session trajectory

To reproduce locally:

```bash
python3 verify_all.py
```

## Sources

- Justin Berman, Nicholas Geiser, *Analytic bootstrap bounds on masses and spins in gravitational and non-gravitational scalar theories*, arXiv:2412.17902 (https://arxiv.org/abs/2412.17902)
- Christopher Eckner, Felipe Figueroa, Simon Metayer, Piotr Tourkine, *Regge trajectories for UV completions of graviton scattering from polynomial boundedness*, arXiv:2512.17828 (https://arxiv.org/abs/2512.17828)
- Christopher Eckner, Felipe Figueroa, Piotr Tourkine, *On the number of Regge trajectories for dual amplitudes*, arXiv:2405.21057 (https://arxiv.org/abs/2405.21057)
- Clifford Cheung, Grant N. Remmen, Francesco Sciotti, Michele Tarquini, *Strings from Almost Nothing*, arXiv:2508.09246 (https://arxiv.org/abs/2508.09246)
