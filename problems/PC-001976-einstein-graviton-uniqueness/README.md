# PC-001976: Uniqueness of the Einstein Four-Graviton Amplitude with Bounded-Spin Exchange in $D = 4, 5, 6$

- **Problem**: OpenRSI Physics Commons `PC-1976` (*Uniqueness of the Einstein four-graviton amplitude with bounded-spin exchange*)
- **Verdict**: **Complete Uniqueness Proof** in all three dimensions $D \in \{4, 5, 6\}$ — no infinite bounded-spin tower of massive states, no higher-derivative massless three-graviton couplings ($`R^2, R^3, \tilde{R}^3`$), and no quartic polynomial contact terms can modify the tree-level Einstein four-graviton amplitude $`\mathcal{M}_{\mathrm{GR}}(G)`$ under Lorentz/gauge invariance, crossing, meromorphy with positive-norm factorization, uniformly bounded spin $`m_1(\rho) \le J_{\max}`$, and the classical Regge bound $`O(|s|^2)`$ at fixed momentum transfer $`t < 0`$ away from poles.
- **Contributor**: Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) ([https://github.com/QingyunQian](https://github.com/QingyunQian))

## Summary of the Four-Pillar Proof

1. **4D MHV Subspace Projection & Exact Massless Residues (Lemmas 1–2)**: Restricting external momenta and polarizations to $\mathbb{R}^{1,3} \subset \mathbb{R}^{1, D-1}$ defines $`f(s, u) = \mathcal{M}(1^+ 2^- 3^- 4^+)/(\langle 23 \rangle^4 [14]^4) = f(u, s)`$ with no spurious poles and $`|f(s, -p^2)| = O(|s|^{-2})`$. First-principles $`D`$-dimensional gluing yields $`\operatorname{Res}_{s=0} f = -|c_1|^2/(4 p^4)`$ and $`\operatorname{Res}_{s=p^2} f = +|c_1|^2/(4 p^4) + \frac{D-4}{32(D-2)}|c_2|^2 + \frac{1}{64}|c_3|^2 p^4`$ (with zero parity-odd 3-graviton couplings in $`D = 5, 6`$).
2. **Cyclic-Vector Positivity & Kernel Inclusion (Lemmas 3–4)**: In $D = 5$ ($`SO(3)`$ on $\mathbf{5}\otimes\mathbf{5}$, dim $`25`$) and $D = 6$ ($`SO(4)`$ on $`(\mathbf{3},\mathbf{3})\otimes(\mathbf{3},\mathbf{3})`$, dim $`81`$), $`V_2 \otimes V_2`$ is multiplicity-free and every Clebsch–Gordan weight of the single 4D $`(--)`$ state $`v_{--}`$ is strictly nonzero. Hence $`\operatorname{span}_{\mathbb{C}}\{g\cdot v_{--}\} = (V_2 \otimes V_2)_{\mathbb{C}}`$ and the forward $`t`$-channel Gram matrix $`\Pi_\rho^{(t)}(1)`$ is **strictly positive definite** for *every* unitary $`SO(D-1)`$ irrep $\rho$ (including mixed-symmetry, chiral, and parity-odd couplings, without assuming parity or CRT). Gram-matrix kernel inclusion $`\ker \Pi_\rho(1) \subseteq \ker \Pi_\rho(x)`$ yields uniform positivity on $`[1-\delta, 1]`$ and uniform domination on compact sets across the finitely many irreps with $`m_1(\rho) \le J_{\max}`$.
3. **Three Contour Integrals + Weierstrass M-Test**:
   - Integral 1 ($`\oint (2s - p^2) f(s, -p^2)\,ds = O(1)`$) proves $`\sum_n m_n^2 (r_n^{(s)}(0) + r_n^{(t)}(0)) < \infty`$.
   - Integral 2 (unsubtracted Cauchy + Weierstrass M-test at $`s = i y \in i(1, 2)`$ on $`\{|\operatorname{Im} u| < 1/2\} \setminus \{0\}`$ + crossing $`f(s, u) = f(u, s)`$) proves $`r_k^{(s)} \equiv 0`$ for all $k \ge 1$.
   - Integral 3 (superconvergence $`\oint f(s, -p^2)\,ds = 0`$) cancels the Einstein poles and forces $`c_2 = c_3 = 0`$ and $`r_n^{(t)}(0) = 0`$ for all $n \ge 1$, eliminating every massive coupling in $D = 4, 5, 6$.
4. **Quartic Contact Term Elimination (No Unproven Local-Module Conjecture)**: Covariant unit in-plane vectors $`\hat{v}_i = w_i / \sqrt{stu}`$ with exact $`S_4`$ equivariance and pairwise coprimality of $`s, t, u = -(s+t)`$ bound homogeneous momentum degree by $k \le 6$ ($`k \le 5`$ for $D = 5$ odd). For $D = 4$, 4D spinor helicity kills all $k \le 6$ contact terms immediately. For $D = 5, 6$, all 14 sectors $`(D \in \{5, 6\}, \text{parity}, k \le 6)`$ are certified to have dimension $0$ over $\mathbb{C}$ with **zero probability** via $`\operatorname{rank}_{\mathbb{F}_p}(B_{\mathrm{id}}) + \operatorname{rank}_{\mathbb{F}_p}(G_{\mathrm{gauge}}) = \dim V_k`$. As a positive control, the same verifier at $`(D = 7, \text{even}, k = 6)`$ recovers $\dim = 1$ (the Lovelock contact term $`\mathcal{G}`$), confirming sharpness of $D \le 6$.

## Files & Reproducibility

- [`proof.md`](proof.md) — Complete self-contained mathematical proof (Theorem 1 and Lemmas 1–4)
- [`verify_all.py`](verify_all.py) — Unified 6-stage verification script (Python 3 with `numpy`, `sympy`)
- [`verification_output.txt`](verification_output.txt) — Exact verbatim output (`6/6 STAGES PASSED (0 FAILURES)`)
- [`log.md`](log.md) — Chronological research and verification log
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl) — Redacted AI session trajectory

To reproduce locally:

```bash
python3 verify_all.py
```

## Sources

- Subham Dutta Chowdhury, Abhijit Gadde, Tushar Gopalka, Indranil Halder, Lavneet Janagal, Shiraz Minwalla, *Classifying and constraining local four photon and four graviton S-matrices*, arXiv:1910.14392 (https://arxiv.org/abs/1910.14392)
- Simon Caron-Huot, Yue-Zhou Li, Julio Parra-Martinez, David Simmons-Duffin, *Causality constraints on corrections to Einstein gravity*, arXiv:2201.06602 (https://arxiv.org/abs/2201.06602)
- Martin Kruczenski, Joao Penedones, Balt C. van Rees, *Snowmass White Paper: S-matrix Bootstrap*, arXiv:2203.02421 (https://arxiv.org/abs/2203.02421)
- Simon Caron-Huot, Yue-Zhou Li, Julio Parra-Martinez, David Simmons-Duffin, *Graviton partial waves and causality in higher dimensions*, arXiv:2205.01495 (https://arxiv.org/abs/2205.01495)
- Abhijit Gadde, Shraiyance Jain, *Analysis of $`s`$-$`t`$ symmetric classical S-matrices*, arXiv:2502.18033 (https://arxiv.org/abs/2502.18033)
- Mathieu Boisvert, Waltraut Knop, Leonardo Rastelli, *Where is tree-level heterotic string theory?*, arXiv:2606.09980 (https://arxiv.org/abs/2606.09980)
- Yu-tin Huang, Shi-Lin Wan, Zhuo-Hui Wang, Shuang-Yong Zhou, *Infrared Consistency and the Uniqueness of String Amplitudes*, arXiv:2610.02124 (https://arxiv.org/abs/2610.02124)
