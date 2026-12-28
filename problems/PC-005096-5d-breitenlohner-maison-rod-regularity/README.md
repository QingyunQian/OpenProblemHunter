# PC-005096: Regularity Criteria for Forward Breitenlohner–Maison Reconstruction from Five-Dimensional Rod Data

Complete analytical solution and independent symbolic/high-precision numerical verification for Physics Commons problem **PC-5096** (`PC-005096`).

## Summary of Main Results

1. **Master Algebraic Bridge (Theorem 1):** Proves the exact global congruence
   $$\eta_3\,\mathcal{M}_3(w) = G(w)^T\bigl(-F_L(2w)^{-1}\bigr) G(w), \qquad G(w) = \begin{pmatrix} 1 & 0 & 0 \\ 0 & 2 & 2(w+c_0) \\ 0 & 0 & -\tfrac{1}{2} \end{pmatrix}$$
   linking the normalized $\mathrm{SL}(3,\mathbb{R})/\mathrm{SO}(2,1)$ Breitenlohner–Maison monodromy $\mathcal{M}_3(w)$ in the Euler-angle reduction to the Lucietti–Tomlinson boundary transfer matrix $F_L(k) = -C^{-1} Q_1(k)^T$, with unique shift $c_0 = \frac{1}{4}(S_0{}^0 + 2S_1{}^1 - 2z_N) = -T^{(1)}_{12} - T^{(2)}_{22}$, and its dual Euler-basis partner $\mathcal{M}_3^{(-)}(w)$ via $F_L \mapsto J_- F_L J_-$.
2. **Closed-Form Forward Residue Prescription & $\mathrm{SO}(4,4)$ Uplift (Theorem 2):** Gives explicit finite matrix-product formulas for all $N$ simple-pole rank-1 residues $A_j^{(3)}, B_j^{(3)}$ from ADM charges $(M, J_1, J_2)$ and rod data $\{w_a, v_a\}$, automatically satisfying all coset, determinant, orthogonality, and ADM-charge constraints, together with the exact rank-2 block uplift $A_j^{(8)} = \iota(A_j^{(3)}, -P B_j^{(3)T} P^T)$ reproducing `arXiv:2510.02093` Eqs. (3.11), (4.10), and (5.12) to 50 digits.
3. **Monodromy Principal-Minor Theorem for Conical Balance & Surface Gravity (Theorem 3):** From the constant $N\times N$ monodromy Gram matrix $\mathbf{K}_{kl} = -\tilde{\gamma}_k\delta_{kl} + (1-\delta_{kl})\frac{a_k^T b_l}{w_l-w_k}$ and scale-invariant principal-minor ratios $\mathcal{R}_m^{(\pm)} = \det(\mathbf{K}^{(\pm)}_{[1..m-1]})\det(\mathbf{K}^{(\pm)}_{[m..N]})/\det(\mathbf{K}^{(\pm)})$, proves:
   - Automatic semi-infinite axis balance: $\mathcal{R}_1 = \mathcal{R}_{N+1} = 1$ ($c_L = c_R = 1$).
   - Exact conical balance test on every finite axis rod $I_m$ with primitive vector $v_m = (p_m, q_m)$: $c_m^2 = \mathcal{R}_m^{(+)}/(p_m+q_m)^2$ (for $p_m+q_m \neq 0$) and $c_m^2 = \mathcal{R}_m^{(-)}/(p_m-q_m)^2$ (for $p_m-q_m \neq 0$), so conical balance holds iff $\mathcal{R}_m^{(\pm)} = (p_m \pm q_m)^2$.
   - Exact horizon surface gravity: $\mathcal{R}_h^{(\pm)} = -(\Omega_1^h \pm \Omega_2^h)^2/\kappa_h^2$.
4. **Compatible Input Domains & Smooth Reconstruction (Theorem 4):** Fully characterizes the compatible inputs and establishes smooth, CTC-free global Riemann–Hilbert reconstruction (including smoothness across the $(t,\psi)$-reduction ergosurface $\mathcal{S}_\psi = \{\det\Gamma = 0\} = \{\det\mathcal{H} = 0\}$) for Class I (3-rod doubly-spinning Myers–Perry $S^3$), Class II ($n=0$: 4-rod balanced Emparan–Reall and Pomeransky–Sen'kov $S^1\times S^2$ black rings; $n\neq 0$: 4-rod vacuum black lens $L(n,1)$ monodromy deficit obstruction $0 < c_D^2 < 1$), and Class III (general $N$-pole multi-finite-rod spacetimes).

## Files

- `proof.md` — Complete, self-contained mathematical proof of Theorems 1–4.
- `verify_all.py` — Independent symbolic (SymPy) and 50-digit numerical (mpmath/NumPy) verification suite (Blocks 1–6).
- `verification_output.txt` — Exact captured stdout from executing `verify_all.py`.
- `log.md` — Concise research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Sanitized session trajectory.
- `SHA256SUMS` — SHA-256 checksums of all tracked files in this directory.

## Reproduction

```bash
python3 verify_all.py
```

Requires Python 3.10+ with `sympy`, `mpmath`, and `numpy`.
