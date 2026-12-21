# Low-lying excitation spectrum of the three-body Gross–Pitaevskii gas on the unit three-torus

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

On the unit periodic three-torus take the bosonic Hamiltonian
$$H_N=\sum_i-\Delta_i+\sum_{i<j<k}N V(\sqrt N(x_i-x_j),\sqrt N(x_i-x_k))$$
with each scaled potential periodized in both relative variables. Assume fixed nonzero nonnegative smooth compactly supported V on $\mathbb R^6$ invariant under the permutations of the three particles.
Let $b_{\mathcal{M}}(V) > 0$ be the modified three-body zero-scattering energy on $\mathbb{R}^6$:
$$b_{\mathcal{M}}(V) := \inf_{\varphi \in \dot{H}^1(\mathbb{R}^6)} \int_{\mathbb{R}^6} \Bigl(2\,|\mathcal{M}\nabla_{\mathbf{x}}\varphi(\mathbf{x})|^2 + V(\mathbf{x})\,|1 - \varphi(\mathbf{x})|^2\Bigr)\,d\mathbf{x}, \qquad \mathcal{M} := \left(\frac{1}{2}\begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix}\right)^{1/2}.$$
Write $b=b_\mathcal M(V)$ with the displayed matrix tensored with the three-dimensional identity. Is it true that for every such potential and every fixed index j, the j-th eigenvalue of $H_N-\inf\operatorname{spec} H_N$, ordered with multiplicity starting from zero, converges to the j-th entry of the ordered multiset
$$\left\{\sum_{p\in2\pi\mathbb Z^3\setminus\{0\}} n_p\sqrt{|p|^4+2b|p|^2}: n_p\in\mathbb N_0,\ \sum_p n_p<\infty\right\}?$$
Each occupation vector contributes one entry.

## Best known result

Brooks, published Theorem 2, bounds fractional depletion by $C N^{-3/4}$ for normalized states of energy at most $E_N+D N^{1/4}$ for fixed D. This gives condensation but does not count order-one excitation levels.

For the GP functional $\int(|\nabla u|^2+b|u|^6/6)$ the constant minimizer is one and the multiplier is $b/2$. Expanding the interaction minus the multiplier term at $u=1+X+iY$ gives quadratic part $2bX^2$. Thus the real and imaginary blocks are $D+2b$ and $D$ for $D=-\Delta$ on the orthogonal complement of constants. More generally the constrained Hessian frequency operator is $[D^{1/2}(D+2bu_0^4)D^{1/2}]^{1/2}$ with compression to the complement understood. The torus dispersion above has formal continuum slope $\sqrt{2b}$. Subtracting $|p|^2+b-b^2/(2|p|^2)$ leaves $O(|p|^{-4})$, summable in three dimensions. This Taylor check does not determine a many-body vacuum energy.

## Why it matters

The three-body scattering energy controls the leading GP functional. The question asks whether this same constant also fixes the multiplicities and energies of low excitations.

## How an answer can be checked

Prove fixed-index convergence including multiplicities for the stated torus class or disprove it for one admissible V and index. Upper bounds alone do not exclude extra levels. The script derives the corrected Hessian and ultraviolet subtraction symbolically. No trap or radial approximation enters this question.

## Sources

- P. T. Nam, J. Ricaud, and A. Triay, *Dilute Bose gas with three-body interaction: Recent results and open questions*, Journal of Mathematical Physics **63**, 061103 (2022), https://doi.org/10.1063/5.0089775; arXiv preprint: https://arxiv.org/abs/2202.13967 (Section 5.2, Conjecture 6).
- M. Brooks, *Second-order energy expansion of Bose gases with three-body interactions*, Forum of Mathematics, Sigma **13** (2025), https://doi.org/10.1017/fms.2025.10113; arXiv preprint: https://arxiv.org/abs/2406.19886 (Section 1, Theorems 1–2, Remark 1).
- P. T. Nam, J. Ricaud, and A. Triay, *The condensation of a trapped dilute Bose gas with three-body interactions*, Probability and Mathematical Physics **4**, 91–149 (2023), https://doi.org/10.2140/pmp.2023.4.91; arXiv preprint: https://arxiv.org/abs/2110.08195.
- A. Triay and F. L. A. Visconti, *Derivation of the 3D quintic Gross–Pitaevskii equation*, arXiv preprint: https://arxiv.org/abs/2602.06481 (2026).
- C. Boccato, C. Brennecke, S. Cenatiempo, and B. Schlein, *Bogoliubov theory in the Gross–Pitaevskii limit*, Acta Mathematica **222**(2), 219–335 (2019), https://doi.org/10.4310/acta.2019.v222.n2.a1.
- C. Brennecke, B. Schlein, and S. Schraven, *Bogoliubov Theory for Trapped Bosons in the Gross–Pitaevskii Regime*, Annales Henri Poincaré **23**, 1583–1658 (2022), https://doi.org/10.1007/s00023-021-01151-z.
- P. T. Nam and A. Triay, *Bogoliubov excitation spectrum of trapped Bose gases in the Gross–Pitaevskii regime*, Journal de Mathématiques Pures et Appliquées **176**, 18–101 (2023), https://doi.org/10.1016/j.matpur.2023.06.002.

## Reproduction

Codex assisted with analysis and revision. Python and SymPy check the second variation, dispersion and ultraviolet expansion.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
