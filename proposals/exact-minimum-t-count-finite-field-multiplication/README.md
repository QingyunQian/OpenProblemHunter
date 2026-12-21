# Exact asymptotic T-count slope of ancilla-free phase-polynomial field multiplication

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

Fix an integer extension degree $m \ge 1$ and any irreducible polynomial $P_m(x) \in \mathbb{F}_2[x]$ of degree $m$, defining the finite field $\mathbb{F}_{2^m} \cong \mathbb{F}_2[x]/(P_m(x))$ with multiplication structure constants $T^{(m)}_{i,j,l} \in \mathbb{F}_2$ ($0 \le i, j, l < m$) determined by $x^{i+j} \bmod P_m(x) = \sum_{l=0}^{m-1} T^{(m)}_{i,j,l} x^l$. On $n = 3m$ qubits partitioned into three $m$-qubit registers $(a, b, c)$, reversible finite-field multiplication $|a, b, c\rangle \mapsto |a, b, c \oplus a \cdot b\rangle$ is Clifford-equivalent (via Hadamard gates on register $c$) to the diagonal third-level Clifford-hierarchy unitary
$$D_m |a, b, c\rangle := (-1)^{\sum_{i,j,l=0}^{m-1} T^{(m)}_{i,j,l}\, a_i b_j c_l} |a, b, c\rangle.$$

By Amy and Mosca (*IEEE Trans. Inf. Theory* **65**, 4771–4784, 2019; `arXiv:1601.07363`) and Heyfron and Campbell (*Quantum Sci. Technol.* **4**, 015004, 2018; `arXiv:1712.01557`), an ancilla-free $\{\mathrm{CNOT}, T\}$ phase-polynomial circuit (with arbitrary free diagonal Clifford gates $S, Z, \mathrm{CZ}$) implements $D_m$ with $r$ $T$-gates if and only if its parity matrix $A \in \mathbb{F}_2^{3m \times r}$ (with nonzero columns $y_1, \dots, y_r \in \mathbb{F}_2^{3m}$) decomposes the symmetric signature $3$-tensor $S^{(m)} \in \mathbb{F}_2^{3m \times 3m \times 3m}$ over $\mathbb{F}_2$:
$$\sum_{s=1}^{r} y_{s,\alpha}\, y_{s,\beta}\, y_{s,\gamma} \equiv S^{(m)}_{\alpha,\beta,\gamma} \pmod 2 \qquad \forall\,\alpha, \beta, \gamma \in \{0, \dots, 3m-1\},$$
where $S^{(m)}_{\alpha,\beta,\gamma} = 1$ if and only if $\{\alpha, \beta, \gamma\} = \{a_i, b_j, c_l\}$ with $T^{(m)}_{i,j,l} = 1$, and $S^{(m)}_{\alpha,\beta,\gamma} = 0$ otherwise (including all repeated-index entries $\alpha = \beta$ or $\alpha = \beta = \gamma$, which enforce even row weights and pairwise orthogonality $A A^T = 0 \pmod 2$). Let $T_{\mathrm{diag}}(\mathbb{F}_{2^m}) := \operatorname{symrank}_{\mathbb{F}_2}(S^{(m)})$ denote the minimum such $r$. Because any two irreducible degree-$m$ polynomials define isomorphic fields via invertible $\mathbb{F}_2$-linear maps on $(a, b, c)$ (pure CNOT basis changes), $T_{\mathrm{diag}}(\mathbb{F}_{2^m})$ is a canonical invariant depending solely on $m$.

Determine $c_T=\liminf_{m\to\infty} T_{\rm diag}(\mathbb F_{2^m})/m$. The model excludes measurements, feedforward, internal Hadamards and extra wires. An independent finite milestone is resolving the smallest remaining degree-three gap by an exact parity-matrix certificate and lower bound.

## Best known result

Use $T_{\rm diag}\ge7m$ and lower bounds $21,36,44$ at degrees $3,5,6$ (Hexagon 2612.02456v1, Theorems 1.2–1.3). The $6m+1$ test in the code is a weaker elementary consistency check. Vandaele's published 23-T figure at degree three is disputed (Mazumder v2, Proposition 84 and Open Problem 10). The package replays 29, leaving a conservative certified comparison interval $[21,29]$.

Campbell and Howard §III.5, Corollary 1, applied to the triples of linear forms in a bilinear decomposition, gives $T_{\rm diag}\le6\mu_2(m)+1$, so an improvement over the naive factor seven is already available. Here $\mu_2$ denotes ordinary binary bilinear complexity. The values 906, 1340 and 1668 in Ballet et al., Table 3, are **upper bounds** on symmetric bilinear complexity. Dividing the historical T counts 3707, 5395 and 6637 by those particular numbers gives about 4.09, 4.03 and 3.98. These are not ratios to known exact multiplication ranks.

## Why it matters

The slope measures the cost of synthesizing the combined cubic phase rather than implementing terms one at a time. It is independent of the chosen polynomial basis.

## How an answer can be checked

Prove a uniform asymptotic lower bound and exhibit an infinite sequence attaining it. A lower-bound improvement requires a coefficient strictly greater than seven. Finite witnesses must satisfy the full repeated-index signature conditions and beat a verified bound. The comparison with unrestricted internal Hadamards is excluded.

## Sources

- D. Cheung, D. Maslov, J. Mathew, and D. K. Pradhan, *On the Design and Optimization of a Quantum Polynomial-Time Attack on Elliptic Curve Cryptography* (2008), https://arxiv.org/abs/0710.1093 (published in *Quantum Inf. Comput.* **9**, 610–621, 2009).
- H. Randriambololona, *Bilinear complexity of algebras and the Chudnovsky–Chudnovsky interpolation method* (2011), https://arxiv.org/abs/1107.0336 (Theorem 6.3).
- S. Ballet, A. Bonnecaze, and M. Tukumuli, *On the construction of elliptic Chudnovsky-type algorithms for multiplication in large extensions of finite fields* (2013), https://arxiv.org/abs/1303.7082 (Section 4.1 and Table 3).
- M. Amy and M. Mosca, *T-Count Optimization and Reed–Muller Codes*, IEEE Trans. Inf. Theory **65**, 4771–4784 (2019), https://doi.org/10.1109/TIT.2019.2906374, https://arxiv.org/abs/1601.07363.
- M. Roetteler, M. Naehrig, K. M. Svore, and K. Lauter, *Quantum resource estimates for computing elliptic curve discrete logarithms* (2017), https://arxiv.org/abs/1706.06752.
- L. E. Heyfron and E. T. Campbell, *An efficient quantum compiler that reduces T count*, Quantum Sci. Technol. **4**, 015004 (2018), https://doi.org/10.1088/2058-9565/aad604, https://arxiv.org/abs/1712.01557.
- G. Banegas, D. J. Bernstein, I. van Hoof, and T. Lange, *Concrete quantum cryptanalysis of binary elliptic curves*, IACR Trans. Cryptogr. Hardw. Embed. Syst. **2021**(1), 451–472 (2021), https://doi.org/10.46586/tches.v2021.i1.451-472.
- F. J. R. Ruiz, T. Laakkonen, J. Bausch, M. Balog, M. Barekatain, F. J. H. Heras, A. Novikov, N. Fitzpatrick, B. Romera-Paredes, J. van de Wetering, A. Fawzi, K. Meichanetzidis, and P. Kohli, *Quantum Circuit Optimization with AlphaTensor* (2024), https://arxiv.org/abs/2402.14396 (Sections 3.1–3.2 and Table 2).
- V. Vandaele, *Lower T-count with faster algorithms* (2024), https://arxiv.org/abs/2407.08695 (Table 3).
- K. Khoruzhii, P. Gelß, and S. Pokutta, *Tensor Decomposition for Non-Clifford Gate Minimization* (2026), https://arxiv.org/abs/2602.15285 (Table 2).
- Live verification benchmark and Lean 4 $m = 4$ proof (`M4Opt.mult4_optimal`): QArena `tcount` board, https://qarena.ai/b/tcount/ and https://qarena.ai/proofs/tcount/mult-4/Statement.lean (verified December 19, 2026).
- [Mazumder v2](https://arxiv.org/abs/2610.01024v2) and [certified phase-polynomial bounds](https://hexagonmath.org/2612.02456v1).
- [Campbell and Howard](https://arxiv.org/abs/1606.01904) and [Ballet et al.](https://arxiv.org/abs/1303.7082).

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
