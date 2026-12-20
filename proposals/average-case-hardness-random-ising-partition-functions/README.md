# High-success average-case hardness of random complex Ising partition functions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

[Physics Commons #3602](https://github.com/OpenRSI-Foundation/physics-commons/issues/3602) · [Prior version and historical materials](https://github.com/QingyunQian/OpenProblemHunter/tree/bbe1e84e86abbde0510339337726e0249c14a791/proposals/average-case-hardness-random-ising-partition-functions)

## Question

Draw each edge and field coefficient of the complete graph independently uniformly from $\{0,\ldots,7\}$. For $\omega=e^{i\pi/8}$ put
$$Z=\sum_{z\in\{-1,1\}^n}\omega^{\sum_{i<j}w_{ij}z_i z_j+\sum_i v_i z_i},\quad F=|Z|^2.$$
Consider an oracle queried with $(w,v,1^s)$ for any integer $s\ge2$. At **each** size and precision parameter its nonnegative rational answer $A$ of polynomial bit length must satisfy
$$\Pr_{w,v}(|A-F|\le F/4)\ge 1-1/s.$$
Use a fixed deterministic answer function, allowing arbitrary exceptional inputs at each $(n,s)$ and requiring zero at a successful zero. Is this promise task #P-hard under randomized polynomial-time oracle reductions? Concretely, can one count satisfying assignments of any Boolean formula exactly with probability at least $2/3$ for every valid oracle, using polynomial total query length and polynomial computation? A candidate efficient estimator must run in time polynomial in $n,s$. This is the high-success variant motivated by the IQP conjecture, with the reciprocal failure budget charged in unary.

## Results and scope after review

The Bremner–Montanaro–Shepherd Ising ensemble relates $F/4^n$ to an IQP output probability. Worst-case hardness and anticoncentration do not prove the reduction above. I withdraw the claim of openness for every fixed success fraction. With relative tolerance $1/4$, returning $2^n$ succeeds whenever $F/2^n\in[4/5,4/3]$. For a unit exponential the mass would be $e^{-4/5}-e^{-4/3}$, well above the former $1/24$ and $1/16$. The seeded finite-size counts are illustrative. Neither that distributional limit nor a complexity separation follows from those counts.

## Motivation

Controlling the exceptional fraction is essential when an IQP sampling argument relies on multiplicative estimates on genuinely hard inputs.

## Evaluation and reproduction

Prove a robust reduction tolerating all exceptional sets at the stated success level. An efficient estimator would refute such hardness conditional on #P not being contained in randomized polynomial time. The accompanying script tests only the discarded constant-estimator regime.

Run python3 verify.py in this directory under Python 3.12. See [recorded output](verification_output.txt).

The current checker and scope supersede the previous version. Historical work logs document earlier attempts. A numerical test alone does not establish a new record or resolve the problem.

## Sources

- M. J. Bremner, A. Montanaro, and D. J. Shepherd, *Average-Case Complexity Versus Approximate Simulation of Commuting Quantum Computations*, Phys. Rev. Lett. **117**, 080501 (2016), https://doi.org/10.1103/PhysRevLett.117.080501, https://arxiv.org/abs/1504.07999v2 (Theorem 1, Conjecture 2, Lemma 4, Theorem 7, Appendix A, Appendix E Corollary 10, Appendix F Lemma 11).
- L. A. Goldberg and H. Guo, *The Complexity of Approximating Complex-Valued Ising and Tutte Partition Functions*, Computational Complexity **26**, 765–833 (2017), https://doi.org/10.1007/s00037-017-0162-2, https://arxiv.org/abs/1409.5627 (Theorems 3, 5, and 7; Section 6).
- K. Fujii and T. Morimae, *Commuting quantum circuits and complexity of Ising partition functions*, New J. Phys. **19**, 033003 (2017), https://doi.org/10.1088/1367-2630/aa5fdb, https://arxiv.org/abs/1311.2128v2.
- M. J. Bremner, A. Montanaro, and D. J. Shepherd, *Achieving quantum supremacy with sparse and noisy commuting quantum computations*, Quantum **1**, 8 (2017), https://doi.org/10.22331/q-2017-04-25-8, https://arxiv.org/abs/1610.01808v4 (Conjecture 1, Theorems 3–5).
- L. Stockmeyer, *On approximation algorithms for #P*, SIAM J. Comput. **14**, 849–861 (1985), https://doi.org/10.1137/0214060.
- H. Krovi, *Average-case hardness of estimating probabilities of random quantum circuits with a linear scaling in the error exponent* (preprint, 2022), https://arxiv.org/abs/2206.05642v1 (Section 5, Theorem 14, Corollary 15).
- D. Hangleiter and J. Eisert, *Computational advantage of quantum random sampling*, Rev. Mod. Phys. **95**, 035001 (2023), https://doi.org/10.1103/RevModPhys.95.035001, https://arxiv.org/abs/2206.04079v4 (Sections II.B and III.C.2).
- F. Bencs, B. Huang, D. Z. Lee, K. Liu, and G. Regts, *On zeros and algorithms for disordered systems: mean-field spin glasses* (preprint, 2025), https://arxiv.org/abs/2507.15616v2.
- Catalog pointer: QIQCOP `op_378472b2da3c533d` (https://qiqc-op.com/problem/op_378472b2da3c533d/).
- [Review and suggested corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3602#issuecomment-7875625022).

## Preparation

Original proposal and original trajectory prepared with Antigravity. OpenAI GPT-6 via Codex assisted with the literature review, revised statement, mathematics and tests. Revised programs ran on a remote CPU using Python. The original trajectory linked on GitHub covers earlier work. The revision has no complete session export.
