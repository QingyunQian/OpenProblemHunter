# Does a strict most-informative versus Nagaoka–Hayashi gap persist at every finite copy number for faithful models?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

Fix any finite-dimensional differentiable quantum model at a point with faithful state $S$, $p\ge2$ real parameters, linearly independent tangents and a real positive definite cost $W$. Write $\rho=S^{\otimes M}$ and $D_j=\partial_j(S_\theta^{\otimes M})|_{\theta_0}$. Let $C_{\rm MI}^{(M)}$ be the infimum of the weighted covariance trace over joint POVMs and locally unbiased real estimators on these M copies. Center outcomes at the reference parameter. Use the total covariance without an extra factor of M.

For $C_{\rm NH}^{(M)}$ minimize $\sum_{ij}W_{ij}\operatorname{Tr}(\rho L_{ij})$ over Hermitian $X_i$ satisfying $\operatorname{Tr}(\rho X_i)=0$ and $\operatorname{Tr}(D_jX_i)=\delta_{ij}$ and blocks
$$L_{ij}=L_{ji}=L_{ij}^{\dagger}\quad\text{for all }i,j,\qquad [L_{ij}]-[X_iX_j]\succeq0.$$
Does $C_{\rm MI}^{(1)}>C_{\rm NH}^{(1)}$ imply $C_{\rm MI}^{(M)}>C_{\rm NH}^{(M)}$ for every integer $M\ge2$ with the same model, point and cost?

## Best known result

The block symmetry is essential (arXiv:2008.02612 Eq. 5 and arXiv:2209.05218 Eqs. 20, 22). Omitting it permits the product matrix and gives the SLD problem, whose faithful persistence result is Theorem 19 of arXiv:2208.07386v4. Qubit exactness restricts physical dimension. It cannot exclude a two-parameter gap in higher dimension. Hayashi and Ouyang §7, Figs. 5–6 report two-parameter evidence at maximally mixed faithful points. The three-parameter illustration in the calibration is just one example.

## Why it matters

This asks whether a finite collective measurement can remove an incompatibility witnessed by the sharper block relaxation even when a single-copy gap is strict.

## How an answer can be checked

Prove the implication for every admissible model and finite M, or provide one faithful model with a rigorous strict one-copy separation and matching MI and NH values at a specified finite M. Certified estimates may establish strict separation. Equality requires an exact argument, for example a matching measurement and a dual bound. Asymptotic equality does not suffice.

## Sources

- J. Kahn and M. Guţă, *Local asymptotic normality for finite dimensional quantum systems*, Communications in Mathematical Physics **289**, 597–652 (2009), https://doi.org/10.1007/s00220-009-0787-3, https://arxiv.org/abs/0804.3876.
- S. Ragy, M. Jarzyna, and R. Demkowicz-Dobrzański, *Compatibility in multiparameter quantum metrology*, Physical Review A **94**, 052108 (2016), https://doi.org/10.1103/PhysRevA.94.052108, https://arxiv.org/abs/1608.02634.
- Y. Yang, G. Chiribella, and M. Hayashi, *Attaining the Ultimate Precision Limit in Quantum State Estimation*, Communications in Mathematical Physics **368**, 223–293 (2019), https://doi.org/10.1007/s00220-019-03433-4, https://arxiv.org/abs/1802.07587.
- F. Albarelli, J. F. Friel, and A. Datta, *Evaluating the Holevo Cramér–Rao Bound for Multiparameter Quantum Metrology*, Physical Review Letters **123**, 200503 (2019), https://doi.org/10.1103/physrevlett.123.200503, https://arxiv.org/abs/1906.05724.
- A. Carollo, B. Spagnolo, A. A. Dubkov, and D. Valenti, *On quantumness in multi-parameter quantum estimation*, Journal of Statistical Mechanics: Theory and Experiment **2019**, 094010 (2019), https://doi.org/10.1088/1742-5468/ab3ccb.
- R. Demkowicz-Dobrzański, W. Górecki, and M. Guţă, *Multi-parameter estimation beyond quantum Fisher information*, Journal of Physics A: Mathematical and Theoretical **53**, 363001 (2020), https://doi.org/10.1088/1751-8121/ab8ef3, https://arxiv.org/abs/2001.11742.
- L. O. Conlon, J. Suzuki, P. K. Lam, and S. M. Assad, *Efficient computation of the Nagaoka–Hayashi bound for multi-parameter estimation with separable measurements*, npj Quantum Information **7**, 110 (2021), https://doi.org/10.1038/s41534-021-00414-1, https://arxiv.org/abs/2008.02612.
- M. Hayashi and Y. Ouyang, *Tight Cramér–Rao type bounds for multiparameter quantum metrology through conic programming*, Quantum **7**, 1094 (2023), https://doi.org/10.22331/q-2023-08-29-1094, https://arxiv.org/abs/2209.05218.
- L. O. Conlon, L. Shou, V. Vijendran, K. Bharti, A. Das, S. K. Yung, M. Taylor, A. V. Gorshkov, J. Suzuki, and S. M. Assad, *Deciding the Attainability of the Multiparameter Quantum Fisher Information is NP-Hard* (preprint, Sep 28, 2026), https://arxiv.org/abs/2609.35975v1.
- C. Li, *Closing a single-copy gap to the Holevo bound with two-copy measurements* (preprint, Sep 29, 2026), https://arxiv.org/abs/2609.36874v1.
- J. Zhang and M. Hayashi, *Schur–Weyl Reduction of Finite-Copy Precision Bounds for Multiparameter Quantum Estimation* (preprint, v2 Oct 30, 2026), https://arxiv.org/abs/2610.38299v2.
- M. Hayashi and Y. Ouyang, *Multiparameter quantum metrology for general and adaptive strategies* (preprint, Oct 31, 2026), https://arxiv.org/abs/2611.01027v1.
- L. O. Conlon, J. Suzuki, P. K. Lam, and S. M. Assad, *The gap persistence theorem for quantum multiparameter estimation* (preprint, v4 Nov 24, 2026), https://arxiv.org/abs/2208.07386v4 (Table 2, Theorems 18–20, 24, 27, Corollaries 21, 25).
- K. Yamagata, *Block Extensions of the Quantum Fisher Metric in Multiparameter Estimation* (preprint, Dec 12, 2026), https://arxiv.org/abs/2612.19789v1 (Proposition C.1).
- [NH optimization](https://arxiv.org/abs/2008.02612), [Hayashi and Ouyang](https://arxiv.org/abs/2209.05218) and [gap persistence](https://arxiv.org/abs/2208.07386v4).

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
