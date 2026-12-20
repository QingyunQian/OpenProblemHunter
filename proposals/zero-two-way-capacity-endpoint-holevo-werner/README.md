# Zero two-way capacity at the Holevo–Werner endpoint for every finite dimension

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

[Physics Commons #3614](https://github.com/OpenRSI-Foundation/physics-commons/issues/3614) · [Prior version and historical materials](https://github.com/QingyunQian/OpenProblemHunter/tree/194856a46b13381ce094ef847a002d6bb2d56df7/proposals/zero-two-way-capacity-endpoint-holevo-werner)

## Question

For each integer $d\ge3$, take $\mathcal W_{d,\alpha}(X)=(\operatorname{Tr}(X)I+\alpha X^T)/(d+\alpha)$ at exactly $\alpha=-1/2$. Is its two-way assisted quantum capacity zero for every $d$? Equivalently, is the normalized Werner Choi state $(I+\alpha F)/(d(d+\alpha))$ undistillable at every finite copy number? Here $F$ is swap. The channel is teleportation covariant with conjugate output corrections. Teleportation simulation and Choi generation give the equivalence.

In coefficient-matrix form the test is whether every complex $d^k$ by $d^k$ matrix $C$ of rank at most two satisfies
$$q_k(C)=\sum_{S\subseteq[k]}(-1/2)^{|S|}\|\operatorname{Tr}_S C\|_F^2\ge0$$
for every integer $k\ge1$. Vectorizing $C$ turns each unnormalized maximally entangled projector in the partial transpose into the indicated partial trace.

## Results and scope after review

At one copy $|\operatorname{Tr}C|^2\le2\|C\|_F^2$. Finite-copy sufficient conditions do not by themselves resolve the all-copy endpoint. With $t=-\alpha$, the reported Tomar ranges include $t\le79/160$ at four copies ($4979/10000$ for $d=3$), $t\le9/20$ at five ($47/100$ for $d=3$), and $t\le11/(5k)$ for $k\ge6$. These are upper endpoints of sufficient ranges. Faisal, arXiv:2611.34921v2, Theorem 5, studies an all-copy boundary. The endpoint here asks whether the limiting constant there equals $1/2$. Existence of NPT undistillable states at other parameters does not settle this.

## Motivation

The state is NPT for these dimensions. A universal nonnegativity proof would exhibit NPT bound entanglement. This question fixes the negative half endpoint, separate from the antisymmetric state at minus one.

## Evaluation and reproduction

A positive answer requires a proof for all $d,k$ and complex rank-two inputs. A counterexample needs one exact rank-at-most-two nonzero matrix with certified strict negativity at the endpoint. The small checker accepts only one or two real rational outer products in sparse base-$d$ coordinates. It enforces integer dimensions and the literal rational endpoint and computes with fractions. Additional complex certificates may be checked separately. The scaled identity of rank three is rejected regardless of its norm.

Run python3 verify.py in this directory under Python 3.12. See [recorded output](verification_output.txt).

The current checker and scope supersede the previous version. Historical work logs document earlier attempts. A numerical test alone does not establish a new record or resolve the problem.

## Sources

- D. P. DiVincenzo, P. W. Shor, J. A. Smolin, B. M. Terhal, and A. V. Thapliyal, *Evidence for bound entangled states with negative partial transpose*, Phys. Rev. A **61**, 062312 (2000), https://doi.org/10.1103/PhysRevA.61.062312, https://arxiv.org/abs/quant-ph/9910026 (Sections II–III, Lemmas 1–2).
- W. Dür, J. I. Cirac, M. Lewenstein, and D. Bruß, *Distillability and partial transposition in bipartite systems*, Phys. Rev. A **61**, 062313 (2000), https://doi.org/10.1103/PhysRevA.61.062313.
- M. Horodecki, P. Horodecki, and R. Horodecki, *Mixed-State Entanglement and Distillation: Is there a "Bound" Entanglement in Nature?*, Phys. Rev. Lett. **80**, 5239–5242 (1998), https://doi.org/10.1103/PhysRevLett.80.5239, https://arxiv.org/abs/quant-ph/9801069.
- T. P. W. Cope, K. Goodenough, and S. Pirandola, *Converse bounds for quantum and private communication over Holevo–Werner channels*, J. Phys. A: Math. Theor. **51**, 494001 (2018), https://doi.org/10.1088/1751-8121/aae964, https://arxiv.org/abs/1804.07775 (Eqs. (6), (8), Appendix A).
- S. Pirandola, R. Laurenza, C. Ottaviani, and L. Banchi, *Fundamental limits of repeaterless quantum communications*, Nature Communications **8**, 15043 (2017), https://doi.org/10.1038/ncomms15043, https://arxiv.org/abs/1510.08863 (Proposition 2, Supplementary Note 10).
- S.-Y. Qi, G. Gupur, Y.-C. Wu, and G.-P. Guo, *Nonpositive-transpose entanglement and bound entanglement: From distillability sets to inequalities and multivariable insights*, Phys. Rev. A **110**, 012406 (2024), https://doi.org/10.1103/PhysRevA.110.012406.
- P. Costa Rico, *New partial trace inequalities and distillability of Werner states*, Lett. Math. Phys. **115**, 47 (2025), https://doi.org/10.1007/s11005-025-01935-y.
- J. Fu, L. Gao, and S.-J. Park, *A solution to 2-copy distillability of Werner states* (preprint, v3 October 5, 2026), https://arxiv.org/abs/2607.21367 (Theorem 1.1).
- Z. Song and L. Chen, *A partial-trace matrix inequality and Werner-state distillability* (preprint, July 26, 2026), https://arxiv.org/abs/2607.23416 (Theorem 5).
- T. C. Fraser, F. Huber, B. Pozsgay, and I. Vona, *On the two-copy distillability of Werner states and a new partial trace inequality* (preprint, July 27, 2026), https://arxiv.org/abs/2607.24309 (Corollary C).
- K. Bharti, R. Gajjala, and T. Haug, *Two-copy nondistillability of Werner states: sharp partial-trace inequalities and finite-copy extensions* (preprint, July 27, 2026), https://arxiv.org/abs/2607.24479 (Eq. (4), Corollary 1.2, Corollary 4.4).
- T. Wu and Q. Zou, *Sharp Plücker Geometry for Three-Copy Werner Distillation* (preprint, July 31, 2026), https://arxiv.org/abs/2608.02647 (Theorem 1.3, Corollary 6.1, Theorems 7.2–7.3).
- T. S. Tomar, *Undistillability of Werner states from three, four and five copies* (preprint, November 5, 2026), https://doi.org/10.5281/zenodo.23992387.
- I. Faisal, *Bound Entanglement with Negative Partial Transpose Exists in Every Local Dimension at Least Three* (preprint, v2 December 1, 2026), https://arxiv.org/abs/2611.34921 (Theorems 1, 2, 5, Table 1).
- V. Blakaj, K. Horodecki, S. Poszwa, T. Theurer, and M. Winczewski, *NPT states with zero distillable secret key* (preprint, November 27, 2026), https://arxiv.org/abs/2611.37775 (Theorem 1.1, Proposition 5.1).
- Catalog pointer: QIQCOP `op_fc663252f5664f40`, https://qiqc-op.com/problem/op_fc663252f5664f40/.
- [Review and suggested corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3614#issuecomment-7879694498).

## Preparation

Original proposal and original trajectory prepared with Antigravity. OpenAI GPT-6 via Codex assisted with the literature review, revised statement, mathematics and tests. Revised programs ran on a remote CPU using Python. The original trajectory linked on GitHub covers earlier work. The revision has no complete session export.
