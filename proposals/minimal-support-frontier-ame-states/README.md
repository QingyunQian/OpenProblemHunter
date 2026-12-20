# Largest number of parties for a minimal-support absolutely maximally entangled state

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

[Physics Commons #3637](https://github.com/OpenRSI-Foundation/physics-commons/issues/3637) · [Prior version and historical materials](https://github.com/QingyunQian/OpenProblemHunter/tree/3bffc8f19399af01cb432ace598fe3b8eb189112/proposals/minimal-support-frontier-ame-states)

## Question

For each integer local dimension $d\ge2$, determine the maximum $\mathcal N(d)$ of integers $N\ge2$ admitting a pure $N$-party state with every reduction on $k=\lfloor N/2\rfloor$ parties maximally mixed and exactly $d^k$ nonzero coefficients in some local product bases. Equivalently determine the largest $N$ for an index-one orthogonal array with $d^k$ rows, $N$ columns, alphabet size $d$ and strength $k$. Every choice of $k$ columns must contain every word once. This follows from the diagonal marginals at minimal support, and conversely equal-amplitude superposition works since the complementary columns distinguish all rows. In systematic form every choice of $t$ output columns must be jointly bijective on **every** $t$-dimensional input slice for each $1\le t\le k$ whenever that many outputs exist.

## Results and scope after review

For $N\ge4$, fix $k-2$ input columns and delete them. The resulting strength-two array has $N-k+2$ columns and supplies $\lceil N/2\rceil$ mutually orthogonal Latin squares. Thus
$$3\le\mathcal N(d)\le\max(3,2N_{\rm MOLS}(d))\le\max(3,2d-2).$$
The lower bound is GHZ. In particular $\mathcal N(2)=\mathcal N(6)=3$ since there is only one MOLS in each case. For prime-power $d$ the extended Reed–Solomon construction also supplies length $d+1$ at the required dimension.

Pairwise slice tests alone miss obstructions. For the five evaluation maps with exponents $0,\ldots,4$ over $\mathbb F_8$ in the review example, all one- and two-dimensional minors pass, but eight three-dimensional minors are singular. Table 4 of arXiv:1504.06982 also excludes the required array at $d=8,N=10$.

## Motivation

The support restriction connects a quantum marginal problem to nonlinear classical MDS codes. Unrestricted AME existence does not certify minimal support.

## Evaluation and reproduction

For a lower bound give an index-one array or a proof of all its projections. For an upper bound exclude all larger admissible lengths, including nonlinear arrays. The script implements the full small-array test and the finite-field counterexample. A pairwise-only certificate is insufficient.

Run python3 verify.py in this directory under Python 3.12. See [recorded output](verification_output.txt).

The current checker and scope supersede the previous version. Historical work logs document earlier attempts. A numerical test alone does not establish a new record or resolve the problem.

## Sources

- D. Goyeneche, D. Alsina, J. I. Latorre, A. Riera, and K. Życzkowski, *Absolutely maximally entangled states, combinatorial designs, and multiunitary matrices*, Phys. Rev. A **92**, 032316 (2015), https://doi.org/10.1103/PhysRevA.92.032316, https://arxiv.org/abs/1506.08857.
- A. Bernal, *On the Existence of Absolutely Maximally Entangled States of Minimal Support*, Quantum Physics Letters **6**(1), 1–3 (2017), https://arxiv.org/abs/1603.06082.
- A. Bernal, *On the Existence of Absolutely Maximally Entangled States of Minimal Support II*, Quantum Physics Letters **8**(1), 1–4 (2019), https://doi.org/10.18576/qpl/080101, https://arxiv.org/abs/1807.00218.
- J. I. Kokkala, D. S. Krotov, and P. R. J. Östergård, *On the Classification of MDS Codes*, IEEE Trans. Inf. Theory **61**(12), 6485–6492 (2015), https://doi.org/10.1109/TIT.2015.2488659, https://arxiv.org/abs/1411.5822.
- J. I. Kokkala and P. R. J. Östergård, *Further results on the classification of MDS codes*, Advances in Mathematics of Communications **10**(3), 489–498 (2016), https://doi.org/10.3934/amc.2016020, https://arxiv.org/abs/1504.06982 (Table 4, proving nonexistence of $(10, 8^5, 6)_8$ MDS codes and hence $\mathcal{N}(8) = 9$).
- S. Ball, *On sets of vectors of a finite vector space in which every subset of basis size is a basis*, J. Eur. Math. Soc. **14**(3), 733–748 (2012), https://doi.org/10.4171/JEMS/316.
- S. A. Rather, A. Burchardt, W. Bruzda, G. Rajchel-Mieldzioć, A. Lakshminarayan, and K. Życzkowski, *Thirty-six Entangled Officers of Euler: Quantum Solution to a Classically Impossible Problem*, Phys. Rev. Lett. **128**, 080507 (2022), https://doi.org/10.1103/PhysRevLett.128.080507.
- F. Shi, X. Zhang, Q. Zhao, and L. Li, *Complete Existence Classification of Seven-Partite Absolutely Maximally Entangled States* (preprint, August 2, 2026), https://arxiv.org/abs/2608.01011v1.
- Catalog pointer: QIQCOP `op_7a17786328198e24` (https://qiqc-op.com/problem/op_7a17786328198e24/).
- [Review and suggested corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3637#issuecomment-7879695993).

## Preparation

Original proposal and original trajectory prepared with Antigravity. OpenAI GPT-6 via Codex assisted with the literature review, revised statement, mathematics and tests. Revised programs ran on a remote CPU using Python. The original trajectory linked on GitHub covers earlier work. The revision has no complete session export.
