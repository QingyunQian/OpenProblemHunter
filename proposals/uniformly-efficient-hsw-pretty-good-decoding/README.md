# Uniform HSW pretty-good decoding at inverse-square average accuracy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

[Physics Commons #3523](https://github.com/OpenRSI-Foundation/physics-commons/issues/3523) · [Prior version and historical materials](https://github.com/QingyunQian/OpenProblemHunter/tree/70352d2413e362f283101c02509e6f00ac1bbc05/proposals/uniformly-efficient-hsw-pretty-good-decoding)

## Question

Fix a finite memoryless classical–quantum output ensemble $(p_x,\rho_x)$ arising from an efficiently preparable input ensemble and an efficient channel. Assume fixed finite dimensions, finite descriptions of the data, and efficient preparation of purifications. Put $\bar\rho=\sum p_x\rho_x$, $H_c=\sum p_x S(\rho_x)$ and $\chi=S(\bar\rho)-H_c>0$ in bits. Fix a rational $0<R<\chi$ and rational $0<\delta<(\chi-R)/4$.

For codewords $x^n(m)$, $1\le m\le M_n$ with $\log_2 M_n/n\to R$, put $\rho_m=\bigotimes_i\rho_{x_i(m)}$. Use **weak entropy typicality** for both spectral projectors. For $P$ keep the positive eigenvalues $\lambda$ of $\bar\rho^{\otimes n}$ with $|-\log_2(\lambda)/n-S(\bar\rho)|\le\delta$. For $P_m$ keep the positive eigenvalues of $\rho_m$ with $|-\log_2(\lambda)/n-H_c|\le\delta$. The conditional center is the ensemble average, with one joint window for the product. Include whole eigenspaces at equality. Let $\Gamma_m=P P_m P$, $G=\sum_m\Gamma_m$, $\Lambda_m=G^{-1/2}\Gamma_m G^{-1/2}$ using the support inverse and $\Lambda_0=I-\Pi_{\rm supp(G)}$.

For every such instance, is there a uniform succinct code family with vanishing average ideal decoding error and a uniform decoder of cost polynomial in $n,\log M_n$ achieving, for all sufficiently large $n$,
$$ (2M_n)^{-1}\sum_{m=1}^{M_n}\sum_{j=0}^{M_n}|\operatorname{Tr}[(\tilde\Lambda_j-\Lambda_j)\rho_m]|\le n^{-2}? $$
Charge coherent symbol lookup, output purification and controlled block encoding of the $\Gamma_m$ (upper-left block with clean auxiliary input and output), their inverses and synthesis to the same total cost. These are to be constructed uniformly along with the code, without an exponential advice table. Their implementation errors count against the final tolerance. The target measurement itself uses the exact windows above.

## Results and scope after review

HSW random coding gives achievability information-theoretically. The operator sum has exponentially many terms in general. A procedure polynomial in their number or in a potentially exponential inverse singular value does not give the required cost. Under this on-code metric, an efficient decoder and the ideal PGM both having average error at most $1/(2n^2)$ suffice by comparison with the point mass on the true message. Thus the precision requirement does not force a worst-case operator approximation.

## Motivation

This asks whether the typical-projector decoder can be implemented on its intended ensemble with efficient code access. The distinction between access cost and measurement error matters for actual communication.

## Evaluation and reproduction

An affirmative answer must establish all the uniformity, cost, rate and average-error conditions for every fixed instance. A negative answer must exhibit an instance and exclude every such code/decoder family at the same $n^{-2}$ accuracy on the transmitted ensemble, even if an alternative POVM matches the target there. Hardness at exponentially small error or failure of one code is insufficient. The finite diagonal example only tests the projector convention and normalization.

Run python3 verify.py in this directory under Python 3.12. See [recorded output](verification_output.txt). Install NumPy.

The current checker and scope supersede the previous version. Historical work logs document earlier attempts. A numerical test alone does not establish a new record or resolve the problem.

## Sources

- M. M. Wilde, *Quantum Information Theory*, 2nd ed., Cambridge University Press (2017), Section 20.3 (especially Section 20.3.1), https://doi.org/10.1017/9781316809976, https://arxiv.org/abs/1106.1445.
- A. Gilyén, S. Lloyd, I. Marvian, Y. Quek, and M. M. Wilde, *Quantum Algorithm for Petz Recovery Channels and Pretty Good Measurements*, Phys. Rev. Lett. **128**, 220502 (2022), https://doi.org/10.1103/PhysRevLett.128.220502, https://arxiv.org/abs/2006.16924v2 (Theorem 1, Eqs. (11) & (21), and "Lower bounds").
- B. K. Behera, A. C. Granda Arango, G. Sergioli, and R. Giuntini, *Robust Pretty Good Measurement via Hybrid Classical-Quantum Pseudoinverse Approximation and Circuit-Level Realization* (2026), https://arxiv.org/abs/2606.13150v1.
- P. Hausladen and W. K. Wootters, *A 'Pretty Good' Measurement for Distinguishing Quantum States*, J. Mod. Opt. **41**, 2385–2390 (1994), https://doi.org/10.1080/09500349414552221.
- B. Schumacher and M. D. Westmoreland, *Sending classical information via noisy quantum channels*, Phys. Rev. A **56**, 131–138 (1997), https://doi.org/10.1103/PhysRevA.56.131.
- A. S. Holevo, *The capacity of the quantum channel with general signal states*, IEEE Trans. Inf. Theory **44**, 269–273 (1998), https://doi.org/10.1109/18.651037.
- M. Hayashi and H. Nagaoka, *General formulas for capacity of classical-quantum channels*, IEEE Trans. Inf. Theory **49**, 1753–1768 (2003), https://doi.org/10.1109/TIT.2003.813556.
- H. Barnum and E. Knill, *Reversing quantum dynamics with near-optimal quantum and classical fidelity*, J. Math. Phys. **43**, 2097–2106 (2002), https://doi.org/10.1063/1.1459754.
- M. M. Wilde and S. Guha, *Polar Codes for Classical-Quantum Channels*, IEEE Trans. Inf. Theory **59**, 1175–1187 (2013), https://doi.org/10.1109/TIT.2012.2218792.
- M. M. Wilde, *Quantum simultaneous decoding via pretty-good measurements of tilted states* (2026), https://arxiv.org/abs/2610.15955v1.
- B. Li, G. Zheng, and L. Jiang, *Advancing the Theory of Pretty Good Quantum Operations* (2026), https://arxiv.org/abs/2611.31207v1.
- A. Mandal, N. Shutty, H. D. Pfister, and S. P. Jordan, *Affine Filtering Measurements and Their Applications to Quantum Decoding* (2026), https://arxiv.org/abs/2606.07852v2.
- Catalog pointer: QIQCOP `op_2c9c3abb0983004c` (https://qiqc-op.com/problem/op_2c9c3abb0983004c/).
- [Review and suggested corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3523#issuecomment-7873749271).

## Preparation

Original proposal and original trajectory prepared with Antigravity. OpenAI GPT-6 via Codex assisted with the literature review, revised statement, mathematics and tests. Revised programs ran on a remote CPU using Python. The original trajectory linked on GitHub covers earlier work. The revision has no complete session export.
