# Uniform HSW pretty-good decoding at inverse-square average accuracy

### Field

Quantum Information & Computation — Quantum Algorithms & Quantum Information Theory

### Statement

Fix a finite memoryless classical–quantum output ensemble $(p_x,\rho_x)$ arising from an efficiently preparable input ensemble and an efficient channel. Assume fixed finite dimensions, finite descriptions of the data, and efficient preparation of purifications. Put $\bar\rho=\sum p_x\rho_x$, $H_c=\sum p_x S(\rho_x)$ and $\chi=S(\bar\rho)-H_c>0$ in bits. Fix a rational $0<R<\chi$ and rational $0<\delta<(\chi-R)/4$.

For codewords $x^n(m)$, $1\le m\le M_n$ with $\log_2 M_n/n\to R$, put $\rho_m=\bigotimes_i\rho_{x_i(m)}$. Use **weak entropy typicality** for both spectral projectors. For $P$ keep the positive eigenvalues $\lambda$ of $\bar\rho^{\otimes n}$ with $|-\log_2(\lambda)/n-S(\bar\rho)|\le\delta$. For $P_m$ keep the positive eigenvalues of $\rho_m$ with $|-\log_2(\lambda)/n-H_c|\le\delta$. The conditional center is the ensemble average, with one joint window for the product. Include whole eigenspaces at equality. Let $\Gamma_m=P P_m P$, $G=\sum_m\Gamma_m$, $\Lambda_m=G^{-1/2}\Gamma_m G^{-1/2}$ using the support inverse and $\Lambda_0=I-\Pi_{\rm supp(G)}$.

For every such instance, is there a uniform succinct code family with vanishing average ideal decoding error and a uniform decoder of cost polynomial in $n,\log M_n$ achieving, for all sufficiently large $n$,
$$ (2M_n)^{-1}\sum_{m=1}^{M_n}\sum_{j=0}^{M_n}|\operatorname{Tr}[(\tilde\Lambda_j-\Lambda_j)\rho_m]|\le n^{-2}? $$

**Input promise.** The fixed finite description includes the probabilities, diagonalizing bases, eigenvalues and support flags for each single-letter state and their average. Complex algebraic entries may be given by polynomials and isolating boxes. In addition require a finite deterministic polynomial-time comparison routine for each of the two windows above, given the nonnegative multiplicities of the positive single-letter eigenvalues (total $n$ in unary). It must decide both inclusive inequalities exactly, even on a tie. This is a promise on the fixed description. Polynomial-time numerical approximability of individual logarithms alone would not resolve a tie. Rational probabilities and positive rational eigenvalues, for instance, let one clear the fixed denominators of the entropy coefficients and compare products of integer powers exactly. No access to a many-letter spectral oracle is granted.

**Uniformity and access.** One deterministic classical polynomial-time constructor for the fixed instance, given $1^n$, outputs $M_n$, a reversible symbol lookup circuit on $(m,i)$, controlled output purification, a controlled encoding and the decoder, all of polynomial size over Clifford+$T$ with computational measurements and feedforward in the decoder. No random search at setup or nonuniform advice. The first three access circuits are compulsory even if the decoder uses a different POVM. Symbol lookup is exact on valid inputs. Purification uses the product of the specified single-letter spectral purifications (eigenvector with its basis index) to Euclidean error $n^{-4}$ uniformly as an isometry on the message register with clean workspace. Require a unitary controlled by $m$ with normalization one and
$$\left\| (I\otimes\langle 0^a|)U_n(I\otimes|0^a\rangle)-\sum_{m=1}^{M_n}|m\rangle\langle m|\otimes\Gamma_m \right\|_{\mathrm{op}}\le n^{-4}$$
on the valid message subspace, taking the auxiliary register last. Use separate clean flags for the three projectors, so that the clean block is the ordered product. The promises allow reversible type tests in the corresponding product bases with basis synthesis error budgeted across all letters. Charge all gates, controls, inverse calls and synthesis. The TV test uses the actual decoder including its implementation errors against the exact ideal PGM.

### Best known result

HSW random coding gives achievability information-theoretically. The operator sum has exponentially many terms in general. A procedure polynomial in their number or in a potentially exponential inverse singular value does not give the required cost. Under this on-code metric, an efficient decoder and the ideal PGM both having average error at most $1/(2n^2)$ suffice by comparison with the point mass on the true message. Thus the precision requirement does not force a worst-case operator approximation.

### Why it matters

This asks whether the typical-projector decoder can be implemented on its intended ensemble with efficient code access. The distinction between access cost and measurement error matters for actual communication.

### How an answer can be checked

An affirmative answer must establish all the uniformity, cost, rate and average-error conditions for every fixed instance. A negative answer must exhibit an instance and exclude every such code/decoder family at the same $n^{-2}$ accuracy on the transmitted ensemble, even if an alternative POVM matches the target there. Hardness at exponentially small error or failure of one code is insufficient. The finite diagonal example only tests the projector convention and normalization.

 Additional tests cover both inclusive ties and the clean block of a noncommuting projector product.

From the pinned Materials directory run `python3 verify.py` with Python 3.12 and NumPy. See `verification_output.txt` for the recorded checks.

### Sources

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

- [Review and mathematical corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3523#issuecomment-7886909764).

### Provenance

Antigravity assisted with the original proposal. OpenAI GPT-6 via Codex assisted with review of the sources, mathematical revisions, code and tests. Checks ran on a remote CPU with Python. The linked trajectory covers the earlier work. No complete session export is available for this revision.

https://github.com/QingyunQian/OpenProblemHunter/blob/70352d2413e362f283101c02509e6f00ac1bbc05/proposals/uniformly-efficient-hsw-pretty-good-decoding/trace/session_trajectory_redacted.jsonl

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer
