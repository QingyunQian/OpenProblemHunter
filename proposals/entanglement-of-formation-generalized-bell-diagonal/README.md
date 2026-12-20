# Exact single-copy entanglement of formation on the Weyl–Bell simplex

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

[Physics Commons #3616](https://github.com/OpenRSI-Foundation/physics-commons/issues/3616) · [Prior version and historical materials](https://github.com/QingyunQian/OpenProblemHunter/tree/194856a46b13381ce094ef847a002d6bb2d56df7/proposals/entanglement-of-formation-generalized-bell-diagonal)

## Question

For each $d\ge3$ take $|\Phi_{ab}\rangle=(I\otimes X^aZ^b)d^{-1/2}\sum_j|jj\rangle$, where $X$ is cyclic shift and $Z|j\rangle=e^{2\pi i j/d}|j\rangle$. For all probability arrays $p$ evaluate the single-copy convex roof
$$E_F(\rho_p)=\min_{\rho_p=\sum_j w_j|\psi_j\rangle\langle\psi_j|}\sum_j w_j S(\operatorname{Tr}_B|\psi_j\rangle\langle\psi_j|),\qquad \rho_p=\sum_{ab}p_{ab}|\Phi_{ab}\rangle\langle\Phi_{ab}|.$$
The entropy is in bits. An exact formula or constructive evaluation with an attaining ensemble and matching lower bound suffices. Computing the phase minimum $\epsilon_d(p)$ for a pure superposition with amplitudes $\sqrt{p_{ab}}e^{i\theta_{ab}}$ everywhere is **optional**. The Weyl twirl leads to its lower convex envelope.

## Results and scope after review

The two-qubit and isotropic formulas are known. At the isotropic qutrit point $F=17/18$ the pure-state overlap constraint gives the Terhal–Vollbrecht lower bound $1.4188772$ on the phase minimum. The convex roof there is $\log_2 3+3(F-1)=1.4182958$.

All rank-two qutrit Weyl edges are equivalent by Weyl and Clifford relabeling to weights $t,1-t$ on the identity and clock. For $a=\sqrt{t(1-t)}$ the phase minimum is the Shannon entropy of $((1-2a)/3,(1+a)/3,(1+a)/3)$. Indeed the three probabilities are $(1+2a\cos(\theta+2\pi j/3))/3$. Their sum and sum of squares are fixed. The entropy increases with their product because its derivative with respect to the product is minus the second divided difference of the concave logarithm, up to a positive factor. The minimum product occurs at $\cos(3\theta)=-1$. The edge roof joins the central arc to endpoint tangents at $t_*\simeq0.088205$ and $1-t_*$. At $0.7/0.3$ the result is about $1.155553$ bits. These are established benchmarks, not proposed open cases.

Another known slice is $p_{00}=F$, $p_{01}=p_{02}=(1-F)/2$ with other entries zero, for $F\ge1/3$. Isotropic twirling gives the lower bound. Permuting the Schmidt amplitudes of the aligned optimizing vectors in the maximally correlated subspace and mixing on the linear segment attains it. See Hellmund, Eqs. (35), (48)–(50).

## Motivation

The issue is the convex roof for general distributions beyond the known symmetry slices. It does not ask for regularized entanglement cost.

## Evaluation and reproduction

Check the ensemble average, its entropy cost and the matching global lower certificate. Lower affine supports must apply to arbitrary pure states. The script computes the edge tangency and isotropic calibration numerically. It makes no global certification.

Run python3 verify.py in this directory under Python 3.12. See [recorded output](verification_output.txt).

The current checker and scope supersede the previous version. Historical work logs document earlier attempts. A numerical test alone does not establish a new record or resolve the problem.

## Sources

- K. G. H. Vollbrecht and R. F. Werner, *Entanglement measures under symmetry*, Phys. Rev. A **64**, 062307 (2001), https://doi.org/10.1103/PhysRevA.64.062307, https://arxiv.org/abs/quant-ph/0010095 (Sections II–III, Example 6).
- B. M. Terhal and K. G. H. Vollbrecht, *Entanglement of Formation for Isotropic States*, Phys. Rev. Lett. **85**, 2625–2628 (2000), https://doi.org/10.1103/PhysRevLett.85.2625, https://arxiv.org/abs/quant-ph/0005062 (Lemmas 1–2, Theorem 1).
- W. K. Wootters, *Entanglement of Formation of an Arbitrary State of Two Qubits*, Phys. Rev. Lett. **80**, 2245–2248 (1998), https://doi.org/10.1103/PhysRevLett.80.2245, https://arxiv.org/abs/quant-ph/9709029.
- K. Chen, S. Albeverio, and S.-M. Fei, *Entanglement of Formation of Bipartite Quantum States*, Phys. Rev. Lett. **95**, 210501 (2005), https://doi.org/10.1103/PhysRevLett.95.210501, https://arxiv.org/abs/quant-ph/0511155.
- S.-M. Fei and X. Li-Jost, *$R$ function related to entanglement of formation*, Phys. Rev. A **73**, 024302 (2006), https://doi.org/10.1103/PhysRevA.73.024302, https://arxiv.org/abs/quant-ph/0602137.
- B. Baumgartner, B. C. Hiesmayr, and H. Narnhofer, *State space for two qutrits has a phase space structure in its core*, Phys. Rev. A **74**, 032327 (2006), https://doi.org/10.1103/PhysRevA.74.032327.
- B. Baumgartner, B. C. Hiesmayr, and H. Narnhofer, *A special simplex in the state space for entangled qudits*, J. Phys. A: Math. Theor. **40**, 7919–7938 (2007), https://doi.org/10.1088/1751-8113/40/28/S03, https://arxiv.org/abs/quant-ph/0610100.
- C. Popp and B. C. Hiesmayr, *Comparing bound entanglement of bell diagonal pairs of qutrits and ququarts*, Scientific Reports **13**, 2037 (2023), https://doi.org/10.1038/s41598-023-29211-w, https://arxiv.org/abs/2209.15267.
- K. Fang, *Entanglement cost of quantum depolarization* (preprint, v2 December 13, 2026), https://arxiv.org/abs/2610.00187.
- G. Adesso and K. Fang, *Entanglement cost of all qubit-qudit states* (preprint, December 16, 2026), https://arxiv.org/abs/2612.26557.
- Catalog pointer: QIQCOP `op_a3a8680c50800797`, https://qiqc-op.com/problem/op_a3a8680c50800797/.
- Hellmund, [arXiv:1206.6269](https://arxiv.org/abs/1206.6269).
- [Review and suggested corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3616#issuecomment-7879695491).

## Preparation

Original proposal and original trajectory prepared with Antigravity. OpenAI GPT-6 via Codex assisted with the literature review, revised statement, mathematics and tests. Revised programs ran on a remote CPU using Python. The original trajectory linked on GitHub covers earlier work. The revision has no complete session export.
