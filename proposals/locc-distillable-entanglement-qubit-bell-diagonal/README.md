# Exact two-way LOCC distillable entanglement of qubit Bell-diagonal states

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

[Physics Commons #3645](https://github.com/OpenRSI-Foundation/physics-commons/issues/3645) · [Prior version and historical materials](https://github.com/QingyunQian/OpenProblemHunter/tree/ab0502707d2958300adfb1aca5dd7bd7a646140d/proposals/locc-distillable-entanglement-qubit-bell-diagonal)

## Question

Let $\rho_p=\sum_{j=0}^3p_j|\Phi_j\rangle\langle\Phi_j|$ with $\Phi_j$ the four qubit Bell states obtained by Pauli errors on one half of a Bell pair. Determine the asymptotic two-way LOCC distillable entanglement in ebits per copy for all probability vectors $p$, with vanishing error and no additional entanglement. This also determines the two-way entanglement generation capacity of the corresponding teleportation-simulable Pauli channel. The operating class here is LOCC. PC-90189 concerns the PPT relaxation.

As separate partial targets, for **each** of ranks three and four decide whether **there exists** an entangled state of that rank with $D_{\rm LOCC}<D_{\rm PPT}$. A single example at a given rank resolves only that rank's existence question.

## Results and scope after review

The separable region $\max p_j\le1/2$ has zero yield. Rank-two states attain $1-h_2(\max p_j)$. At the isotropic vector $(3/4,1/12,1/12,1/12)$, use the reported LOCC yield **0.0880237** as the reference to beat (Barber–Pirandola, arXiv:2611.33317v2, Table 2). The script's 0.051266 is a calibration protocol. The Hostens et al. comparator is higher at fidelities 0.90 and 0.95 in that table. Eq. (G10) reports $0.18355862\le D_{\rm PPT}<0.188642407$. We withdraw the sharper attribution to #2321. The difference between an achieved LOCC yield and a PPT lower bound does not prove a difference of optimal rates.

## Motivation

The resource restriction matters for achievable entanglement over a noisy link. A strict operational separation needs control of the LOCC optimum.

## Evaluation and reproduction

An exact result needs a protocol and matching unrestricted LOCC converse. To prove strict separation, give a valid LOCC upper bound below a proved PPT lower bound or another direct proof. For a negative answer at a given rank, prove equality throughout that rank. The program checks selected consistency bounds and flags 0.060 and 0.1887 at the specified vector. Passing this numerical comparison cannot verify an exact capacity.

Run python3 verify.py in this directory under Python 3.12. See [recorded output](verification_output.txt). Run python3 regression.py for the review examples. See [regression output](regression.txt).

The current checker and scope supersede the previous version. Historical work logs document earlier attempts. A numerical test alone does not establish a new record or resolve the problem.

## Sources

- C. H. Bennett, G. Brassard, S. Popescu, B. Schumacher, J. A. Smolin, and W. K. Wootters, *Purification of Noisy Entanglement and Faithful Teleportation via Noisy Channels*, Phys. Rev. Lett. **76**, 722–725 (1996), https://doi.org/10.1103/PhysRevLett.76.722, https://arxiv.org/abs/quant-ph/9511027.
- D. Deutsch, A. Ekert, R. Jozsa, C. Macchiavello, S. Popescu, and A. Sanpera, *Quantum Privacy Amplification and the Security of Quantum Cryptography over Noisy Channels*, Phys. Rev. Lett. **77**, 2818–2821 (1996), https://doi.org/10.1103/PhysRevLett.77.2818, https://arxiv.org/abs/quant-ph/9604039.
- C. H. Bennett, D. P. DiVincenzo, J. A. Smolin, and W. K. Wootters, *Mixed-state entanglement and quantum error correction*, Phys. Rev. A **54**, 3824–3851 (1996), https://doi.org/10.1103/PhysRevA.54.3824, https://arxiv.org/abs/quant-ph/9604024.
- E. M. Rains, *Bound on distillable entanglement*, Phys. Rev. A **60**, 179–184 (1999), https://doi.org/10.1103/PhysRevA.60.179, https://arxiv.org/abs/quant-ph/9809082.
- E. M. Rains, *A semidefinite program for distillable entanglement*, IEEE Trans. Inf. Theory **47**, 2921–2933 (2001), https://doi.org/10.1109/18.959270, https://arxiv.org/abs/quant-ph/0008047.
- K. G. H. Vollbrecht and F. Verstraete, *Interpolation of recurrence and hashing entanglement distillation protocols*, Phys. Rev. A **71**, 062325 (2005), https://doi.org/10.1103/PhysRevA.71.062325, https://arxiv.org/abs/quant-ph/0404111.
- E. Hostens, J. Dehaene, and B. De Moor, *Asymptotic adaptive bipartite entanglement-distillation protocol*, Phys. Rev. A **73**, 062337 (2006), https://doi.org/10.1103/PhysRevA.73.062337, https://arxiv.org/abs/quant-ph/0602205.
- S. Pirandola, R. Laurenza, C. Ottaviani, and L. Banchi, *Fundamental limits of repeaterless quantum communications*, Nature Communications **8**, 15043 (2017), https://doi.org/10.1038/ncomms15043, https://arxiv.org/abs/1510.08863.
- D. Abdelhadi, T. Jochym-O'Connor, V. Siddhu, and J. Smolin, *Adaptive channel reshaping for improved entanglement distillation*, Phys. Rev. Research **8**, 013018 (2026), https://doi.org/10.1103/8kdf-37gp, https://arxiv.org/abs/2410.22295.
- M. Barber and S. Pirandola, *Heuristic Lookahead Distillation Protocol Search*, preprint (v2, November 2026), https://arxiv.org/abs/2608.13644.
- L. Lami, *On PPT entanglement distillation*, preprint (v2, December 2026), https://arxiv.org/abs/2610.12454.
- L. Schmitt and D. Sutter, *Distillable entanglement is continuous*, preprint (October 2026), https://arxiv.org/abs/2610.35722.
- M. Barber and S. Pirandola, *When does a noisy Bell pair attain the Rains bound?*, preprint (v2, December 14, 2026), https://arxiv.org/abs/2611.33317v2 (Theorem 1, Corollaries 1–2, Appendices B–D, G).
- Catalog pointer: QIQCOP Zoo record `op_b93eb7197c926d9e` (https://qiqc-op.com/problem/op_b93eb7197c926d9e/).
- [Review and suggested corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3645#issuecomment-7880577588).

## Preparation

Original proposal and original trajectory prepared with Antigravity. OpenAI GPT-6 via Codex assisted with the literature review, revised statement, mathematics and tests. Revised programs ran on a remote CPU using Python. The original trajectory linked on GitHub covers earlier work. The revision has no complete session export.
