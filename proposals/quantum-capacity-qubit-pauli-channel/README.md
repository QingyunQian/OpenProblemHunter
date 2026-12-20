# Unassisted quantum capacity on the full qubit Pauli simplex

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

[Physics Commons #3647](https://github.com/OpenRSI-Foundation/physics-commons/issues/3647) · [Prior version and historical materials](https://github.com/QingyunQian/OpenProblemHunter/tree/ab0502707d2958300adfb1aca5dd7bd7a646140d/proposals/quantum-capacity-qubit-pauli-channel)

## Question

Determine $Q(\Lambda_p)$, in qubits per use, for all probability vectors $p=(p_I,p_X,p_Y,p_Z)$ with $\Lambda_p(\rho)=\sum_Pp_P P\rho P$. Allow arbitrary block encoders and decoders, no assistance and vanishing entanglement-transmission error. Include the zero-capacity boundary. Known exact subsets can be cited. The unrestricted general simplex includes but extends the depolarizing and other one-parameter slices.

## Results and scope after review

After moving the largest probability to the identity by a Pauli correction write $q=(q_0,q_1,q_2,q_3)$, permitting arbitrary relabeling of the three axes. By Bhalerao et al., arXiv:2612.22841v1, Appendix A (the two regimes identified in review as Eqs. (193)–(194), displayed as (A1)–(A2) in the PDF), $Q=1-H(q)$ if
$$q_1+q_2+q_3\le0.0444\quad\text{or}\quad 0\le q_3<1/2,\quad q_1+q_2\le(1-2q_3)^8/1100.$$
The latter includes full-support points away from vertices. For a depolarizing total error of 0.04 the exact value is about 0.6943093109. Also impose the rank-at-most-two formula $1-h_2(q_0)$ and zero in the antidegradable region $\sqrt{q_0}\le\sum_{i=1}^3\sqrt{q_i}$. The general optimization beyond these and any other established equalities remains the target.

The biased examples $(.700,.280,.010,.010)$ and $(.684,.300,.008,.008)$ give positive repetition-code witnesses above the maximally mixed hashing rate. The optimized one-use coherent information is not bounded by this comparison. I withdraw the strict-superadditivity attribution for those vectors.

## Motivation

Bias can change the value of degeneracy and the shape of the positivity region. Solving a depolarizing ray does not yield a capacity formula for general biased noise.

## Evaluation and reproduction

Give full asymptotic achievability and a matching converse. The consistency screen compares both hashing regions, the edge and antidegradable equalities, then selected bounds elsewhere. Its regression rejects 0.72 at total depolarizing error 0.04 and tests a full-support near-dephasing point. Passing cannot certify the unknown optimum.

Run python3 verify.py in this directory under Python 3.12. See [recorded output](verification_output.txt). Run python3 regression.py for the review examples. See [regression output](regression.txt).

The current checker and scope supersede the previous version. Historical work logs document earlier attempts. A numerical test alone does not establish a new record or resolve the problem.

## Sources

- C. H. Bennett, D. P. DiVincenzo, J. A. Smolin, and W. K. Wootters, *Mixed-state entanglement and quantum error correction*, Phys. Rev. A **54**, 3824–3851 (1996), https://doi.org/10.1103/PhysRevA.54.3824, https://arxiv.org/abs/quant-ph/9604024.
- D. P. DiVincenzo, P. W. Shor, and J. A. Smolin, *Quantum-channel capacity of very noisy channels*, Phys. Rev. A **57**, 830–839 (1998), https://doi.org/10.1103/PhysRevA.57.830, https://arxiv.org/abs/quant-ph/9706061.
- N. J. Cerf, *Pauli Cloning of a Quantum Bit*, Phys. Rev. Lett. **84**, 4497–4500 (2000), https://doi.org/10.1103/PhysRevLett.84.4497.
- E. M. Rains, *A semidefinite program for distillable entanglement*, IEEE Trans. Inf. Theory **47**, 2921–2933 (2001), https://doi.org/10.1109/18.959270, https://arxiv.org/abs/quant-ph/0008047.
- I. Devetak, *The Private Classical Capacity and Quantum Capacity of a Quantum Channel*, IEEE Trans. Inf. Theory **51**, 44–55 (2005), https://doi.org/10.1109/TIT.2004.839515, https://arxiv.org/abs/quant-ph/0304127 (Proposition 7).
- G. Smith and J. A. Smolin, *Degenerate Quantum Codes for Pauli Channels*, Phys. Rev. Lett. **98**, 030501 (2007), https://doi.org/10.1103/PhysRevLett.98.030501, https://arxiv.org/abs/quant-ph/0604107.
- T. S. Cubitt, M. B. Ruskai, and G. Smith, *The structure of degradable quantum channels*, J. Math. Phys. **49**, 102104 (2008), https://doi.org/10.1063/1.2953685, https://arxiv.org/abs/0802.1360.
- J. M. Renes, F. Dupuis, and R. Renner, *Efficient Polar Coding of Quantum Information*, Phys. Rev. Lett. **109**, 050504 (2012), https://doi.org/10.1103/PhysRevLett.109.050504, https://arxiv.org/abs/1109.3195.
- J. Chen, Z. Ji, D. Kribs, N. Lütkenhaus, and B. Zeng, *Symmetric extension of two-qubit states*, Phys. Rev. A **90**, 032318 (2014), https://doi.org/10.1103/PhysRevA.90.032318, https://arxiv.org/abs/1310.3530.
- J. M. Renes, D. Sutter, F. Dupuis, and R. Renner, *Efficient Quantum Polar Codes Requiring No Preshared Entanglement*, IEEE Trans. Inf. Theory **61**, 6395–6414 (2015), https://doi.org/10.1109/TIT.2015.2468084, https://arxiv.org/abs/1307.1136.
- F. Leditzky, D. Leung, and G. Smith, *Quantum and Private Capacities of Low-Noise Channels*, Phys. Rev. Lett. **120**, 160503 (2018), https://doi.org/10.1103/PhysRevLett.120.160503, https://arxiv.org/abs/1705.04335.
- M. Fanizza, F. Kianvash, and V. Giovannetti, *Quantum Flags and New Bounds on the Quantum Capacity of the Depolarizing Channel*, Phys. Rev. Lett. **125**, 020503 (2020), https://doi.org/10.1103/PhysRevLett.125.020503, https://arxiv.org/abs/1911.01977.
- F. Kianvash, M. Fanizza, and V. Giovannetti, *Bounding the quantum capacity with flagged extensions*, Quantum **6**, 647 (2022), https://doi.org/10.22331/q-2022-02-09-647, https://arxiv.org/abs/2008.02461.
- C. Zhu, C. Zhu, and X. Wang, *Estimate Distillable Entanglement and Quantum Capacity by Squeezing Useless Entanglement*, IEEE J. Sel. Areas Commun. **42**(7), 1850–1860 (2024), https://doi.org/10.1109/JSAC.2024.3380081, https://arxiv.org/abs/2303.07228 (Proposition 9, Theorem 10).
- C. Zhu, H. Mao, K. Fang, and X. Wang, *Geometric Optimization for Quantum Communication*, preprint (2025), https://arxiv.org/abs/2509.15106.
- A. Agarwal, A. R. Kalra, S. Lee, D. Leung, L. Schaeffer, P. Sinha, and G. Smith, *Enhanced Quantum Capacity Thresholds from Symmetry*, preprint (2026), https://arxiv.org/abs/2605.09138.
- T. V. Kondra, R. Brinster, H. Kampermann, D. Bruß, and N. Wyderka, *Sharp Quantum Capacity Thresholds: Exponential Strong Converses for Degradable and Antidegradable Channels*, preprint (August 2026), https://arxiv.org/abs/2608.01308 (Section VI, Eqs. (47)–(51)).
- A. Krohn-Grimberghe, *A certified lower bound on the quantum-capacity threshold of the depolarizing channel*, preprint (v2, August 2026), https://arxiv.org/abs/2608.15870.
- R. G. Ahmed, S. Bhalerao, S. Lee, F. Leditzky, D. Leung, L. Schaeffer, and G. Smith, *A depolarizing choir sings in Gaussian harmony*, preprint (v3, November 2026), https://arxiv.org/abs/2609.39747.
- Y. Yu, *The qubit depolarizing channel has positive quantum capacity whenever its Bloch contraction exceeds 1/sqrt(2)*, Zenodo (unrefereed preprint, December 2026), https://doi.org/10.5281/zenodo.25136214.
- D. Goel, *A Universal Quadratic Criterion and Three-Use Witness Prove Positive Depolarizing Capacity and Dimension-Free Distillation*, Hexagon (unrefereed preprint, December 13, 2026), https://hexagonmath.org/2612.01781v1.
- H. Mao and K. Fang, *Quantum capacity of all low-noise channels: exact solution and high orders*, preprint (v2, December 16, 2026), https://arxiv.org/abs/2612.20522 (Theorem 1.1, Corollary 1.3, Remark 6.2).
- H. Khodaiemehr and C. Feng, *On the Low-Noise Quantum Capacity of the Depolarizing Channel*, preprint (December 15, 2026), https://arxiv.org/abs/2612.27233.
- Catalog pointer: QIQCOP Zoo record `op_43d4aca67bd52554` (https://qiqc-op.com/problem/op_43d4aca67bd52554/).
- Bhalerao et al., [Single-letter quantum capacity of low-noise channels](https://arxiv.org/abs/2612.22841v1), Appendix A.
- [Review and suggested corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3647#issuecomment-7880578700).

## Preparation

Original proposal and original trajectory prepared with Antigravity. OpenAI GPT-6 via Codex assisted with the literature review, revised statement, mathematics and tests. Revised programs ran on a remote CPU using Python. The original trajectory linked on GitHub covers earlier work. The revision has no complete session export.
