# Unassisted quantum capacity of depolarizing channels in every dimension d ≥ 3

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

[Physics Commons #3639](https://github.com/OpenRSI-Foundation/physics-commons/issues/3639) · [Prior version and historical materials](https://github.com/QingyunQian/OpenProblemHunter/tree/3bffc8f19399af01cb432ace598fe3b8eb189112/proposals/quantum-capacity-higher-dimensional-depolarizing)

## Question

For every finite integer $d\ge3$ and all $0\le p\le1$, determine the unassisted entanglement-transmission capacity of $\mathcal D_{d,p}(\rho)=(1-p)\rho+p\operatorname{Tr}(\rho)I/d$ in qubits per use. Include the positivity frontier $p_c(d)=\sup\{p:Q>0\}$. Established exact slices may be invoked directly. The replacement probability is $p$, while total nonidentity Weyl probability is $q=(1-d^{-2})p$. The qubit depolarizing problem is excluded.

## Results and scope after review

Hashing gives $[\log_2 d-h_2(q)-q\log_2(d^2-1)]_+$. Equality is mandatory throughout the theorem-defined Weyl interval $0\le q\le q_H(d)$ of Mao–Fang Corollary 1.3 (root of their Eq. (113)), extended for $d=3,4$ by taking the larger of this and the endpoint in Correia Theorem 1. The precise enclosed/theorem endpoints govern. The rounded replacement number 0.055194343 is not a cutoff. We do not rely on the larger intervals mentioned without derivation in Mao–Fang Remark 6.2. Antidegradability gives zero for $p\ge d/[2(d+1)]$.

Let $p_2(d)$ denote the zero of coherent information from the rank-two maximally mixed input. Bhalerao–Bhatia–Leditzky Sec. 6.5 gives a **numerical** qutrit crossing near 0.2914077. Pirinen Proposition 1 is the comparison to $p_2(d)$ and Table 3A reports qutrit positivity at 0.31500. The separate asymptotic bound $1/2-3/d$ alone is weaker for $3\le d\le319$. Those unpublished comparisons are identified by their source and require checking in any proof relying on them.

## Motivation

Low-noise equalities calibrate the normalization. A block witness of positivity at a point leaves the full rate and zero boundary to be determined.

## Evaluation and reproduction

Give matching asymptotic achievability and converse for the full domain, including the positivity boundary. The numerical program screens selected pointwise bounds, input finiteness, consistency at repeated points, and monotonicity within each supplied dimension. Its conservative inner Weyl cutoffs are 0.05152 and 0.05174 for $d=3,4$ and the rounded-down Table 1 values for $d=5,8,10,100$. Reported threshold comparisons are diagnostics. All remaining theorem endpoints and full-domain coverage require expert review. The regression rejects the rising qutrit table and an above-hashing value at $d=5,p=0.03$.

Run python3 verify.py in this directory under Python 3.12. See [recorded output](verification_output.txt). Run python3 regression.py for the review examples. See [regression output](regression.txt).

The current checker and scope supersede the previous version. Historical work logs document earlier attempts. A numerical test alone does not establish a new record or resolve the problem.

## Sources

- J. Etxezarreta Martinez, A. deMarti iOlius, and P. M. Crespo, *Superadditivity effects of quantum capacity decrease with the dimension for qudit depolarizing channels*, Phys. Rev. A **108**, 032602 (2023), https://doi.org/10.1103/PhysRevA.108.032602, https://arxiv.org/abs/2301.10132 (Section I, Section II Eqs. (3)–(6), Theorem 1, and Corollary 1).
- F. Kianvash, M. Fanizza, and V. Giovannetti, *Bounding the quantum capacity with flagged extensions*, Quantum **6**, 647 (2022), https://doi.org/10.22331/q-2022-02-09-647, https://arxiv.org/abs/2008.02461 (Section 5.4, Propositions 2–3, and Fig. 2).
- I. Devetak, *The Private Classical Capacity and Quantum Capacity of a Quantum Channel*, IEEE Trans. Inf. Theory **51**, 44–55 (2005), https://doi.org/10.1109/TIT.2004.839515.
- N. J. Cerf, *Pauli Cloning of a Quantum Bit*, Phys. Rev. Lett. **84**, 4497–4500 (2000), https://doi.org/10.1103/PhysRevLett.84.4497, and *Asymmetric quantum cloning machines in any dimension*, https://arxiv.org/abs/quant-ph/9805024.
- H. Santhanalakshmi Ganesan, *A two-dimensional-subspace input beats the hashing point of the qudit depolarizing channel: positive single-letter coherent information at $p = 0.2910672$ for $d = 3$* (unrefereed preprint, October 20, 2026), https://doi.org/10.5281/zenodo.23492159 (Theorem 1, Corollary 2, and Proposition 3).
- E. Pirinen, *Unconditional $O(1/d)$ qudit depolarizing quantum capacity thresholds and bosonic limits of phase-covariant Pauli channels* (unrefereed preprint, December 11, 2026), https://doi.org/10.5281/zenodo.25125540 (Concept DOI https://doi.org/10.5281/zenodo.25125539).
- H. Mao and K. Fang, *Quantum capacity of all low-noise channels: exact solution and high orders* (preprint, v2 December 13, 2026), https://arxiv.org/abs/2612.20522v2 (Theorem 1.2 and Corollary 1.3).
- S. Bhalerao, M. Bhatia, and F. Leditzky, *On the capacities of orthogonally covariant quantum channels* (preprint, December 15, 2026), https://arxiv.org/abs/2612.25015v1 (Section 6.5).
- T. Correia, *Weak additivity of coherent information for depolarizing channels in dimensions 2, 3 and 4* (unrefereed preprint, December 16, 2026), https://doi.org/10.5281/zenodo.25260795.
- Catalog pointer: QIQCOP `op_6690dfacb75e8dc0` (https://qiqc-op.com/problem/op_6690dfacb75e8dc0/).
- [Review and suggested corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3639#issuecomment-7879696500).

## Preparation

Original proposal and original trajectory prepared with Antigravity. OpenAI GPT-6 via Codex assisted with the literature review, revised statement, mathematics and tests. Revised programs ran on a remote CPU using Python. The original trajectory linked on GitHub covers earlier work. The revision has no complete session export.
