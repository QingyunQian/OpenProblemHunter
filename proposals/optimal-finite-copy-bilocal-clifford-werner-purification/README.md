# Optimal randomized bilocal Clifford acceptance for six Werner pairs to one at fidelity 0.99

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

[Physics Commons #3704](https://github.com/OpenRSI-Foundation/physics-commons/issues/3704) · [Prior version and historical materials](https://github.com/QingyunQian/OpenProblemHunter/tree/b85d3d2d5fbe1720ea7457e39e072bd0425d2d10/proposals/optimal-finite-copy-bilocal-clifford-werner-purification)

## Question

Input six independent Bell-diagonal pairs with probabilities $(9/10,1/30,1/30,1/30)$ in the Bell basis, targeting $\Phi^+$. Determine the maximum overall probability of accepting and outputting one unmeasured pair with conditional fidelity at least $99/100$.

Use the following finite protocol class. In each round apply a Clifford $U$ on Alice's remaining halves and its complex conjugate on Bob's, with local Pauli corrections permitted. Measure both halves of at least one selected pair in Z, compare and publicly record both results, and remove all measured pairs. The next round may depend on the entire record. A leaf can abort, or choose one retained pair, correct it by a known local Pauli and discard the rest. Termination without a measurement is allowed. No ancillary pairs or extra quantum systems are available. Classical shared randomness may select the starting tree and randomize decisions. Fidelity is averaged over accepted leaves, including the classical mixture. If $P$ is acceptance probability and $J$ joint acceptance and target overlap, require $J\ge0.99P$ for $P>0$.

## Results and scope after review

For comparison the earlier QArena snapshot reports approximately 0.773258 for 6 to 1 at 0.99, 0.717142 for 12 to 2 at 0.99 and 0.687421 for 14 to 2 at 0.999. These are reported scores under the source rules. None is a certified threshold for the present class.

In the symmetrized success-map relaxation let $m,r$ be target and residual effects by input weight, $T$ the partial-transpose transform and $K=2^k$ for $k$ output pairs. Impose $m,r\ge0$, $m+r\le1$, $(K+1)Tm+Tr\ge0$, $Tr-(K-1)Tm\ge0$ and **$T(m+r)\le1$** for the failure effect (Rozpędek et al., Program 6). The numerical PPT LP gives 1 for the primary target, approximately 0.998661414 for 14 to 2, and 0.906905371 at the 2-to-1 BBPSSW fidelity target. These floating-point estimates do not certify an optimum.

The starting randomization matters. At 2 to 1 with target 0.91, mix BBPSSW with probability $225/548$ and keeping one input otherwise. BBPSSW has $P=197/225$ and $J=(9/10)^2+(1/30)^2$. The mixture achieves $P=130/137$ at the target, above the fixed-circuit comparison $533/594$ from review.

## Motivation

Conditioning fidelity only on accepted output makes success probability sensitive to which convex combinations of trees are allowed. A fixed instance permits exact rational comparisons.

## Evaluation and reproduction

Give an attaining tree or rational mixture, exact leaf masses and Bell distributions, and a matching global upper certificate. One route is to enumerate the achievable pairs (P,J) via the finite Clifford action modulo phase and prune by certified convex hulls. Randomized selection convexifies the leaf policies. A replayable feasible tree gives only a lower bound. The numerical PPT program and historical scores cannot prove optimality.

Run python3 verify.py in this directory under Python 3.12. See [recorded output](verification_output.txt). Install NumPy and SciPy.

The current checker and scope supersede the previous version. Historical work logs document earlier attempts. A numerical test alone does not establish a new record or resolve the problem.

## Sources

- S. Jansen, K. Goodenough, S. de Bone, D. Gijswijt, and D. Elkouss, *Enumerating all bilocal Clifford distillation protocols through symmetry reduction*, Quantum **6**, 715 (2022), https://doi.org/10.22331/q-2022-05-19-715, https://arxiv.org/abs/2103.03669 (Section 7).
- K. Goodenough, S. de Bone, V. L. Addala, S. Krastanov, S. Jansen, D. Gijswijt, and D. Elkouss, *Near-Term $n$ to $k$ Distillation Protocols Using Graph Codes*, IEEE J. Sel. Areas Commun. **42**, 1830–1849 (2024), https://doi.org/10.1109/JSAC.2024.3380094, https://arxiv.org/abs/2303.11465.
- F. Rozpędek, T. Schiet, L. P. Thinh, D. Elkouss, A. C. Doherty, and S. Wehner, *Optimizing practical entanglement distillation*, Phys. Rev. A **97**, 062333 (2018), https://doi.org/10.1103/PhysRevA.97.062333, https://arxiv.org/abs/1803.10111.
- K. Fang, X. Wang, M. Tomamichel, and R. Duan, *Non-Asymptotic Entanglement Distillation*, IEEE Trans. Inf. Theory **65**, 6454–6465 (2019), https://doi.org/10.1109/TIT.2019.2914688, https://arxiv.org/abs/1706.06221 (Proposition 3).
- E. M. Rains, *A semidefinite program for distillable entanglement*, IEEE Trans. Inf. Theory **47**, 2921–2933 (2001), https://doi.org/10.1109/18.959270, https://arxiv.org/abs/quant-ph/0008047.
- S. Krastanov, V. V. Albert, and L. Jiang, *Optimized Entanglement Purification*, Quantum **3**, 123 (2019), https://doi.org/10.22331/q-2019-02-18-123, https://arxiv.org/abs/1712.09762.
- C. H. Bennett, D. P. DiVincenzo, J. A. Smolin, and W. K. Wootters, *Mixed-state entanglement and quantum error correction*, Phys. Rev. A **54**, 3824 (1996), https://doi.org/10.1103/PhysRevA.54.3824, https://arxiv.org/abs/quant-ph/9604024.
- D. Deutsch, A. Ekert, R. Jozsa, C. Macchiavello, S. Popescu, and A. Sanpera, *Quantum Privacy Amplification and the Security of Quantum Cryptography over Noisy Channels*, Phys. Rev. Lett. **77**, 2818 (1996), https://doi.org/10.1103/PhysRevLett.77.2818.
- R. Laflamme, C. Miquel, J. P. Paz, and W. H. Zurek, *Perfect Quantum Error Correction Code*, Phys. Rev. Lett. **77**, 198 (1996), https://arxiv.org/abs/quant-ph/9602019.
- A. Zang, B. Li, X. Chen, E. Chitambar, et al., *Enhancing Entanglement Purification with Shared Randomness* (2026), https://arxiv.org/abs/2607.21555.
- Historical comparison with QArena `purify` leaderboard (`https://qarena.ai/b/purify`, checked December 2026).
- [Review and suggested corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3704#issuecomment-7881509507).

## Preparation

Original proposal and original trajectory prepared with Antigravity. OpenAI GPT-6 via Codex assisted with the literature review, revised statement, mathematics and tests. Revised programs ran on a remote CPU using Python. The original trajectory linked on GitHub covers earlier work. The revision has no complete session export.
