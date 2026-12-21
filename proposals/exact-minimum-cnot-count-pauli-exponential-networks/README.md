# Sharp excess CNOT cost of ancilla-free identity parity networks for LABS

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

For $N\ge4$ expand
$$\sum_{h=1}^{N-1}(\sum_{j=1}^{N-h}z_j z_{j+h})^2,\qquad z_i^2=1.$$
Let $S_N\subset\mathbb F_2^N$ consist of the distinct nonempty monomial supports after simplification. A circuit starts with the identity matrix and updates one row by adding another distinct row over $\mathbb F_2$ at unit cost. Require every vector in $S_N$ to appear as some row at some time and the final matrix to be the identity. No ancillary rows or basis changes are permitted. Denote the minimum length by $C_N$. Determine the sharp asymptotic excess, specifically
$$\limsup_{N\to\infty}(C_N-|S_N|)/N,$$
including the possibility of infinity.

## Best known result

All targets are even. A new even row is available at most once per operation. Only odd-plus-odd updates can enlarge the span of all even rows ever seen. Each such update decreases the current number of odd rows by one and must be balanced by an even-to-odd update, which produces no target. Thus $C_N\ge|S_N|+\operatorname{rank}S_N$. The triples $j,j+1,j+2$ produce all pairs at offset two, spanning dimension $N-2$. Each support has even intersection with each index parity class, so this rank is exact. This extends the graphic lower-bound reasoning of Cao et al., Theorems 1.1 and 1.4, beyond two-body terms. Their graphic upper bounds concern edge sets. Li and Guan, Theorem 4, establish NP-completeness of bounded identity and pointed CNOT parity-network decision. Neither general complexity nor full-Clifford, molecular or ordered network synthesis is posed here.

## Why it matters

The parity excess counts the CNOTs spent organizing and restoring a basis beyond the number of independent phase locations. The structured quartic interactions are the main source of uncertainty.

## How an answer can be checked

A solution needs matching asymptotic bounds for the displayed limsup under identity restoration. A construction with excess N+o(N) suffices by the lower bound. A strict improvement beyond coefficient one on a subsequence or a new certified upper bound is partial. Small GL enumerations and circuits allowing non-CNOT basis changes do not establish the limit.

## Sources

- M. Amy, P. Azimzadeh, and M. Mosca, *On the controlled-NOT complexity of controlled-NOT–phase circuits*, Quantum Sci. Technol. **4**, 015002 (2018), https://doi.org/10.1088/2058-9565/aad8ca, https://arxiv.org/abs/1712.01859 (Theorems 2.8, 3.2, 3.4, and Section 3 open problem).
- A. Cowtan, S. Dilkes, R. Duncan, W. Simmons, and S. Sivarajah, *Phase Gadget Synthesis for Shallow Circuits*, EPTCS **318**, 213–228 (2020), https://doi.org/10.4204/EPTCS.318.13, https://arxiv.org/abs/1906.01734.
- A. Cowtan, W. Simmons, and R. Duncan, *A Generic Compilation Strategy for the Unitary Coupled Cluster Ansatz* (2020), https://arxiv.org/abs/2007.10515.
- A. T. Schmitz, N. P. D. Sawaya, S. Johri, and A. Y. Matsuura, *Graph Optimization Perspective for Low-Depth Trotter-Suzuki Decomposition* (2021), https://arxiv.org/abs/2103.08602.
- G. Li, A. Wu, Y. Shi, A. Javadi-Abhari, Y. Ding, and Y. Xie, *Paulihedral: A Generalized Block-Wise Compiler Optimization Framework for Quantum Simulation Kernels*, in *Proc. ASPLOS 2022*, 554–569 (2022), https://doi.org/10.1145/3503222.3507715, https://arxiv.org/abs/2109.03371.
- J. Paykin, A. T. Schmitz, M. Ibrahim, X.-C. Wu, and A. Y. Matsuura, *PCOAST: A Pauli-Based Quantum Circuit Optimization Framework*, in *Proc. IEEE QCE 2023*, 715–726 (2023), https://doi.org/10.1109/QCE57702.2023.00087, https://arxiv.org/abs/2305.10966.
- N. P. D. Sawaya et al., *HamLib: A library of Hamiltonians for benchmarking quantum algorithms and hardware*, Quantum **8**, 1559 (2024), https://doi.org/10.22331/q-2024-12-11-1559, https://arxiv.org/abs/2306.13126.
- R. Shaydulin et al., *Evidence of scaling advantage for the quantum approximate optimization algorithm on a classically intractable problem*, Science Advances **10**, eadm6761 (2024), https://doi.org/10.1126/sciadv.adm6761, https://arxiv.org/abs/2308.02342.
- T. Goubault de Brugière and S. Martiel, *Faster and shorter synthesis of Hamiltonian simulation circuits* (2024), https://arxiv.org/abs/2404.03280.
- L. Vuorenkoski and A. Meijer-van de Griend, *Shortest Path in Pauli Forest — An Algorithm for Decomposing Pauli Exponentials to Quantum Circuits* (May 2026), https://arxiv.org/abs/2605.03545.
- Z. Yang, Y. Han, R. Zhang, D. Ding, J. Chen, Y. Feng, and Y. Xie, *Efficient Compilation for Hamiltonian Simulation via Global Binary Symplectic Form Simplification* (August/October 2026; PPoPP 2027), https://arxiv.org/abs/2608.11579 (Theorem 3.1).
- Live exact-verified benchmark frontier: QArena `pnet` leaderboard (`pn-hamlib-na2`: `4,417` vs Symphony `11,933`; `pn-hub8`: `1,137` vs pytket `2,690`; `pn-labs64`: `21,466` vs $|S| = 21{,}328$, accessed December 19, 2026), https://qarena.ai/b/pnet.
- [Li and Guan](https://arxiv.org/abs/2609.04160v3) and [Cao et al.](https://arxiv.org/abs/2509.10070).

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
