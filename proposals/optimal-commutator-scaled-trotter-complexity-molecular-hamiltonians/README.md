# Can frozen v2 Fe4S4 simulation use fewer than one billion certified rotations?

### Field

Quantum Information & Computation — Quantum Simulation & Product-Formula Complexity

### Statement

**Primary question.** Does an admissible ordered CSA decomposition for the frozen v2 cell trot-fe4s4-36o exist with certified score strictly below $10^9$ rotations? Completion means deciding this single inequality, either with a passing witness or a universal exclusion over admissible files. No global minimizer is required. All other cells are comparison cases.

**Fixed inputs.** Use QArena `chemtrotter` verifier **v2, 13 December 2026**, including its instance pins and validation rules. For ID `i` the authoritative input is `instances/chemtrotter/i.json` and the unique compressed FCIDUMP in `instances/sciup/` selected by its `fcidump_ref` (path, name, byte length and full SHA-256). Require the verifier's instance-field and file checks. The abbreviated SHA-256 labels below identify the public rows only. Changing orbitals, re-exporting integrals or substituting a molecule of the same name changes the input.

| ID | Spatial orbitals | Spin populations | Fragment cap | FCIDUMP label |
|---|---:|---:|---:|---|
| `trot-fe2s2-20o` | 20 | 15,15 | 320 | `95d8786a…6f2df9` |
| `trot-fe4s4-36o` | 36 | 27,27 | 768 | `0b840102…9e01ce` |
| `trot-femoco-54o` | 54 | 27,27 | 1600 | `8890968d…0707474` |
| `trot-ru-xviii-56o` | 56 | 32,32 | 1700 | `c2157bf9…5c0b3b` |
| `trot-p450-58o` | 58 | 34,29 | 1800 | `139fe5f7…7b4686e` |

All norms below are operator norms on the **entire** $\eta$-electron sector, $\eta$ the sum of the spin populations. With $N$ spatial orbitals, $E_{pq}=\sum_\sigma a^\dagger_{p\sigma}a_{q\sigma}$ and $\hat N=\sum_p E_{pp}$, use
$$H=E_{\rm core} I+\sum_{pq}(h_{pq}-\tfrac12\sum_r g_{prrq})E_{pq}+\tfrac12\sum_{pqrs}g_{pqrs}E_{pq}E_{rs}.$$
Choose a real scalar $s_1$ and symmetric $O$. Subtract $(s_1 I+\sum O_{pq}E_{pq})(\hat N-\eta I)$ to get $H_{\rm eff}$ with core $E'_{\rm core}=E_{\rm core}+\eta s_1$. This preserves the sector Hamiltonian.

**Admissible files.** Follow the v2 UTF-8 JSON schema (32 MiB maximum, unique keys, top-level `instance,s1,O,fragments`). Use $1\le M\le M_{\max}$ ordered nonempty fragments with keys `Q,s,K,alpha,beta`. Within each fragment set
$$U=S(QI-K)(QI+K)^{-1},\quad \tilde n_j=\sum_{pq}U_{pj}U_{qj}E_{pq},\quad H_m=\alpha^\top\tilde n+\tfrac12\tilde n^\top\beta\tilde n.$$
Here $S$ is diagonal with signs $\pm1$, $1\le Q\le2^{40}$ integral and $K$ skew integral with entries of magnitude at most $2^{60}$. Supply the nonzero matrix by dense or sparse strict upper triangle, or use `null` with $Q=1$ for zero. Coefficients use plain decimal strings with at most 18 fractional digits and magnitude at most $10^6$. Use sparse upper-triangle $O$, sparse $\alpha$ and symmetric $\beta$ given by sparse or dense upper triangle or $wgg^\top$ (DF, nonzero $w,g$, same cap on entries of the resulting matrix). Sparse entries are nonzero with unique indices. Pure one-body fragments are allowed.

**Certification.** For $H_{\rm sim}=\sum_m H_m$ write $\Delta=H_{\rm eff}-E'_{\rm core}I-H_{\rm sim}$ with product-form tensors $(T,V)$. Use the v2 enclosure of $\epsilon_{\rm rec}=\min(B_F,B_K)\ge\min_c\|\Delta-cI\|$. Put $v=2\eta-(\eta\bmod 2)-\eta^2/N$, $C=\eta(N+2-\eta/2)$. Then
$$B_F(T,V)=\sqrt v\|T-\mathrm{Tr}(T)I/N\|_F+\tfrac12 C\|V\|_F.$$
$B_K$ is the v2 projected Ky Fan bound. Remove the normalized identity direction of the compressed symmetric two-body matrix, absorb cross terms into the one-body operator and discard the scalar. Add to the resulting one-body spectral half-range
$$\tfrac14\left[v\sum_{k=1}^q(\lambda_k^++\lambda_k^-)+f(\lambda_{q+1}^++\lambda_{q+1}^-)\right],$$
where the two lists are descending positive and absolute negative eigenvalues of the projected matrix, zero-padded, and $C-\eta^2/N=qv+f$ with $0\le f<v$.

For $B_a=\sum_{b>a}H_b$ use the v2 coefficient
$$A=\alpha_2^{\rm cert}=\sum_{a<M}\left(\frac{h(B_a)}6+\frac{h(H_a)}{12}\right)B_1(H_a,B_a).$$
Here $h(H_a)$ takes the smaller of the box and ray half-range bounds. For each tail take the smaller of the sum of fragment bounds and $B_F$ applied to the tail. $B_1$ bounds $\|[H_a,B_a]\|$ using the v2 two-index pair-range procedure, with occupation differences in the fragment basis, mean-field subtraction, the smaller of the one-norm and Casimir two-norm estimates per residual sum, and the skew one-body contribution. The exact definitions, rounding margins, input checks and resource limits in `verifiers/chemtrotter.py` v2 govern Question 1. These coefficients follow by bounding an outer commutator by twice the spectral half-range times the inner norm.

Use the symmetric product $S_2(\tau)$ with half steps $1,\ldots,M-1$, full step $M$, then the half steps in reverse. In atomic units with $\hbar=1$, measure propagation error modulo global phase. Duhamel's inequality and telescoping give
$$\min_\theta\|e^{-itH}-e^{i\theta}S_2(t/r)^r\|\le |t|\epsilon_{\rm rec}+A|t|^3/r^2.$$
At $t=1$ use **dimensionless** $\delta=0.0016$. Require $|t|\epsilon_{\rm rec}<\delta$ and take
$$r=\max\left(1,\left\lceil\sqrt{\frac{A|t|^3}{\delta-|t|\epsilon_{\rm rec}}}\right\rceil\right).$$
Use lower and upper interval endpoints separately. The lower residual reaching the budget rejects the file. A straddled budget or unequal integer ceilings is undecided. Only a certified integer with an accepted v2 verdict qualifies.

**Score.** Let $k$ be the size of the union of nonzero $\alpha$ indices and both endpoints of nonzero $\beta$ entries. For $g=kN-k(k+1)/2$, take $C_G=0$ for `K=null` and $C_G=2\min\{N(N-1)/2,2g\}$ otherwise. Count the prescribed $Z$ and $ZZ$ layers by
$$C_m=C_G+4\#\{i<j:\beta_{ij}\ne0\}+\#\{i:\beta_{ii}\ne0\}+2\#\{i:\alpha_i\ne0\}.$$
Use exact zeros. In particular each nonzero linear coefficient contributes two single-qubit $Z$ rotations. Score $R=r(2\sum_m C_m-C_M)$ without fusion across steps.

**Optional analytic extension (does not resolve the primary question).** Give a polynomial-time, rigorously checkable bound $A'$ for ordered number-conserving CSA/DF sums of the displayed form (polynomial in orbitals, fragment count, input bit length and requested precision). It must certify
$$\|e^{-itH_{\rm sim}}-S_2(t/r)^r\|_{\mathcal H_\eta}\le A' |t|^3/r^2\quad (0<|t|\le1,\ r\in\mathbb N_{>0}).$$
Demonstrate $A'\le A/2$ for at least one explicitly supplied v2-accepted decomposition of Fe4S4 with $R\le7\times10^9$ or FeMoco with $R\le1.6\times10^{11}$, requiring $A>0$ and a nonzero commutator. Compare to the same ordered fragments, shift and full sector, using an upper enclosure for $A'$ and a lower enclosure for $A$. Keep reconstruction error separate. The score caps constrain the comparison to competitive decompositions. An analytic improvement by itself does not change the v2 leaderboard score.

### Best known result

Childs et al., Proposition 10, supplies the nested-commutator bound underlying the reference. Historical QArena scores recorded on 19 December 2026 were 6,099,693,712 for Fe4S4 and 151,177,468,671 for FeMoco. The FeMoco number is solely the historical v1 score of submission #10. There is no assertion of acceptance or score preservation under v2. Only a fresh v2 run is admissible as evidence for an extension. No optimality or current-record claim is intended. Morgan et al. examined long-time errors for Hartree–Fock initial states. Reported factors of $10^2$–$10^4$ in such comparisons cannot be assumed for the full-sector operator norm or this time window. The factor two above is a proposed test.

### Why it matters

Rotations per step and a certified number of steps can favor different decompositions. Fixing the integrals, particle sector, scoring rules and time makes it possible to distinguish a better circuit from a sharper error certificate.

### How an answer can be checked

Supply the file, full FCIDUMP digest, v2 verifier identity, enclosures, step count and cost breakdown. Replay in the official bundle with `python3 -I verifiers/run_one.py chemtrotter CELL FILE.json`. For a negative answer prove that every admissible file scores at least the threshold. For the optional extension include the proof, complexity analysis and a reproducible interval comparison. A search failure cannot rule out a feasible file.

The accompanying checks use rational examples for orthogonality, support, signed times and exact ceiling boundaries. The bundle download requires a verified QArena account. This proposal uses the published instance references and rules. No compressed molecular data were downloaded or redistributed, and no molecular score was independently replayed.

From the pinned Materials directory run `python3 verify.py` with Python 3.12. See `verification_output.txt` for the recorded checks.

### Sources

- I. D. Kivlichan, J. McClean, N. Wiebe, C. Gidney, A. Aspuru-Guzik, G. K.-L. Chan, and R. Babbush, *Quantum Simulation of Electronic Structure with Linear Depth and Connectivity*, Phys. Rev. Lett. **120**, 110501 (2018), https://doi.org/10.1103/PhysRevLett.120.110501, https://arxiv.org/abs/1711.04789.
- I. D. Kivlichan, C. Gidney, D. W. Berry, N. Wiebe, J. McClean, W. Sun, Z. Jiang, N. Rubin, A. Fowler, A. Aspuru-Guzik, H. Neven, and R. Babbush, *Improved Fault-Tolerant Quantum Simulation of Condensed-Phase Correlated Electrons via Trotterization*, Quantum **4**, 296 (2020), https://doi.org/10.22331/q-2020-07-16-296, https://arxiv.org/abs/1902.10673.
- A. M. Childs, Y. Su, M. C. Tran, N. Wiebe, and S. Zhu, *Theory of Trotter Error with Commutator Scaling*, Phys. Rev. X **11**, 011020 (2021), https://doi.org/10.1103/PhysRevX.11.011020, https://arxiv.org/abs/1912.08854 (Proposition 10, Theorem 11, Section 6).
- Y. Su, H.-Y. Huang, and E. T. Campbell, *Nearly tight Trotterization of interacting electrons*, Quantum **5**, 495 (2021), https://doi.org/10.22331/q-2021-07-05-495, https://arxiv.org/abs/2012.09194.
- T.-C. Yen and A. F. Izmaylov, *Cartan sub-algebra approach to efficient measurements of quantum observables*, PRX Quantum **2**, 040320 (2021), https://doi.org/10.1103/PRXQuantum.2.040320, https://arxiv.org/abs/2007.01234.
- S. Choi, I. Loaiza, and A. F. Izmaylov, *Fluid fermionic fragments for optimizing quantum measurements of electronic Hamiltonians in the variational quantum eigensolver*, Quantum **7**, 889 (2023), https://doi.org/10.22331/q-2023-01-03-889, https://arxiv.org/abs/2208.14490.
- L. A. Martínez-Martínez, T.-C. Yen, and A. F. Izmaylov, *Assessment of various Hamiltonian partitionings for the electronic structure problem on a quantum computer using the Trotter approximation*, Quantum **7**, 1086 (2023), https://doi.org/10.22331/q-2023-08-16-1086, https://arxiv.org/abs/2210.10189.
- I. Loaiza and A. F. Izmaylov, *Block-Invariant Symmetry Shift: Preprocessing technique for second-quantized Hamiltonians to improve their decompositions to Linear Combination of Unitaries*, J. Chem. Theory Comput. **19**, 8201–8217 (2023), https://doi.org/10.1021/acs.jctc.3c00912, https://arxiv.org/abs/2304.13772.
- S. G. Mehendale, L. A. Martínez-Martínez, P. D. Kamath, and A. F. Izmaylov, *Estimating Trotter Approximation Errors to Optimize Hamiltonian Partitioning for Lower Eigenvalue Errors* (2023), https://arxiv.org/abs/2312.13282.
- O. Oumarou, M. Scheurer, R. M. Parrish, E. G. Hohenstein, and C. Gogolin, *Accelerating Quantum Computations of Chemistry Through Regularized Compressed Double Factorization*, Quantum **8**, 1371 (2024), https://doi.org/10.22331/q-2024-06-13-1371, https://arxiv.org/abs/2212.07957.
- E. Leal-Sánchez, F. Vain, J.-K. Ha, and R. J. MacDonell, *Symmetry conservation with Trotterization and Quantum Phase Estimation* (2026), https://arxiv.org/abs/2607.01560.
- J. Morgan, S. Aktar, A. Jayakumar, and S. Eidenbenz, *Prediction of Trotter Errors in Long-Time Molecular Hamiltonian Simulation via Spectral Analysis* (2026), https://arxiv.org/abs/2612.19465.
- Benchmark active-space molecular integral datasets: Zenodo 17066718 (supplement to Low et al., *Phys. Rev. X* **15**, 041016, 2025), https://doi.org/10.5281/zenodo.17066718; Zenodo 4769113 (supplement to von Burg et al., *Phys. Rev. Research* **3**, 033055, 2021), https://doi.org/10.5281/zenodo.4769113.
- Historical scores: QArena `chemtrotter` leaderboard (`[4Fe-4S]`: `6,099,693,712`; FeMoco (v1 only) `151,177,468,671`; `[2Fe-2S]`: `92,818,912`, accessed December 19, 2026), https://qarena.ai/b/chemtrotter.
- [Frozen instance IDs and rules](https://qarena.ai/b/chemtrotter) and [verifier version history, v2](https://qarena.ai/b/chemtrotter/verifier#v2).
- [Earlier small-sector experiments](https://github.com/QingyunQian/OpenProblemHunter/tree/b3f74e202da0d26050ffe214ad47f9ee33a50eb5/proposals/optimal-commutator-scaled-trotter-complexity-molecular-hamiltonians). The scoring conventions above supersede the original calibration.
- [Review and mathematical corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3745#issuecomment-7890257032).

### Provenance

Antigravity assisted with the original proposal. OpenAI GPT-6 via Codex assisted with review of the sources, mathematical revisions, code and tests. Checks ran on a remote CPU with Python. The linked trajectory covers the earlier work. No complete session export is available for this revision.

https://github.com/QingyunQian/OpenProblemHunter/blob/b3f74e202da0d26050ffe214ad47f9ee33a50eb5/proposals/optimal-commutator-scaled-trotter-complexity-molecular-hamiltonians/trace/session_trajectory_redacted.jsonl

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer
