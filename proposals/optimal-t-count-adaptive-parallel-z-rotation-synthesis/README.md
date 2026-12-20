# Sharp worst-angle expected T cost of adaptive single-qubit Z rotations

### Field

Quantum Information & Computation — Fault-Tolerant Quantum Compilation & Unitary Synthesis

### Statement

Let $P_\theta=\mathrm{diag}(1,e^{i\theta})$, with $0\le\theta<2\pi$. For fixed $\theta,\epsilon$ allow almost surely terminating adaptive Clifford+$T$ protocols with clean stabilizer workspace, Pauli measurements, feedforward and classical randomness. Require the unconditional output channel on the data, averaging all branches, to be within full diamond norm $\epsilon$ of conjugation by $P_\theta$. Reset workspace on termination. The catalyst-free case is primary. For a separate catalytic comparison fix one pure $b$-qubit state $B$ independently of angle and accuracy, supplied once at zero cost and returned exactly and uncorrelated on every terminal branch for every input. No other free nonstabilizer resources are allowed.

Define $C_B(\theta,\epsilon)=\inf_{\mathcal P}\sup_\rho\mathbb E_{\mathcal P,\rho}[N_T+N_{T^\dagger}]$, with the infimum over eligible protocols, the supremum over input states (a reference is allowed) and the expectation over all outcomes and random choices. Count all internally prepared resources, retries, corrections and fallback operations. For $B$ empty determine
$$c_B=\limsup_{\epsilon\downarrow0}\frac{\sup_\theta C_B(\theta,\epsilon)}{\log_2(1/\epsilon)}.$$
As a secondary question determine the analogous value for a specified fixed catalyst. This concerns approximate single-qubit rotations, distinct from exact multi-controlled gates.

### Best known result

Gosset, Kothari and Wu, Theorem 1.4 and Section 2.2, give catalyst-free identical rotation synthesis with ancillas in $O(m+\log(1/\epsilon))$ T gates by computing the Hamming weight, synthesizing a diagonal operation jointly and uncomputing. Constant precision rescaling converts operator error to channel error. Hence in the fixed-$m$ small-error limit the worst-angle coefficient is $O(1)$ uniformly in $m$. Parallel scaling is background.

Motlagh and Azad, Theorem 1, give a worst-angle leading lower bound $1/(2^{b+1}\log_2(1+\sqrt2))$ under exact branchwise catalyst return, about 0.39322 without a catalyst. The reported slopes 1.15 (RUS), 0.53 (mixed fallback), 0.327 and 0.290 (catalytic fits) are empirical means. See Bocharov et al. Fig. 5, Kliuchnikov et al. Table 1 and Motlagh–Azad Sec. II and Table 1. They supply no uniform worst-angle upper bound. I withdraw the earlier strict-separation claim.

### Why it matters

Resource estimates for repeated approximate rotations depend on whether the compiler controls all targets or only typical angles.

### How an answer can be checked

An exact coefficient needs matching rigorous asymptotic upper and lower bounds under the same conventions. The upper bound must cover every angle. For a limsup a matching lower bound along a sequence suffices. Strict one-sided improvements or rigorously verified finite records count only as partial progress. The calibration script illustrates finite identities and coefficient arithmetic.

From the pinned Materials directory run `python3 verify.py` with Python 3.12. See `verification_output.txt` for the recorded checks.

### Sources

- D. Motlagh and U. Azad, *Cheaper Clifford+$T$ rotation synthesis with improved catalysts* (Dec 2026), https://arxiv.org/abs/2612.13839v1 (Section II, Table 2, Appendix B Theorem 1).
- V. Kliuchnikov, K. Lauter, R. Minko, A. Paetznick, and C. Petit, *Shorter quantum circuits via single-qubit gate approximation*, Quantum **7**, 1208 (2023), https://doi.org/10.22331/q-2023-12-18-1208, https://arxiv.org/abs/2203.10064.
- M. Beverland, E. Campbell, M. Howard, and V. Kliuchnikov, *Lower bounds on the non-Clifford resources for quantum computations*, Quantum Sci. Technol. **5**, 035009 (2020), https://doi.org/10.1088/2058-9565/ab8963, https://arxiv.org/abs/1904.01124 (Section 5, Appendix A.8 Proposition A.13).
- I. D. Kivlichan, C. Gidney, D. W. Berry, N. Wiebe, J. McClean, W. Sun, Z. Jiang, N. Rubin, A. Fowler, A. Aspuru-Guzik, H. Neven, and R. Babbush, *Improved Fault-Tolerant Quantum Simulation of Condensed-Phase Correlated Electrons via Trotterization*, Quantum **4**, 296 (2020), https://doi.org/10.22331/q-2020-07-16-296, https://arxiv.org/abs/1902.10673.
- C. Gidney, *Halving the cost of quantum addition*, Quantum **2**, 74 (2018), https://doi.org/10.22331/q-2018-06-18-74, https://arxiv.org/abs/1709.06648.
- N. J. Ross and P. Selinger, *Optimal ancilla-free Clifford+T approximation of z-rotations*, Quantum Inf. Comput. **16**, 901–953 (2016), https://doi.org/10.26421/QIC16.11-12-1, https://arxiv.org/abs/1403.2975.
- A. Paetznick and K. M. Svore, *Repeat-Until-Success: Non-deterministic decomposition of single-qubit unitaries*, Quantum Inf. Comput. **14**, 1277–1301 (2014), https://arxiv.org/abs/1311.1074.
- A. Bocharov, M. Roetteler, and K. M. Svore, *Efficient Synthesis of Universal Repeat-Until-Success Quantum Circuits*, Phys. Rev. Lett. **114**, 080502 (2015), https://doi.org/10.1103/PhysRevLett.114.080502, https://arxiv.org/abs/1404.5320.
- A. Bocharov, M. Roetteler, and K. M. Svore, *Efficient synthesis of probabilistic quantum circuits with fallback*, Phys. Rev. A **91**, 052317 (2015), https://doi.org/10.1103/PhysRevA.91.052317, https://arxiv.org/abs/1409.3552.
- E. T. Campbell and J. O'Gorman, *An efficient magic state approach to small angle rotations*, Quantum Sci. Technol. **1**, 015007 (2016), https://doi.org/10.1088/2058-9565/1/1/015007, https://arxiv.org/abs/1603.04230.
- M. B. Hastings, *Turning Gate Synthesis Errors into Incoherent Errors*, Quantum Inf. Comput. **17**, 488–494 (2017), https://arxiv.org/abs/1612.01011.
- E. Campbell, *Shorter gate sequences for quantum computing by mixing unitaries*, Phys. Rev. A **95**, 042306 (2017), https://arxiv.org/abs/1612.02689.
- Live numerical benchmark record: QArena `rotbank` leaderboard (`https://qarena.ai/b/rotbank`, checked December 2026).
- Gosset, Kothari and Wu, [arXiv:2411.04790v3](https://arxiv.org/abs/2411.04790v3), Theorem 1.4 and Section 2.2.
- [Review and mathematical corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3705#issuecomment-7883853371).

### Provenance

Antigravity assisted with the original proposal. OpenAI GPT-6 via Codex assisted with review of the sources, mathematical revisions, code and tests. Checks ran on a remote CPU with Python. The linked trajectory covers the earlier work. No complete session export is available for this revision.

https://github.com/QingyunQian/OpenProblemHunter/blob/b85d3d2d5fbe1720ea7457e39e072bd0425d2d10/proposals/optimal-t-count-adaptive-parallel-z-rotation-synthesis/trace/session_trajectory_redacted.jsonl

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer
