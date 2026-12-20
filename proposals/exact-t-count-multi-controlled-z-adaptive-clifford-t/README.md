# Exact adaptive T cost of multi-controlled Z beyond four qubits

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

[Physics Commons #3701](https://github.com/OpenRSI-Foundation/physics-commons/issues/3701) · [Prior version and historical materials](https://github.com/QingyunQian/OpenProblemHunter/tree/b85d3d2d5fbe1720ea7457e39e072bd0425d2d10/proposals/exact-t-count-multi-controlled-z-adaptive-clifford-t)

## Question

For an integer $N \ge 3$, let $C^{N-1}Z$ denote the $N$-qubit multi-controlled-$Z$ gate acting on computational basis states $|x_0 x_1 \dots x_{N-1}\rangle \in (\mathbb{C}^2)^{\otimes N}$ as
$$C^{N-1}Z |x_0 x_1 \dots x_{N-1}\rangle = (-1)^{x_0 x_1 \cdots x_{N-1}} |x_0 x_1 \dots x_{N-1}\rangle,$$
which is Clifford-equivalent to the $N$-qubit Toffoli gate $\mathrm{Toff}_N = C^{N-1}X$ via Hadamard conjugation on one target qubit.

Consider an **exact adaptive Clifford+$T$ protocol** with $a \ge 0$ clean workspace ancillas (each initialized in $|0\rangle$, with every unmeasured ancilla returned cleanly to $|0\rangle$ at termination) using Clifford gates ($H, S, S^\dagger, X, Z, \mathrm{CX}, \mathrm{CZ}$), non-Clifford $T$ and $T^\dagger$ gates ($T = \operatorname{diag}(1, e^{i\pi/4})$), mid-circuit computational- or Pauli-basis measurements on ancilla qubits, and classically controlled Clifford/$T$ feedback, such that on **every** measurement outcome sequence occurring with nonzero probability, the induced map on the $N$ data qubits is exactly $C^{N-1}Z$ up to a global phase. Let $T^*(N, a)$ denote the minimum **worst-case** (over all occurring measurement branches) number of $T$ and $T^\dagger$ gates required by any such exact protocol using at most $a$ clean ancillas, and define the unconstrained clean-ancilla minimum
$$T^*(N) := \inf_{a \ge 0} T^*(N, a), \qquad c^* := \liminf_{N \to \infty} \frac{T^*(N)}{N}.$$

Determine $T^*(N)$ for $N\ge5$ and the optimal asymptotic slope $c^*$. A sharp scarce-workspace tradeoff is also of interest. Protocols are finite, without non-Clifford advice, catalysts or postselection. Adaptation is allowed. In particular, can one improve the interval $7\le T^*(5)\le10$?

## Results and scope after review

Balada Gaggioli and Mareček, Theorem 4 and Proposition 11, give state-preparation bounds applicable by injecting the T gates and acting on $|+\rangle^{\otimes N}$. This gives at least $N+1$, and with Gidney–Jones settles $T^*(4)=T^*(4,1)=6$. The clean-workspace upper bound is $4N-10$ for $N\ge4$.

Two additional lower-bound steps follow the reviewer's argument. For $N\ge4$ the target has stabilizer nullity $N$ and rational Pauli expectations. Indeed translating the Boolean phase by any nonzero string changes its sign at exactly two points, which is not a linear sign pattern. A nontrivial diagonal Pauli cannot stabilize the full-support state. With $N+1$ T states the stabilizer canonical form would need one parity projection, up to Clifford maps and stabilizer factors. The projector must touch every T input, or an untouched X expectation remains irrational. If a Z occurs along with an X or Y, the latter single-site Pauli still has expectation $1/\sqrt2$. If all factors are X or Y, its expectation becomes $(a\pm a^N)/(1\pm a^{N+1})$ with $a=1/\sqrt2$, irrational for $N\ge4$. For all Z, commuting Pauli strings have an even number of transverse factors. The projected expectations are sums of zero or two signed powers of the same magnitude or a single such term, hence nonzero magnitudes are powers of two. This excludes the target's $1-2^{2-N}$, proving $N+2$.

For the asymptotic bound add stabilizer nullity to the largest negative valuation of a nonzero Pauli expectation in $\mathbb Q(\sqrt2)$, normalizing $v(2)=1$. A T adds at most one nullity and $1/2$ in valuation cost by the Pauli rotation formula. Stabilizer ancillas and Cliffords cost zero. A measurement anticommuting with a stabilizer is Clifford-equivalent on each branch. For one commuting with all stabilizers and adding a generator, choose an occurring sign with $v(1\pm r)\le1$ since the two denominators sum to 2, where $r$ is the measured expectation. The valuation cost rises by at most one, offset by the nullity decrease. Deterministic steps cost nothing. The worst case includes this selected branch. The target costs at least $N+(N-2)$, giving
$$T^*(N,a)\ge\max\{N+2,\lceil4(N-1)/3\rceil\}\quad(N\ge4),\qquad 4/3\le c^*\le4.$$

Mazumder Thm. 4 and Appendix C.2, Thm. 18 concern mixtures of measurement-free exact Boolean-oracle branches with arbitrary clean ancillas. Their $t(k)$ is a unitary-model optimum. No equivalence for adaptive or ancilla-free minima is assumed.

## Motivation

The exact branchwise cost controls resource accounting for coherent predicates. A randomized approximate oracle can obey a different resource law.

## Evaluation and reproduction

For every record $r$ verify the unnormalized linear map $K_r=\alpha_r U_N$ on all basis inputs with one input-independent complex scalar per record, clean live workspace, $\sum_r|\alpha_r|^2=1$, and the T cost on every nonzero branch. Use exact cyclotomic arithmetic or a proof. An optimum needs a matching lower bound over arbitrary allowed adaptation. The current script checks only bound arithmetic. Prior floating-point comparisons and leaderboard inputs are calibrations.

Run python3 verify.py in this directory under Python 3.12. See [recorded output](verification_output.txt).

The current checker and scope supersede the previous version. Historical work logs document earlier attempts. A numerical test alone does not establish a new record or resolve the problem.

## Sources

- M. Beverland, E. Campbell, M. Howard, and V. Kliuchnikov, *Lower bounds on the non-Clifford resources for quantum computations*, Quantum Sci. Technol. **5**, 035009 (2020), https://doi.org/10.1088/2058-9565/ab8963, https://arxiv.org/abs/1904.01124 (Propositions 4.1–4.2, Section 6.1 Lemma 6.6, Section 7 Open Problem 4).
- C. Gidney and N. C. Jones, *A CCCZ gate performed with 6 T gates* (2021), https://arxiv.org/abs/2106.11513.
- A. R. Mazumder, *Ancilla-free randomized Toffoli gates and the T-count of Boolean oracles* (2026), https://arxiv.org/abs/2610.38189 (Theorem 4, Section 4 Discussion and open problems).
- D. Gosset, R. Kothari, and C. Zhang, *Multi-qubit Toffoli with exponentially fewer T gates* (2025), https://arxiv.org/abs/2510.07223.
- T. Khattar and C. Gidney, *Rise of conditionally clean ancillae for efficient quantum circuit constructions* (2024/2025), https://arxiv.org/abs/2407.17966 (Sections 5.1–5.2, Section 8).
- K. M. Nakanishi and S. Todo, *Systematic construction of multi-controlled Pauli gate decompositions with optimal $T$-count* (2024), https://arxiv.org/abs/2410.00910.
- J. Jiang and X. Wang, *Lower bound for the T count via unitary stabilizer nullity*, Phys. Rev. Applied **19**, 034052 (2023), https://doi.org/10.1103/PhysRevApplied.19.034052, https://arxiv.org/abs/2103.09999.
- C. Gidney, *Halving the cost of quantum addition*, Quantum **2**, 74 (2018), https://doi.org/10.22331/q-2018-06-18-74, https://arxiv.org/abs/1709.06648.
- C. Jones, *Low-overhead constructions for the fault-tolerant Toffoli gate*, Phys. Rev. A **87**, 022328 (2013), https://doi.org/10.1103/PhysRevA.87.022328, https://arxiv.org/abs/1212.5069.
- D. Maslov, *Advantages of using relative-phase Toffoli gates with an application to multiple control Toffoli optimization*, Phys. Rev. A **93**, 022311 (2016), https://doi.org/10.1103/PhysRevA.93.022311, https://arxiv.org/abs/1508.03273.
- D. Gosset, V. Kliuchnikov, M. Mosca, and V. Russo, *An algorithm for the T-count* (2013), https://arxiv.org/abs/1308.4134.
- A. Barenco, C. H. Bennett, R. Cleve, D. P. DiVincenzo, N. Margolus, P. Shor, T. Sleator, J. A. Smolin, and H. Weinfurter, *Elementary gates for quantum computation*, Phys. Rev. A **52**, 3457 (1995), https://doi.org/10.1103/PhysRevA.52.3457, https://arxiv.org/abs/quant-ph/9503016.
- A. Kole, M. Assaad, T. Schnittka, and R. Drechsler, *Adaptive Clifford+T Decomposition of Large Toffoli Gates with One Clean Ancilla* (2026), https://arxiv.org/abs/2605.18169.
- Historical comparison with QArena `mcz` leaderboard (`https://qarena.ai/b/mcz`, checked December 2026).
- Balada Gaggioli and Mareček, [The limits of magic-state distillation](https://arxiv.org/abs/2610.31115v1), Theorem 4 and Proposition 11.
- [Review and suggested corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3701#issuecomment-7882872008).

## Preparation

Original proposal and original trajectory prepared with Antigravity. OpenAI GPT-6 via Codex assisted with the literature review, revised statement, mathematics and tests. Revised programs ran on a remote CPU using Python. The original trajectory linked on GitHub covers earlier work. The revision has no complete session export.
