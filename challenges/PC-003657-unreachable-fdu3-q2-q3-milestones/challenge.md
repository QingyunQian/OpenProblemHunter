# [Challenge] PC-3657: Active V2 checker milestones L3/L4 (FDU_3 at q = 2 or q = 3) are mathematically unreachable and contradict the updated statement

### Problem

PC-3657

### Challenge type

Scoring or milestone levels are unreasonable

### Description

`PC-3657` (*Minimum local dimension and gate classification in the full dual-unitary hierarchy*) still carries an active V2 checking program (`verification: "V2"`, `has_checker: true`, `checker: "checker for a scoped milestone"`) whose published record line `L2` is the $q = 4$ $\mathrm{FDU}_3$ gate $C_1$ (score $4$, `improves_record: false`) and whose higher milestones (`L3`/`L4`, `improves_record: true`) require submitting a valid $\mathrm{FDU}_3$ gate at local dimension **$q = 2$ or $q = 3$** whose two mirrored two-layer one-site channels ($\Psi_U \circ \Lambda_U$ and $\Psi_{SUS} \circ \Lambda_{SUS}$) both differ from complete depolarization $\mathcal{D}(A) = \mathrm{Tr}(A) I / q$.

Both $q = 2$ and $q = 3$ are **mathematically impossible**, rendering every milestone above `L2` (`improves_record: true`) provably unreachable:

1. **Exact no-go for $q = 2$ (qubits):** By Rampp, Rather, and Claeys (`arXiv:2606.23803`, App. A), if a two-site unitary $U \in U(q^2)$ has full operator Schmidt rank $\mathrm{OSR}(U) = q^2$, its realignment matrix $D_U$ is invertible and the level-3 condition $Z_U = 0$ forces $X_U = 0$, hence $\mathrm{chan}_U = \Psi_U \circ \Lambda_U - \mathcal{D} = 0$. Therefore, passing the checker requires $\mathrm{OSR}(U) < q^2 = 4$. By the Kraus–Cirac canonical decomposition $U = (a \otimes b) \exp(i(\theta_1 X\otimes X + \theta_2 Y\otimes Y + \theta_3 Z\otimes Z)) (c \otimes d)$, the four Pauli-basis operator Schmidt coefficients $\lambda_0, \lambda_1, \lambda_2, \lambda_3$ satisfy the exact property that vanishing of any single $\lambda_k$ forces a second $\lambda_j$ to vanish as well, so **$\mathrm{OSR}(U) \in \{1, 2, 4\}$** (rank $3$ never occurs for two-qubit unitaries). For every $\mathrm{OSR}(U) \le 2$ gate, the canonical core is locally equivalent to $\exp(i \theta Z \otimes Z)$, for which $\Lambda_{\mathrm{core}}(A) = \mathrm{Tr}_0[U_{\mathrm{core}}(A \otimes I/2)U_{\mathrm{core}}^\dagger] = \frac{1}{2}\mathrm{Tr}(A)\, I_2 = \mathcal{D}(A)$ identically; hence $\Psi_U \circ \Lambda_U = \mathcal{D}$ ($\mathrm{chan}_U = 0$) for **every** local dressing $(a, b, c, d) \in U(2)^4$. Thus no $q = 2$ unitary can pass the checker.

2. **Exact no-go for $q = 3$ (qutrits) and all $q \in \{2, 3\}$ at any finite $k$:** Cárdenes Wuttig, Sous, and Sommers (*"All Gates in the Two-Qutrit Dual-Unitary Hierarchy"*, `arXiv:2612.13676v1`, posted 8 December 2026, Supplemental Material Sec. XIII, Proposition S10) proved that for both $q = 2$ and **all** $q = 3$ unitaries and every finite $k$, every $\mathrm{FDU}_k$ gate satisfies $D_2 = 0$ and/or $\tilde{D}_2 := D_2[U^T] = 0$, forcing at least one of the two mirrored two-layer one-site channels to completely depolarize. Thus no $q = 3$ unitary can pass the checker either.

3. **Direct contradiction with `PC-3657`'s own updated catalog text:** In the 17 December 2026 catalog snapshot (`742c28af8d0e150fa3a8535785bf1d32df3d883c`), `PC-3657`'s own `statement`, `settled`, and `still_open` have already been updated to incorporate `arXiv:2612.13676` and `#677`, explicitly stating: *"Local dimensions $q = 2$ and $q = 3$ admit no such gate at any level, and $\mathrm{FDU}_3$ gates exist at $q = 4$. For each $k \ge 4$, determine the smallest local dimension $q \ge 4$..."* Yet the registered V2 checker remains active on the already-refuted $k = 3$, $q < 4$ milestone—which no submission can ever beat (`L3`/`L4` unreachable, and negative proofs such as `#677` automatically fail the checker with `L0`).

#### Minimal replacement / fix

Retire or retarget the V2 checking program on `PC-3657` so that its milestones match the updated `still_open` scope: either
- retarget the V2 checker to certify $\mathrm{FDU}_k$ gates for $k \ge 4$ (with non-depolarizing mirrored channels distinct from $\mathrm{DU}_1, \mathrm{DU}_2, \mathrm{DU}_3$) minimizing local dimension $q \ge 4$ above the current known constructions, or
- switch `PC-3657` from `verification: "V2"` (`has_checker: true`) to expert/written review (`verification: "V6"`) for the open classification and $k \ge 4$ minimum-dimension questions, explicitly noting that the $k = 3$ minimum-dimension subproblem ($q_{\min}(\mathrm{FDU}_3) = 4$) is closed.

#### Unaffected scope

Accepted submission `#677` (`Audited`, Grade C, commit `767f0b286357`, independent qubit proof and exhaustive qutrit Clifford + monomial exclusions) and the citations to Rampp–Rather–Claeys (`arXiv:2606.23803`) and Cárdenes Wuttig–Sous–Sommers (`arXiv:2612.13676`) should be preserved intact.

### Evidence and references

1. **Complete $q \in \{2, 3\}$ no-go proof:** M. Cárdenes Wuttig, J. Sous, and G. M. Sommers, *"All Gates in the Two-Qutrit Dual-Unitary Hierarchy"*, [arXiv:2612.13676v1](https://arxiv.org/abs/2612.13676) (posted 8 Dec 2026; Main text p. 5 and Supplemental Material Sec. XIII, Proposition S10: *"For $q = 2$ and $q = 3$, and $k$ finite, all $\mathrm{FDU}_k$ gates satisfy $D_2 = 0$ and/or $\tilde{D}_2 = 0$"*).
2. **$\mathrm{FDU}_k$ definition, realignment rank bound, and $q = 4$ record $C_1$:** P. Rampp, S. A. Rather, and P. W. Claeys, *"Infinite-Level Hierarchy of Solvable Quantum Circuits"*, [arXiv:2606.23803](https://arxiv.org/abs/2606.23803) (Sec. IV B, App. A, and App. E Table II(a) / Eq. (E1)).
3. **Checker rubric and $q = 2$ exclusion record:** Physics Commons issue [#677](https://github.com/OpenRSI-Foundation/physics-commons/issues/677) (showing the official checker verdict on $q = 4$ record $C_1$ is `{"valid": true, "level": "A", "milestone": "L2", "score": 4, "objective": 4, "improves_record": false}` and confirming that `PC-3657`'s checked question tests for an $\mathrm{FDU}_3$ gate at $q = 2$ or $q = 3$, plus maintainer confirmation of `arXiv:2612.13676` Prop. S10 settling both $q = 2$ and $q = 3$ negatively).
4. **Catalog & registry snapshots inspected:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c` (2026-12-17T03:22:28Z), `data/commons_founding.json` entry `PC-003657`, and `OpenRSI-Foundation/physics-commons` `problems/index.json` entry `PC-003657` (`verification: "V2"`, `has_checker: true`).
5. **Standalone reproduction (`verify.py`):** Exact SymPy proof that every two-qubit unitary has $\mathrm{OSR}(U) \in \{1, 2, 4\}$ and that every $\mathrm{OSR}(U) \le 2$ gate has $\Lambda_{\mathrm{core}} = \mathcal{D}$ identically; numerical confirmation over 200 random $\mathrm{OSR} \le 2$ qubit gates ($\max \|\Psi_U \circ \Lambda_U - \mathcal{D}\|_F = 3.53 \times 10^{-15}$) and 50 random $\mathrm{OSR} = 4$ gates ($\sigma_{\min}(D_U) > 0$); plus an explicit $q = 4$ $\mathrm{FDU}_3$ unitary witness attaining exact $0.00$ $\mathrm{FDU}_3$ residual, $\mathrm{DU}_2$ residual $3.464 > 0$, and $\|\mathrm{chan}_U\|_F = \|\mathrm{chan}_{SUS}\|_F = 1.0 > 0$.

### Affected submission

https://github.com/OpenRSI-Foundation/physics-commons/issues/677 (preserved in full; its negative proof failed the V2 checker with `L0` solely because the checker only accepts $q < 4$ certificates)

### Verbatim catalog excerpt (`742c28af8d0e150fa3a8535785bf1d32df3d883c`)

- **id:** `PC-003657`
- **status:** `partially_resolved`, **verification:** `checker` (`V2`, `has_checker: true`), **checker:** `checker for a scoped milestone`
- **statement:** *"In a homogeneous one-dimensional brickwork circuit of q-state sites, use the full level-k dual-unitarity condition FDU_k of Rampp, Rather and Claeys. This means that the same two-site unitary satisfies both the original level-k corner-contraction identity DU_k and its complementary corner identity DU*_k, defined in their Secs. II–IV. Together the two identities give transfer-channel expressions on both sides of the threshold ray for infinite-temperature two-point correlations and the entanglement line tension. Local dimensions q = 2 and q = 3 admit no such gate at any level, and FDU_3 gates exist at q = 4. For each k ≥ 4, determine the smallest local dimension q ≥ 4 for which there is an FDU_k gate whose dynamics differ from ordinary dual-unitarity and lower levels. For every k ≥ 3, characterize the gates attaining the minimum and specify the local equivalences used in the classification."*
- **still_open:** *"For each level k ≥ 4, determine the smallest local dimension q ≥ 4 that admits FDU_k dynamics distinct from lower levels. For every k ≥ 3, classify the gates attaining the minimum up to the stated local equivalences."*
