# How few live ancillas can attain the optimal unrestricted CNOT count for two-flag parity measurement?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

Consider measuring a weight-$w$ Pauli-$Z$ parity check $P = Z^{\otimes w}$ ($w \ge 4$) on $w$ data qubits using an ancilla-assisted Clifford circuit with all-to-all connectivity built from:
- ancilla resets in $|0\rangle$ (`RZ`) and $|+\rangle$ (`RX`),
- two-qubit CNOT gates (`CX`) between any two distinct live wires,
- destructive single-qubit $Z$- and $X$-basis ancilla measurements (`MZ`, `MX`; measured ancillas may be reset and reused),

with no measurements or resets on data qubits, no classically conditioned gates, and no postselection. One designated measurement bit is the **syndrome** $s \in \{0, 1\}$, and all remaining measurement bits are **flags**.

Under the standard circuit-level depolarizing fault model of Chamberland and Beverland (*Quantum* **2**, 53, 2018; `arXiv:1708.02246`)—where each `CX` fault applies one of the $15$ non-identity two-qubit Paulis immediately after the gate, each `RZ` (`RX`) fault applies $X$ ($Z$) after preparation, each `MZ`/`MX` fault flips the readout bit, and idle wires are noiseless—a circuit is a **$t$-flag circuit** for $P = Z^{\otimes w}$ if:
1. *(Exact noiseless projective measurement)* With $0$ faults, every flag outputs $0$ deterministically and the circuit implements the exact projective measurement $\rho \mapsto \Pi_s \rho \Pi_s$, $\Pi_s := (I + (-1)^s P)/2$.
2. *($t$-flag hook-error protection)* For every $v \in \{1, \dots, t\}$ faults occurring at $v$ distinct operations, whenever all flag bits read $0$, the residual Pauli error $E$ left on the $w$ data qubits satisfies
   $$\min\!\bigl(\operatorname{wt}(E),\; \operatorname{wt}(E \cdot P)\bigr) \le v,$$
   where $\operatorname{wt}(\cdot)$ counts the number of data qubits acted on non-trivially ($X, Y,$ or $Z$).

Let $C_{\min}(w, t)$ denote the minimum number of CNOT gates over all $t$-flag circuits measuring $Z^{\otimes w}$ (and $C_{\min}(w, t; a)$ when restricted to at most $a$ ancilla wires, with wire reuse permitted). For $t = 1$, a single flag interval bracketing the middle data CNOTs (Chao and Reichardt, *Phys. Rev. Lett.* **121**, 050502, 2018; Chamberland and Beverland, 2018) achieves $C_{\min}(w, 1) = w + 2$ for every $w \ge 4$, so the asymptotic CNOT-per-data-qubit ratio is $\lim_{w \to \infty} C_{\min}(w, 1)/w = 1$. For $t = 2$ (needed for distance-$5$ error correction and high-weight color/qLDPC checks), Chamberland and Beverland (2018, Section 5) explicitly posed finding optimal general constructions of $t$-flag circuits using minimal flag qubits and CNOT gates.

For each $w\ge6$ let $a_*(w)$ be the **minimum peak number of live ancillary wires**, including the collector and flags, among feasible circuits of exactly $w+2\lceil w/6\rceil+2$ CNOTs. A reset starts a lifetime on an inactive wire and a destructive measurement ends it. A physical wire may be reused after its flag is recorded. Require the minimum over the full stated model, permitting data-coupled flags. Determine $a_*(w)$ as a function of w, with $w=16$ the first requested finite instance. This is a space question at fixed cost.

## Best known result

The unrestricted count is taken as settled under the stated fault model. The review's marked cubic-graph construction and cut lower bound give $C_{\min}(w,2)=w+2\lceil w/6\rceil+2$ for $w\ge6$ and limiting ratio $4/3$. See SpiderCat Theorem 5.4, Proposition 5.4 and Lemma 5.2 for the related cat-state bounds. Forlivesi and Amaro §III, Fig. 2 and Table 2 already use data-coupled flag gadgets including a four-flag construction for 15–16 targets. The relevant comparison here is the induced syndrome measurement, including the collector, every flag readout and its fault propagation. The Verified 18- and 24-CNOT examples at weights 12 and 16 witness feasibility, including the four-wire upper bound at 16. No priority is claimed for using data-coupled flags.

For comparison a single-collector interval witness applies all data CNOTs into the same syndrome target in some order. A flag prepared in plus controls exactly two CNOTs into that target after a and b data gates, $0\le a<b\le w$, then is measured in X. At equal positions the calibration closes before opening, in list order within each type. Its examples give upper bounds in that subset. The consecutive-data obstruction in the script does not prove optimality over general circuits.

## Why it matters

The unrestricted gate count does not specify how many flag lifetimes must coexist. This matters when a device can reset a wire and store its result classically.

## How an answer can be checked

For each claimed minimum give the gate list, an explicit live-wire schedule, the noiseless instrument and all accepted one- and two-fault checks, plus a lower bound on simultaneous ancillas covering arbitrary allowed gate orders and reuse. The verifier only tests witnesses. If using fresh wire labels, supply the lifetime coloring that realizes the claimed space.

## Sources

- R. Chao and B. W. Reichardt, *Quantum Error Correction with Only Two Extra Qubits*, Phys. Rev. Lett. **121**, 050502 (2018), https://doi.org/10.1103/PhysRevLett.121.050502, https://arxiv.org/abs/1705.02329.
- C. Chamberland and M. E. Beverland, *Flag fault-tolerant error correction with arbitrary distance codes*, Quantum **2**, 53 (2018), https://doi.org/10.22331/q-2018-02-08-53, https://arxiv.org/abs/1708.02246 (Section 3.3, Section 5 Conclusion, and Appendix C).
- R. Chao and B. W. Reichardt, *Flag Fault-Tolerant Error Correction for any Stabilizer Code*, PRX Quantum **1**, 010302 (2020), https://doi.org/10.1103/PRXQuantum.1.010302, https://arxiv.org/abs/1912.09549.
- T. Tansuwannont, C. Chamberland, and D. Leung, *Flag fault-tolerant error correction, measurement, and quantum computation for cyclic Calderbank–Shor–Steane codes*, Phys. Rev. A **101**, 012342 (2020), https://doi.org/10.1103/PhysRevA.101.012342, https://arxiv.org/abs/1803.09758.
- B. W. Reichardt, *Fault-tolerant quantum error correction for Steane's seven-qubit color code with few or no extra qubits*, Quantum Sci. Technol. **6**, 015007 (2020), https://doi.org/10.1088/2058-9565/abc6f4, https://arxiv.org/abs/1804.06995.
- Live verification benchmark record: QArena `flagcheck` board (`z08-t2-a4`, `z12-t2-a5`, `z16-t2-a5`), https://qarena.ai/b/flagcheck/ (verified December 19, 2026: best known $2$-flag CNOT counts $14, 18, 24$ for $w = 8, 12, 16$).
- [SpiderCat](https://arxiv.org/abs/2603.05391) and [Forlivesi and Amaro](https://arxiv.org/abs/2508.14200v2). The unrestricted count is credited to the construction and matching cut argument communicated in the review of this issue.

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
