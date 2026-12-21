# How few live ancillas suffice for two-flag parity measurement at a fixed CNOT budget?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

Consider measuring a weight-$w$ Pauli-$Z$ parity check $P = Z^{\otimes w}$ ($w \ge 6$) on $w$ data qubits using an ancilla-assisted Clifford circuit with all-to-all connectivity built from:
- ancilla resets in $|0\rangle$ (`RZ`) and $|+\rangle$ (`RX`),
- two-qubit CNOT gates (`CX`) between any two distinct live wires,
- destructive single-qubit $Z$- and $X$-basis ancilla measurements (`MZ`, `MX`; measured ancillas may be reset and reused),

with no measurements or resets on data qubits, no classically conditioned gates, and no postselection. One designated measurement bit is the **syndrome** $s \in \{0, 1\}$, and all remaining measurement bits are **flags**.

Under the standard circuit-level depolarizing fault model of Chamberland and Beverland (*Quantum* **2**, 53, 2018; `arXiv:1708.02246`)—where each `CX` fault applies one of the $15$ non-identity two-qubit Paulis immediately after the gate, each `RZ` (`RX`) fault applies $X$ ($Z$) after preparation, each `MZ`/`MX` fault flips the readout bit, and idle wires are noiseless—a circuit is a **$t$-flag circuit** for $P = Z^{\otimes w}$ if:
1. *(Exact noiseless projective measurement)* With $0$ faults, every flag outputs $0$ deterministically and the circuit implements the exact projective measurement $\rho \mapsto \Pi_s \rho \Pi_s$, $\Pi_s := (I + (-1)^s P)/2$.
2. *($t$-flag hook-error protection)* For every $v \in \{1, \dots, t\}$ faults occurring at $v$ distinct operations, whenever all flag bits read $0$, the residual Pauli error $E$ left on the $w$ data qubits satisfies
   $$\min\!\bigl(\operatorname{wt}(E),\; \operatorname{wt}(E \cdot P)\bigr) \le v,$$
   where $\operatorname{wt}(\cdot)$ counts the number of data qubits acted on non-trivially ($X, Y,$ or $Z$).

**Fixed budget.** Set $t=2$. For each integer $w\ge6$ stipulate exactly
$$
B(w)=w+2\lceil w/6\rceil+2
$$
CNOTs. This is a constraint defining the problem. No optimality of $B(w)$ over circuits with an unrestricted supply of ancillary wires is assumed or requested.

Let $a_B(w)$ be the least possible peak number of simultaneously live ancillary wires among circuits meeting this exact budget and the two-flag conditions above. Include the syndrome collector, every live flag and any other live ancillary workspace. A reset starts a lifetime on an inactive wire and a destructive measurement ends it. Require all ancillary lifetimes to end. A wire may be reused after its outcome is stored classically. Data-coupled flags are allowed. Set $a_B(w)=+\infty$ if no circuit meets the budget.

Determine $a_B(w)$ for general $w$. The first requested finite instance is $a_B(16)$, with exactly 24 CNOTs. Here “two-flag” refers to protection through two faults and does not prescribe the number of flag bits.

## Best known result

For the stipulated budget the data-coupled circuits by lyratng (QArena flagcheck, entries 19 and 20, reproduced with attribution in verify.py) give $a_B(12)\le4$ at 18 CNOTs and $a_B(16)\le4$ at 24 CNOTs. The weight-16 schedule records four flag outcomes but reuses a measured wire. Its peak, including the syndrome wire, is four. The companion program checks both schedules, including their exact gate counts and live-wire peaks.

SpiderCat (Theorem 5.4, Proposition 5.4 and Lemma 5.2) studies related cat-state preparation bounds. Forlivesi and Amaro (§III, Fig. 2 and Table 2) already use data-coupled flags, with four flags for 15–16 targets in the two-fault row. Their flag count alone does not determine the peak number of wires for this parity instrument under the stipulated budget. No priority is claimed for data-coupled flags.

For comparison, in the single-collector interval family every data CNOT targets the collector. Each plus-prepared flag controls two CNOTs into that collector and is then measured in X. At equal data positions the supplied schedules close intervals before opening others. Their obstruction for three consecutive data gates is specific to that family. Examples at other gate counts in the calibration are controls only.

## Why it matters

The question isolates the qubit cost of a prescribed entangling-gate budget. A device can record a measurement result and reset the wire while other flags are still live.

## How an answer can be checked

For a finite answer exhibit a gate list or constructive family using exactly $B(w)$ CNOTs, the live-wire schedule, the ideal measurement instrument, and verification of every unflagged one- and two-fault event. Give a matching lower bound on peak live ancillas for arbitrary allowed circuits at that same budget, including data-coupled flags and wire reuse. If lifetimes use fresh labels, give a coloring by physical wires. An infinite answer requires excluding all circuits at the stipulated count. A witness alone is an upper bound.

## Sources

- R. Chao and B. W. Reichardt, *Quantum Error Correction with Only Two Extra Qubits*, Phys. Rev. Lett. **121**, 050502 (2018), https://doi.org/10.1103/PhysRevLett.121.050502, https://arxiv.org/abs/1705.02329.
- C. Chamberland and M. E. Beverland, *Flag fault-tolerant error correction with arbitrary distance codes*, Quantum **2**, 53 (2018), https://doi.org/10.22331/q-2018-02-08-53, https://arxiv.org/abs/1708.02246 (Section 3.3, Section 5 Conclusion, and Appendix C).
- R. Chao and B. W. Reichardt, *Flag Fault-Tolerant Error Correction for any Stabilizer Code*, PRX Quantum **1**, 010302 (2020), https://doi.org/10.1103/PRXQuantum.1.010302, https://arxiv.org/abs/1912.09549.
- T. Tansuwannont, C. Chamberland, and D. Leung, *Flag fault-tolerant error correction, measurement, and quantum computation for cyclic Calderbank–Shor–Steane codes*, Phys. Rev. A **101**, 012342 (2020), https://doi.org/10.1103/PhysRevA.101.012342, https://arxiv.org/abs/1803.09758.
- B. W. Reichardt, *Fault-tolerant quantum error correction for Steane's seven-qubit color code with few or no extra qubits*, Quantum Sci. Technol. **6**, 015007 (2020), https://doi.org/10.1088/2058-9565/abc6f4, https://arxiv.org/abs/1804.06995.
- [QArena flagcheck](https://qarena.ai/b/flagcheck/), circuit examples by lyratng, entries 19 and 20 (CC BY 4.0).
- [SpiderCat](https://arxiv.org/abs/2603.05391), Theorem 5.4, Proposition 5.4 and Lemma 5.2.
- [Forlivesi and Amaro](https://arxiv.org/abs/2508.14200v2), §III, Fig. 2 and Table 2.
- [First review of this proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3751#issuecomment-7893141150) for the motivation for the budget. No unrestricted minimum formula is needed.

## Reproduction

Run python3 -B verify.py with assertions enabled. The two fixed-budget examples include a check that adding an unused label leaves peak space unchanged. To test a JSON witness at weight 16, run python3 -B verify.py --check-json candidate.json --w 16 --t 2 --fixed-budget. Without the final option the command checks the circuit independently of the gate budget. The JSON fields are ancillas (available labels), ops (ordered operations), and syndrome (zero-based measurement index).

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

The original trajectory describes an earlier version. This statement and the current checks supersede it.
