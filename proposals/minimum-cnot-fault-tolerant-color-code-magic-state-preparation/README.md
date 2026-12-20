# Exact minimum CNOT counts for fault-tolerant magic preparation in the 7- and 17-qubit color codes

### Field

Quantum Information & Computation — Quantum Error Correction & Fault Tolerance

### Statement

Consider the two canonical self-dual 2D color codes $\mathcal{C}_7 = [[7, 1, 3]]_2$ (plaquettes $\{0,1,2,3\}, \{1,2,4,5\}, \{2,3,5,6\}$) and $\mathcal{C}_{17} = [[17, 1, 5]]_2$ (4.8.8 color code with plaquettes $\{0,1,2,3\}, \{0,2,4,5\}, \{4,5,8,9\}, \{6,7,10,11\}, \{8,9,12,13\}, \{10,11,14,15\}, \{7,11,15,16\}$, and $\{2,3,5,6,9,10,13,14\}$), where in each code every plaquette supports both an $X$-type and a $Z$-type stabilizer generator, $|0_L\rangle$ is the uniform superposition of the $2^{(n-1)/2}$ bitstrings in the plaquette row space, and $|1_L\rangle = X^{\otimes n}|0_L\rangle$. Let
$$|T_L\rangle := T_L |+_L\rangle = \frac{|0_L\rangle + e^{i\pi/4}|1_L\rangle}{\sqrt{2}}$$
be the encoded $T$-type magic state, and let $\mathcal{R}(\mathcal{C}_n) := \{ V^{\otimes n} |T_L\rangle : V \in \mathcal{C}_1 \}$ denote its twelve images under transversal single-qubit Clifford gates (which include both $|T_L\rangle$ and the logical Hadamard eigenstate $|H_L\rangle = e^{-i\pi Y_L/8}|0_L\rangle$).


Use finite nonadaptive circuits on data and any finite number of ancillary qubits. Each data wire starts once by RZ or RX (prepare zero or plus), and is never measured. Each ancillary lifetime starts with one such preparation and ends with one destructive MZ or MX (Z or X readout) before reuse or termination. The gates are CX, T, TDG, S and SDG, plus H **only** for $n=7$. For $n=7,t=1$ allow any of the twelve rays above. For $n=17,t=2$ allow only the four equatorial rays $(|0_L\rangle+e^{i(2j+1)\pi/4}|1_L\rangle)/\sqrt2$ for $0\le j<4$. Every ideal measurement is deterministic. Accept exactly the ideal string and require the ideal output ray $|r\rangle$ to be exact.

Use one location per listed operation and no idle faults. A fault is X after RZ, Z after RX, one of the 15 nonidentity two-qubit Paulis after CX, one of X,Y,Z after a single-qubit gate, X before MZ or Z before MX. For every event of $1\le s\le t$ faults on distinct operations, the unnormalized postselected output must vanish or belong to
$$V_s(r)=\operatorname{span}\{X^u Z^v |r\rangle:\mathrm{wt}(u)\le s,\ \mathrm{wt}(v)\le s\}.$$
Apply this in the physical CSS frame of the actual target. Determine the **exact minimum CX count** for each instance separately.

### Best known result

**Upper benchmarks.** For seven qubits QArena reports 26. For seventeen qubits the bound is **97** from Simsek, Macpherson, Self and Amaro, Fig. 8. I transcribed their circuit and independently checked it under the operation model here. Their 30 lines represent 17 data wires and 13 flag lifetimes. Initial H on zero and terminal H before Z readout become native RX and MX. There are no interior H gates. There are 7 T and 21 TDG gates. The seven X flags and six Z flags are ideally zero. Disjoint lifetimes can share a wire (peak seven ancillas in the replay order). The former 134-CX leaderboard comparison is removed as a target. A new unrestricted upper bound must use at most 96 CX gates.

**Independent replay.** In `verify.py`, C denotes control,target and D denotes TDG. Each of the 16 plus inputs supplies a bit of $u$. The clean basis paths have data $Au$ covering the 512 codewords in the two logical cosets, zero Z flags and phase $\omega^{p(u)}$ for $\omega=e^{i\pi/4}$ and $p$ the data parity. Data plus X-flag bits distinguish all paths. This proves ideal determinism and the exact target. A Pauli event adds an XOR shift and a character, and toggles some phase evaluations. Toggling a signed exponent $v\ell(u)$ contributes $i^{-v\ell(u)}$ up to global phase. These effects combine by XOR on the masks. Any Z flag flip rejects. For a data shift $a$, look for a weight-at-most-$s$ correction $x$ with $a+x$ a codeword. If it is odd, divide by the shifted ideal phase by multiplying by $i^{p(u)}$ up to global phase. Expand the remaining factors in binary characters, combining equal frequencies before testing. Projection onto plus on the X flags sums over fibers of $A$, so only frequencies in the row space of $A$ survive. Each surviving frequency must be $A^Tz$ for some $z$ of weight at most $s$, with an available X correction. This proves membership by explicit Pauli expansion. Numerators use exact Gaussian integers of magnitude at most $2^{29}$ before normalization. Of 1,582 single faults and 1,240,302 double faults, 180 and 32,110 respectively survive, all within the required spaces.

**Lower bounds.** Entanglement requires a connected data component. Without an interacting ancilla, the ideal case and the 15 faults after the last CX span all pair-local operations on the final target, since the remaining gates are local. But $X_iX_j|r\rangle$ lies outside $V_1(r)$ for each pair. At 17 sites no single X syndrome matches. At seven sites the matching single differs by logical X modulo checks. The Z syndrome forces the Z correction to be trivial and none of these rays is an X eigenstate. Thus at least one ancillary lifetime must be connected. This gives the requested elementary 7 and 17.

**Further finite cut argument.** The following strengthens those lower bounds to **9 and 21**. Let $H$ be the plaquette matrix, $r_0$ its rank. Every allowed ray has nonzero amplitudes on exactly $\ker H$ because both logical coefficients are nonzero. Across a subset $A$ and its complement $B$, the Schmidt rank is at least $2^{\lambda(A)}$ where
$$\lambda(A)=\operatorname{rank}H_A+\operatorname{rank}H_B-r_0.$$
Indeed the amplitude matrix has disjoint nonempty blocks indexed by common partial syndromes in the intersection of the two column spans. In particular the state is connected. The script computes these exponents on every subset by counting row-space words supported on either side. Every pair has exponent two, and for 17 every triple has exponent three.

Fix the ideal accepted branch. Its tensor graph consists of wire paths, one rank-two bond for each split CX, and data output leaves. Preparations and projections close the other ends. With $m\ge n+1$ connected lifetimes and $g$ connected CXs, the cycle rank is $\beta=g-m+1$. All nodes are at most trivalent. Discard output-free trees and suppress degree-two nodes. A tree would have a cherry (two leaves separable by one bond), impossible by the pair test. For the same reason every tree hanging from a cyclic core carries at most one output. In the unicyclic case a cyclic order of those outputs has every prefix cut by at most two bonds. The subset recurrence starting at the empty set and appending one site while $\lambda\le2$ never reaches the full set for either code. Hence $\beta\ge2$.

For 17 sites, suppress degree-two vertices in the core, remembering attached outputs as marks along edges. There are $2(\beta-1)$ trivalent junctions and $3(\beta-1)$ edges, counting loops and parallel edges. Three consecutive marks on one edge would be isolated by two bonds, contradicting the triple test. Thus $17\le6(\beta-1)$ and $\beta\ge4$. Using $g=m-1+\beta$ proves the two claims. This argument uses the branch tensor graph method also discussed in the linked emitter review, with the CSS support cut test in place of graph-state cut rank. Neither lower bound implies optimality of an available circuit.

### Why it matters

Direct magic preparation trades entangling operations against fault detection. These fixed codes allow exact comparisons with a specified operation alphabet.

### How an answer can be checked

An exact answer for either instance needs a full circuit verified at every allowed fault order, plus a matching universal converse. One-sided progress requires a construction below 26 or 97, or a bound stronger than 9 or 21 respectively. Specify every ancilla lifetime and target. The supplied checker is dedicated to the transcribed 17-qubit circuit and to both cut bounds. The 26-CX result is an external benchmark. Earlier calibration examples remain available at the previous pin.

From the pinned Materials directory run `python3 verify.py` with Python 3.12. See `verification_output.txt` for the recorded checks.

### Sources

- S. Simsek, C. Macpherson, C. N. Self, and D. Amaro, *Fast verification of fault tolerant magic state preparation circuits with the CNOT + T gate set* (November 2026), https://arxiv.org/abs/2611.04909 (Table 1, Fig. 6, and Appendix G Fig. 8).
- E. Rosenfeld, C. Gidney, G. Roberts, A. Morvan, et al. (Google Quantum AI), *Magic state cultivation on a superconducting quantum processor*, Science (2026), https://arxiv.org/abs/2512.13908 (Fig. 3).
- C. Gidney, N. Shutty, and C. Jones, *Magic state cultivation: growing T states as cheap as CNOT gates* (2024), https://arxiv.org/abs/2409.17595.
- L. B. Gaggioli and J. Mareček, *The limits of magic-state cultivation* (November 2026), https://arxiv.org/abs/2611.24852.
- C. Chamberland and K. Noh, *Very low overhead fault-tolerant magic state preparation using redundant ancilla encoding and flag qubits*, npj Quantum Information **6**, 91 (2020), https://doi.org/10.1038/s41534-020-00319-5, https://arxiv.org/abs/2003.03049.
- C. Chamberland and A. W. Cross, *Fault-tolerant magic state preparation with flag qubits*, Quantum **3**, 143 (2019), https://doi.org/10.22331/q-2019-05-20-143, https://arxiv.org/abs/1811.00566.
- H. Goto, *Minimizing resource overheads for fault-tolerant preparation of encoded states of the Steane code*, Scientific Reports **6**, 19578 (2016), https://doi.org/10.1038/srep19578.
- Live exact-verification benchmark record: QArena `magicprep` board (`mp-c7-d3`: $26$ CNOTs; `mp-c17-d5`: $134$ CNOTs under `operation-only-v2`, accessed December 19, 2026), https://qarena.ai/b/magicprep.
- [Simsek et al., Fig. 8, version 2](https://arxiv.org/abs/2611.04909v2). Gate data transcribed and reorganized for replay.
- [Earlier calibration materials](https://github.com/QingyunQian/OpenProblemHunter/tree/dcf4bad8f1a870f60fb0210c907cdaa600327dc1/proposals/minimum-cnot-fault-tolerant-color-code-magic-state-preparation).
- [Related tensor graph method](https://github.com/OpenRSI-Foundation/physics-commons/issues/3710).
- [Review and mathematical corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3717#issuecomment-7888036800).

### Provenance

Antigravity assisted with the original proposal. OpenAI GPT-6 via Codex assisted with review of the sources, mathematical revisions, code and tests. Checks ran on a remote CPU with Python. The linked trajectory covers the earlier work. No complete session export is available for this revision.

https://github.com/QingyunQian/OpenProblemHunter/blob/dcf4bad8f1a870f60fb0210c907cdaa600327dc1/proposals/minimum-cnot-fault-tolerant-color-code-magic-state-preparation/trace/session_trajectory_redacted.jsonl

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer
