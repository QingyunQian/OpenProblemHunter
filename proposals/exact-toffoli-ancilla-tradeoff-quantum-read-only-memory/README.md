# Sharp space–T and space–Toffoli constants for coherent dense table lookup

### Field

Quantum Information & Computation — Fault-Tolerant Quantum Circuit Synthesis & Arithmetic

### Statement

For $N=2^a$ and an arbitrary classical table $D:\{0,1\}^a\to\{0,1\}^b$, implement the isometry
$$|x\rangle|0^b\rangle|0^u\rangle|\phi\rangle\longmapsto |x\rangle|D[x]\rangle|0^u\rangle|\phi\rangle.$$
The last register consists of $d$ borrowed qubits, possibly entangled with an external reference. Require coherent correctness for every input in this subspace. For every complete measurement record the branch map restricted to this subspace must be a scalar multiple of this isometry, with the scalar independent of the input. No postselection. Count all live qubits, including temporary gadgets, measured qubits until released, the $b$ clean outputs and borrowed storage. Reset and reuse are allowed in adaptive circuits. Classical descriptions and records are free.

For each model take the maximum over tables of the minimum over exact finite circuits of the **maximum cost over possible branches**. Gates have unrestricted connectivity. The following are separate optima.

- $\Gamma_U$ counts $T,T^\dagger$ at one each in unitary Clifford+$T$. $\Gamma_A$ allows in addition Pauli measurements, reset and classical feedforward.
- $C_F$ counts CCX at one each with free Cliffords, Pauli measurements, reset and classical feedforward. No other non-Clifford primitive.
- $C_R$ counts CCX in reversible $\{X,\mathrm{CX},\mathrm{CCX}\}$ circuits. $C_X$ also allows helper $X$-basis measurement, reset to zero, and $Z,\mathrm{CZ}$ sign corrections controlled by affine parities of earlier outcomes. Only those corrections may depend on outcomes.

**1. Space tradeoffs.** Set $L=b\lambda$ and $q=a+b+L+2a+4$. In budget C up to $L+2a+4$ helpers are clean and none borrowed. In budget D at most $2a+4$ are clean and at most $L$ borrowed. These caps apply throughout. For each cost $F$ and specified budget define
$$c(F)=\liminf\frac{qF}{bN},\qquad a,b,\lambda\to\infty,\quad a+b=o(L),\quad L^2=o(bN).$$
Take the joint lower limit over integer parameters satisfying these growth conditions. The main target is the exact $c(\Gamma_A)$ in C. Can one achieve **strictly below 1**, or prove a matching adaptive lower bound? Separate targets are $c(\Gamma_A)$ and $c(C_F)$ in D (improve on 2 and $1/2$, respectively, or prove sharpness), and $c(C_R),c(C_X)$ in C (determine the sharp constants, with elementary benchmarks below). A lower bound must hold throughout the specified regime. A sequence suffices for an upper bound.

**2. Narrow workspace.** Set $b=a$, $u=a-1$, $d=0$ instead. Determine $\liminf_{a\to\infty} C_R/2^a$ and its $C_X$ counterpart. Only exact limiting constants are the targets in this narrow regime. An upper estimate of $1/2$ alone is already available for both liminfs. The small-word case $b=o(a)$ is excluded. Either question can be answered independently.

### Best known result

**Clean adaptive.** Sünderhauf, arXiv:2612.24817v1, Eqs. (8)–(9) and Table II, gives, for divisible sizes with even $N/L$,
$$T=(b+4)N/L+4L+2b-12,\qquad s=L+\lceil\log_2(N/L)\rceil.$$
Here $s$ excludes the address and output. Take $a=4j$, $b=\lambda=2^j$, $L=2^{2j}$. Then $q/L\to1$ and $TL/(bN)\to1$, so $c(\Gamma_A)\le1$ in C. Low, Kliuchnikov and Schaeffer, Sec. 5, Eqs. (13)–(14), count unitary circuits via $2q\Gamma_U+O(q^2)\ge bN$, giving $c(\Gamma_U)\ge1/2$. This count does not establish that floor for adaptive circuits.

**Borrowed storage.** Motlagh, Eq. (9), in the sequential dense-encoding row of Sünderhauf Table II with packet width one, uses $L$ borrowed wires and $\max\{\lceil\log_2\lceil N/(2L)\rceil\rceil,\lceil\log_2(2L)\rceil\}$ clean helpers. For divisible sizes its CCX cost is
$$D_*=(b+1)(N/(2L)+L-3)+2L(b+1).$$
Use $a=6j$, $b=\lambda=2^j$ so that $L^2=o(N)$ as well. Then $qD_* /(bN)\to1/2$. This gives $c(C_F)\le1/2$ in D, and $c(\Gamma_A)\le2$ by an adaptive four-$T$ implementation per Toffoli with a reusable clean helper. Four is an implementation cost. This reasoning gives neither a converse conversion nor a construction in the restricted reversible gate set. At $a=4j$ the routing term in this dirty formula would still contribute at leading order.

**Restricted gates.** Free affine layers in a reversible circuit can be moved to the end by conjugation. Each conjugated CCX is $x\mapsto x+v\ell_1(x)\ell_2(x)$ over $\mathbb F_2$, with two affine forms. There are at most $2^{3q+2}$ choices, including padding by identity, and at most $2^{q^2+q}$ final affine maps. Counting all tables yields
$$(3q+2)C_R+q^2+q\ge bN.$$
Thus $c(C_R)\ge1/3$. Loading $\lambda$ buffered words by reversible unary iteration on the high address, routing one word by controlled swaps, copying, undoing swaps and reversing the load gives $4N/\lambda+O(b\lambda)$ CCX for power-of-two $\lambda$, hence $c(C_R)\le4$.

In $C_X$ the first unary pass costs $N/\lambda-2$. After undoing the swaps, measure and reset the buffers. Their sign is a Boolean phase table on the high address, each entry a parity of the outcomes. To cancel it on the $a=4j$ sequence, split the $N/\lambda$ high-address values into a rectangle with $L/2$ columns. Store all column indicators by a binary prefix tree (split a parent into its two children with one AND and affine updates, keeping one child in the parent's slot). Traverse the rows by reversible unary iteration. Apply parity-controlled CZ between the active row flag and each column indicator according to the phase table. Undo the indicators. This fits the released buffers plus $O(a)$ scratch and costs $O(L+N/(\lambda L))$ extra CCX, so $c(C_X)\le1$. These are explicit comparison constructions, with no optimality claim.

**Why fix $b=a$?** With $q=3a-1$ the counting argument gives $C_R\ge (1/9-o(1))N$. Unary iteration gives $C_R\le2N-4$ and $C_X\le N-2$ for $a\ge2$. Khattar and Gidney §7.2, Fig. 10(d), also give $5N/4-2$ with $a-1$ helpers via two controlled half traversals. More importantly the paired-row construction in the review gives **both** narrow liminfs at most $1/2$. Use $a=2^m+4m+10$ and $2^m$ one-hot columns. Partition rows into batches of $2^m$ consecutive rows. Generate a batch flag from high bits using restored output wires for dirty workspace, then enumerate the low row bits within the batch. For disjoint row flags $r_0,r_1$ and corresponding bit functions A and B of the column, one CCX per bit suffices since
$$(A+r_1)(B+r_0)+AB=Ar_0+Br_1$$
over the binary field. All three functions $A,B,AB$ are XORs of column indicators. Make the first two controls by reversible XORs into clean temporary wires and uncompute. The flags need only $O(m)$ temporary wires beyond the column indicators. Each batch costs $O(a)$ for its multi-control flag using borrowed wires and $O(m2^m)$ for within-batch row controls. With $N/2^{2m}$ batches and a polynomial one-time column cost these are $o(N)$ total. The bit updates cost $Na/(2\cdot2^m)=(1/2+o(1))N$. All helpers are restored. This subsequence is sufficient for the liminf.

For $b=o(a)$ the reviewer's construction takes $h=\lfloor a/2\rfloor$ high bits and the largest power of two $\lambda\le a/(4b)$. For each of the $2^h$ strings compute its equality flag with $h-1$ scratch wires, then uncompute all intermediate products. With that flag active, run a controlled unary traversal on the other $a-h-\log_2\lambda$ high bits into the same $\lambda b$ buffer wires. Uncompute the flag. Both scratch peaks fit $a-1$ including buffers for large $a$. Route, copy, undo, and reverse the whole load. The cost $O(a2^h+N/\lambda+b\lambda)=O(bN/a)$ is already sublinear in $N$.

Promised sparse lookup is separate. Li et al., Table 1 and Theorem 5.1, give $\Theta(\min\{M,\sqrt{Mb}\})$ for $M\ge4$ promised keys and $b\ge2$. The additive address-length term belongs to exact zero-filled lookup. Structured finite benchmarks in the original references are background only.

### Why it matters

Coherent loading of classical coefficients can dominate the non-Clifford cost of quantum chemistry and Hamiltonian simulation. Clean storage, borrowing and measurement change which synthesis methods are available at the same total width.

### How an answer can be checked

For upper bounds give a uniform worst-table construction, branch correctness and peak live-wire counts. For lower bounds prove a counting or other obstruction in the declared model. The script checks small reversible and measurement-assisted circuits on every address, including every coefficient of the branch sign, tests the buffer phase cancellation on three small rectangles (materializing both indicator sets for these tests), and checks the two different scaling sequences by exact rational arithmetic. It does not simulate the large constructions or certify an optimum.

From the pinned Materials directory run `python3 verify.py` with Python 3.12. See `verification_output.txt` for the recorded checks.

### Sources

- C. Gidney, *Halving the cost of quantum addition*, Quantum **2**, 74 (2018), https://doi.org/10.22331/q-2018-06-18-74, https://arxiv.org/abs/1709.06648.
- R. Babbush, C. Gidney, D. W. Berry, N. Wiebe, J. McClean, A. Paler, A. Fowler, and H. Neven, *Encoding Electronic Spectra in Quantum Circuits with Linear T Complexity*, Phys. Rev. X **8**, 041015 (2018), https://doi.org/10.1103/PhysRevX.8.041015, https://arxiv.org/abs/1805.03662.
- G. H. Low, V. Kliuchnikov, and L. Schaeffer, *Trading T gates for dirty qubits in state preparation and unitary synthesis*, Quantum **8**, 1375 (2024), https://doi.org/10.22331/q-2024-06-17-1375, https://arxiv.org/abs/1812.00954 (Section 5, Eq. 14).
- D. W. Berry, C. Gidney, M. Motta, J. R. McClean, and R. Babbush, *Qubitization of Arbitrary Basis Quantum Chemistry Leveraging Sparsity and Low Rank Factorization*, Quantum **3**, 208 (2019), https://doi.org/10.22331/q-2019-12-02-208, https://arxiv.org/abs/1902.02134.
- T. Khattar and C. Gidney, *Rise of conditionally clean ancillae for efficient quantum circuit constructions*, Quantum **9**, 1752 (2025), https://doi.org/10.22331/q-2025-05-21-1752, https://arxiv.org/abs/2407.17966.
- D. Motlagh and M. Pocrnic, *Halving the cost of QROM* (May 2026), https://arxiv.org/abs/2605.20334.
- T. Li, F. Ou, X. Wang, P. Yao, P. Yuan, and S. Zhang, *Optimal T Counts under Sparsity: from QROM to State Preparation and Block Encoding* (July/October 2026), https://arxiv.org/abs/2607.28260 (Theorem 2.6, Theorem 5.1).
- P. Draper, *Block Encoding Non-Abelian Lattice Gauge Theory* (August 2026), https://arxiv.org/abs/2608.17115 (Section 3.2.1, Appendix A, Tables 2 & 5).
- D. Motlagh, *Halving the cost of QROM again via dense encoding* (October 2026), https://arxiv.org/abs/2610.02321.
- H.-Y. Lu, Y.-T. Kao, Y.-J. Chang, C.-H. Wang, and D. D. Lu, *Design Automation for Gray-Code Quantum Read-Only Memory* (October 2026), https://arxiv.org/abs/2610.02757.
- Live exact-verified table-lookup benchmark record: QArena `qrom` leaderboard (`pair12-b32-wide`: `869`; `pair16-b16-wide-mx`: `9,434`; `su3-addr-t6-mx`: `83`, accessed December 19, 2026), https://qarena.ai/b/qrom.
- C. Sünderhauf, [arXiv:2612.24817v1](https://arxiv.org/abs/2612.24817v1), Eqs. (8)–(9), Table II.
- [Earlier calibration and provenance](https://github.com/QingyunQian/OpenProblemHunter/tree/b3f74e202da0d26050ffe214ad47f9ee33a50eb5/proposals/exact-toffoli-ancilla-tradeoff-quantum-read-only-memory).
- [Review and mathematical corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3746#issuecomment-7890939258).
- [Khattar and Gidney](https://arxiv.org/abs/2407.17966), §7.2 and Fig. 10(d). The paired-row comparison follows the review on this issue.

### Provenance

Antigravity assisted with the original proposal. OpenAI GPT-6 via Codex assisted with review of the sources, mathematical revisions, code and tests. Checks ran on a remote CPU with Python. The linked trajectory covers the earlier work. No complete session export is available for this revision.

https://github.com/QingyunQian/OpenProblemHunter/blob/b3f74e202da0d26050ffe214ad47f9ee33a50eb5/proposals/exact-toffoli-ancilla-tradeoff-quantum-read-only-memory/trace/session_trajectory_redacted.jsonl

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer
