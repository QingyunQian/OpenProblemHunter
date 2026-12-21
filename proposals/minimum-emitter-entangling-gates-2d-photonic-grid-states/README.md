# Minimum emitter entanglers for larger photonic grids and sharp asymptotic density

### Field

Quantum Information / Photonic Quantum Computing

### Statement

For a simple graph $G = (V, E_G)$ on $n = |V|$ vertices, let $|G\rangle$ denote the corresponding $n$-photon graph state—the unique $+1$ eigenstate of the $n$ stabilizer generators $K_v = X_v \prod_{u \in N_G(v)} Z_u$ ($v \in V$). In the deterministic emitter-based photonic graph-state generation model (Lindner–Rudolph 2009; Economou–Lindner–Rudolph 2010; Li–Economou–Barnes 2022; Takou–Barnes–Economou 2025), photons cannot interact directly and are generated sequentially from $E$ matter-qubit quantum emitters via a finite Clifford protocol consisting of:
- Emitter state preparation (`RZ`, `RX` into $|0\rangle$ or $|+\rangle$, initially or after measurement), single-emitter Clifford gates (`H`, `S`, `S^\dagger`, `X`, `Z`), emitter measurements (`MZ`, `MX`), and measurement-conditioned single-emitter Pauli corrections;
- Photon emission $\mathrm{EMIT}(e, v)$, which initializes photon $v$ in $|0\rangle$ and applies $\mathrm{CX}_{e \to v}$ (each photon $0, \dots, n-1$ emitted exactly once, with no photon-photon interactions);
- Two-qubit **emitter-emitter entangling gates** (`CX` or `CZ` acting on two distinct emitters);
- Final single-photon Clifford gates and measurement-outcome-conditioned Pauli corrections applied to the emitted photons, leaving the photons deterministically in $|G\rangle$ and unentangled with all emitters for **every** combination of measurement outcomes.


Let $g_L$ minimize the total number of CX and CZ gates between emitters for $P_L\square P_L$ with unrestricted emitter count. The gate schedule is fixed apart from Pauli frame corrections. Count every emission exactly once. Determine $g_6$ and $g_8$, with upper bounds 17 and 31, respectively. Separately determine
$$c_{\rm grid}=\liminf_{L\to\infty}g_L/L^2,\qquad 2/5\le c_{\rm grid}\le1/2.$$
Is $c_{\rm grid}<1/2$? Equivalently, is there a **fixed** $\epsilon>0$ for which $g_L/L^2\le 1/2-\epsilon$ for infinitely many $L$? Pointwise strict improvement tending to zero, as in the supplied even-size construction, does not suffice. A negative answer requires $g_L\ge (1/2-o(1))L^2$.

### Best known result

**Construction for every even side.** Use $L$ rails initialized in $|+\rangle$. In the usual column circuit, place vertical CZs on each column, copy each rail to a photon and apply H to all rails between columns, with X readout at the end and Z frame updates. The CZs commute with copying so they can slide to either adjoining transition. For transition $j\to j+1$ (zero-based), take vertical pairs $(i,i+1)$ with $i\equiv j\bmod 2$. On each such pair move both adjacent column CZs into the transition. For $F=H\otimes H$ the subcircuit is
$$CZ\,F\,CZ=\mathrm{SWAP}\,F\,CZ\,F.$$
Both kernels from $x,y$ to $a,b$ are $(-1)^{(x+b)(y+a)}/2$. Track the swap by relabeling future rails. Unpaired rails just get H. Each interior column edge is consumed exactly once. Odd-index pairs at the first and last column require separate CZs. Writing $L=2h$, the total is $h^2+(h-1)^2+2(h-1)=L^2/2-1$. The 2 by 2 exception has emitter minimum one and gate minimum zero, using a path $P_4$ and local complementations at 0,1,0 in the numbering in the script.

**Lower bounds.** The following arguments flesh out the reviewer's bounds. Fix a nonzero measurement branch and project any remaining product emitter output onto a nonzero product component. Emitter lifetimes are paths of bond dimension two. Each two-emitter gate can be split into two three-legged nodes joined by one dimension-two bond (controlled-Pauli expansion). The binary adjacency cut-rank of any photon set is bounded by the number of bonds separating it, by the Schmidt rank of graph states.

For $4\times4$, exhaustive cut ranks give linear cut-rank four, rank at least two for sizes 2 through 14, at least three for 4 through 12 and at least four for 7 through 9. Thus the connected component carrying all photons uses at least four lifetime paths by cutting in emission order. With at most six gates its cycle rank is at most $6-4+1=3$. A tree cannot work since a trivalent tree on 16 leaves has a bridge splitting at least two on each side. Strip pendant trees from the cyclic core. Each attaches via a single bond and carries at most one photon (if it carried 15 or 16, a split inside that tree already contradicts the bridge test). Mark those photons along the resulting degree-two chains. A lone cycle would give an order of cut-rank at most two. Otherwise there are at most $2\cdot3-2=4$ cubic junctions by degree sum. A chain holds at most three photons since four consecutive ones have a two-bond cut. The three chains incident to a junction carry at most six incidences in total. Otherwise take seven photons in prefixes from that junction, separated by three bonds. A returning loop carries at most one photon by cutting the third bond, so even counting it twice gives at most five in that case. But counting both ends requires 32 incidences, exceeding 24. Hence **$g_4=7$**, attained with four emitters.

For general $L$, mark each gate as a four-port node and each boundary photon emission as a two-port node on the lifetime paths. All other photons are interior. A set of at most four interior photons has full cut-rank, and any six interior photons have cut-rank at least five. Indeed, cut-rank deficiency is the dimension of the subspace of graph stabilizers supported there. For any nonempty space of such stabilizers, let $D$ be the union of their generator indices. Its support union includes $D$ and at least four additional sites, one strictly beyond each of the four extreme rows or columns of $D$ (a neighbor of an extreme generator has no other neighbor in $D$ on that exterior line of support). Thus on six sites two independent stabilizers would need $|D|=2$ and both individual generators, whose two crosses already have union at least eight.

Separate lifetimes on each destructive measurement, so that no segment joins a node to itself. A segment between marked nodes therefore contains at most two interior photons by a cut around any three consecutive ones. A free end contains at most one by a one-bond cut. Count segment photons at both ends, charging a free end twice to its only node. At a four-port node without free ends, six or more incidences would allow six photons in prefixes behind a four-bond cut. With $e\ge1$ free ports include every free end first. They hold at most $e$ photons in total. If they alone exceed $4-e$, their full rank already violates the cut of size $4-e$. Otherwise extend by prefixes on the other ports. Reaching $5-e$ distinct photons would violate that same cut, so at most $4-e$ are possible. Doubling free-end charges adds at most $e$. Two-port nodes cost at most four by the segment bounds. An isolated lifetime cannot carry interior photons in a connected grid. Consequently
$$2(L-2)^2\le 5g_L+4(4L-4),$$
giving the lower endpoint.

### Why it matters

Entangling operations between matter qubits can be costlier than photon emissions. Their minimal count is a separate resource from the number of emitters.

### How an answer can be checked

Exact values require a deterministic construction and matching lower bound without an emitter cap. For a density result supply a uniform asymptotic lower bound and a matching sequence. Strict one-sided improvements are partial. The script checks small cut ranks, replays the alternating circuit with symbolic outcomes, and tests the reported reset sequence and a forbidden reset. It isolates a local Pauli by signed row multiplication even when absent from the displayed generators.

From the pinned Materials directory run `python3 verify.py` with Python 3.12. See `verification_output.txt` for the recorded checks.

### Sources

- N. H. Lindner and T. Rudolph, *Proposal for Pulsed On-Demand Sources of Photonic Cluster State Strings*, Phys. Rev. Lett. **103**, 113602 (2009), https://doi.org/10.1103/PhysRevLett.103.113602, https://arxiv.org/abs/0810.2587.
- S. E. Economou, N. Lindner, and T. Rudolph, *Optically Generated 2-Dimensional Photonic Cluster State from Coupled Quantum Dots*, Phys. Rev. Lett. **105**, 093601 (2010), https://doi.org/10.1103/PhysRevLett.105.093601, https://arxiv.org/abs/1003.2410.
- B. Li, S. E. Economou, and E. Barnes, *Photonic resource state generation from a minimal number of quantum emitters*, npj Quantum Information **8**, 11 (2022), https://doi.org/10.1038/s41534-022-00522-6, https://arxiv.org/abs/2108.12466.
- J. Lin et al., *GraphiQ: Quantum circuit design for photonic graph states*, Quantum **8**, 1453 (2024), https://doi.org/10.22331/q-2024-08-28-1453, https://arxiv.org/abs/2402.09285.
- E. Takou, E. Barnes, and S. E. Economou, *Optimization complexity and resource minimization of emitter-based photonic graph state generation protocols*, npj Quantum Information **11**, 108 (2025), https://doi.org/10.1038/s41534-025-01056-3, https://arxiv.org/abs/2407.15777.
- Live verification benchmark record and verified $3 \times 3$ optimality proof: QArena `emitter` board (`grid-4x4` $= 7$, `grid-6x6` $= 17$, `grid-8x8` $= 31$, `grid-12x12` $= 71$, `grid-16x16` $= 127$ as of December 19, 2026), https://qarena.ai/b/emitter; W. Nilsson, *Nine-photon $3 \times 3$ grid emitter lower-bound proof*, https://github.com/WillyNilsson/open-math-agents/blob/1582ff7c450eca303625404bd435b9d66285b8db/research/quantum-and-ramsey/nine-photon-emitter-proof.md.

- [Review and mathematical corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3710#issuecomment-7885847607).

### Provenance

Antigravity assisted with the original proposal. OpenAI GPT-6 via Codex assisted with review of the sources, mathematical revisions, code and tests. Checks ran on a remote CPU with Python. The linked trajectory covers the earlier work. No complete session export is available for this revision.

https://github.com/QingyunQian/OpenProblemHunter/blob/7068039429861ee49f09468d1c1dbfff45d3f780/proposals/minimum-emitter-entangling-gates-2d-photonic-grid-states/trace/session_trajectory_redacted.jsonl

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer
