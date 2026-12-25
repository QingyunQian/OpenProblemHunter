# Final-only syndrome readout with a Pauli frame and a half-fidelity obstruction without one

The exact no-frame convention and the separate Pauli-frame variant on the full feasible range of grid sizes. Includes a robustness result for unframed extraction.

Without a frame the minimum depth is $`\Theta(\sqrt n)`$. With a known output Pauli frame it is $`\Theta(\max\{1,n/\sqrt N\})`$, even with product ancillas, no intermediate measurements and no resets. Below a constant times $`\sqrt n`$ the unframed instrument has squared fidelity at most $`1/2`$ on the Bell reference test, including mixtures of fixed circuits.

## Result and attribution

Let $`m=n-k`$ and $`L=\sqrt N`$ be the integer grid side. Use $`k\ge Rn`$, $`d\ge an`$ for positive constants $`R,a`$ and generator weight and incidence bounded by $`w,\Delta`$. All claims apply to the specified Tanner family and more generally to families with these properties. Over every feasible square with $`N\ge n+m`$ the two depths are

```math
D_{\rm exact}=\Theta(\sqrt n),\qquad
D_{\rm frame}=\Theta(\max(1,n/L)).
```


The problem card uses earlier numbering. In [Chu and Jiang v3](https://arxiv.org/pdf/2609.39705v3), Theorem 38 already proves the unframed lower bound and gives a final-readout construction for $`N\ge2n`$. Theorem 25 gives the adaptive depth law. In particular the latter is a lower bound for the framed case here since an adaptive machine can finish a known Pauli in one layer. Their lower bound counts two-qubit operations in layers, unchanged by this final correction. For the constant-depth floor one can also note that one-site operations cannot communicate a syndrome to the ancillas. Theorem 26 allows resets and intermediate measurements. Below I give an explicit way to dispense with both in the framed case and a separate robust obstruction when no correction is allowed.

## 1. Minimal workspace and the compact layout

Choose $`m`$ independent checks from the bounded generating set. Their outcomes determine every redundant syndrome bit including the known signs. Prepare one control in $`|+\rangle`$ per check. Color intersecting supports differently with at most $`w(\Delta-1)+1`$ colors. Within a color the controlled generators can be performed as at most $`w`$ matching layers of controlled single-qubit Paulis. Signs may be accounted for classically. Controls are retained, then measured in $`X`$. Since the generators commute, the resulting Kraus map on each syndrome is precisely its joint spectral projector.

Pack these $`n+m`$ wires in a square of side $`\lceil\sqrt{n+m}\rceil\le L`$. A matching on an $`h`$ by $`h`$ square can be performed with return routing in $`O(h)`$ depth. Permute matched pairs to neighboring slots on a snake, execute, and undo. Any permutation routes in row, column, row phases by edge-coloring the bipartite multigraph of source and destination rows with $`h`$ colors, one intermediate column per color. A regular bipartite graph splits into perfect matchings by Hall's theorem. Each line permutation uses odd-even transposition sorting. The same argument holds on a pair of adjacent squares as a bounded-aspect rectangle. Empty slots are just idle wires. This gives the unframed upper bound including $`n+m\le N<2n`$.

## 2. A final-only construction with a frame

The central resource count is the number of Bell endpoints in **each** box, including those used at different logical times. We never clear a measured site for reuse.

Let $`C`$ be a large constant depending only on the incidence bounds. Put

```math
H=\lceil C\max(1,n/L)\rceil .
```

If $`L<2H`$, the compact layout suffices since then $`L=O_C(\sqrt n)`$ for large $`n`$. Otherwise use a $`g`$ by $`g`$ array of disjoint $`H`$ by $`H`$ boxes with $`g=\min(n,\lfloor L/H\rfloor)`$. The ceiling and cap guarantee

```math
n/g\le 1+2nH/L\le 1+2H^2/C .
```

Assign wire number $`i=0,\ldots,n+m-1`$ to box

```math
(i\bmod g,\ (\lfloor i/g\rfloor+i)\bmod g).
```

Every block of $`g`$ consecutive numbers starting at a multiple of $`g`$ fills each row and column once. Each box row and box column thus contains at most $`b=\lceil 2n/g\rceil`$ wires in total.

Use the same constant-depth logical controlled-check schedule as above. For every two-wire gate in different boxes, draw a path from its control box horizontally in the source row, then vertically in the destination column. Reserve two fresh qubits per step, one on each side of that interface, for a Bell link. At every intermediate box the two qubits belonging to this path are distinct. Gates within one box use a local matching and no path. Write $`\Delta_*=\max(w,\Delta,1)`$. At most $`\Delta_* b`$ horizontal path portions can visit a box, counted by their sources in its row, and at most $`\Delta_* b`$ vertical portions, counted by destinations in its column. Each portion needs at most two qubits there. Thus at most

```math
(1+4\Delta_*)b\le(1+4\Delta_*)(3+4H^2/C)
```

sites per box suffice for everything, including the permanent wires. Taking for example $`C=100(1+4\Delta_*)`$ makes this at most $`H^2`$. The count includes all links simultaneously, even where many paths cross the same interface. No extra through-capacity per physical edge is assumed.

Prepare all links from product states. Color interfaces by horizontal or vertical orientation and the parity of the first box coordinate along that orientation. In each of four batches, disjoint adjacent box pairs prepare their assigned Bell pairs using one matching routed on each $`H`$ by $`2H`$ rectangle, including the inverse permutation. Matching endpoints can be anywhere in the rectangle. These routes cost $`O(H)`$ depth in total. Already entangled idle wires may be swapped temporarily since the permutation is undone exactly.

Perform a Bell basis change on every intermediate pair, keeping the two readout qubits untouched logically until final measurement. For each logical matching layer implement a remote CNOT from the control $`C_1`$ to the target $`T_1`$ using the two endpoint qubits $`a,b`$:
* Apply CNOT from $`C_1`$ to $`a`$ and from $`b`$ to $`T_1`$.
* Reserve $`a`$ for final $`Z`$ readout and $`b`$ for final $`X`$ readout.

For a controlled $`Z`$ conjugate on the target by Hadamard. For other controlled Paulis conjugate by the corresponding one-qubit Clifford. All matching operations inside boxes, including Bell basis changes, use $`O(H)`$ depth over a constant number of logical layers. Any subsequent routing on reserved wires is exactly undone. At the very end measure all the readout qubits and check controls simultaneously, with no measurement of data.

### Branch calculation

For a single path, later gates avoid the intermediate readout wires in the net logical circuit. For analyzing a fixed record we may thus project them immediately after their basis changes. Contracting Bell links gives, up to phase and normalization,

```math
2^{-1/2}\sum_{z=0,1}(-1)^{vz}|z,z\oplus u\rangle_{ab}.
```

Here $`u,v`$ are the XORs of the bit and phase outcomes of the intervening Bell measurements. Each Bell bra enforces the XOR of its two inputs and contributes a linear sign, proving the formula by induction. This analysis of the record does not require an early measurement.

Let $`h`$ be the $`Z`$ outcome and $`j`$ the $`X`$ outcome on the endpoints, with minus labeled one. On basis input $`|c,t\rangle`$, the $`Z`$ outcome imposes $`z=h\oplus c`$, and the $`X`$ outcome gives a sign $`(-1)^{j(z\oplus u)}`$. Up to a branch scalar the two output wires are therefore

```math
Z_{C_1}^{\,v\oplus j} X_{T_1}^{\,h\oplus u}\operatorname{CNOT}|c,t\rangle .
```

The scalar is input-independent, so this is an operator identity on entangled inputs too. It is the entanglement-assisted controlled gate of Eisert, Jacobs, Papadopoulos and Plenio with delayed Pauli processing and link swapping.

All gates remaining on the permanent wires are Clifford. Propagate each known Pauli forward through the fixed schedule, flip the affected check readouts and keep the terminal data Pauli. Thus every branch has map proportional to $`P_o\Pi_{s(o)}`$, with no hidden correction. Completeness of the branch sum fixes the total squared coefficients for each projector to one by testing an input in that eigenspace. This proves the exact framed instrument in depth $`O(H)`$.

## 3. A robust unframed obstruction

Here is a separate converse strengthening the no-frame scaling to a fidelity threshold. Test the instrument on the normalized maximally entangled state $`|\Phi\rangle`$ of the data and their local reference copies. Include the classical syndrome in the output. For syndrome $`s`$ write

```math
|\phi_s\rangle=(\Pi_s\otimes I)|\Phi\rangle/\|(\Pi_s\otimes I)|\Phi\rangle\|.
```

Let $`Q`$ be the projector onto the span of $`|s\rangle|\phi_s\rangle`$ over valid syndromes. I show that any allowed unframed circuit of depth $`T<c\sqrt n`$ for a sufficiently small family-dependent constant has $`\operatorname{Tr}Q\rho_{\rm out}\le1/2`$. In particular squared Uhlmann fidelity to the ideal instrument output is at most $`1/2`$ by the two-outcome measurement of $`Q`$.

Take square tiles of side $`\ell=\lfloor\sqrt{d-1}\rfloor`$ with $`2T`$ discarded rows and columns between neighboring tiles, cutting a periodic tiling by the finite grid boundary. A uniform shift discards in expectation at most $`4Tn/\ell`$ data sites. Choose $`T`$ so this is less than $`k`$, and fix such a shift. Let $`r<k`$ data sites be discarded.

There is a nontrivial logical Pauli $`P`$ supported in the retained tiles. Indeed a $`2k`$-dimensional linear complement of the stabilizer in its Pauli centralizer modulo phases has a nonzero kernel under restriction to the $`2r`$ discarded binary coordinates. Every single tile contains fewer than $`d`$ data sites. If all tile factors commuted with the checks, each would be a stabilizer up to phase and $`P`$ would be trivial. Choose a tile factor $`A`$ anticommuting with some check, and put the other factors in $`B`$. Then $`B`$ anticommutes with the same check. Use Hermitian Pauli representatives with $`P=AB`$ up to sign.

On data and reference measure the two separated signs

```math
A\otimes A^\top,\qquad B\otimes B^\top .
```

In every $`|\phi_s\rangle`$ their individual means vanish because $`\Pi_s A\Pi_s=\Pi_s B\Pi_s=0`$. Their product is identically positive because $`P`$ preserves the eigenspace and $`P\otimes P^\top`$ fixes $`|\Phi\rangle`$. Thus the signs are a fair perfectly correlated bit in **every** state supported on $`Q`$ after ignoring the syndrome. Off-diagonal syndrome blocks vanish in that trace.

Fix any external random seed of the circuit. On forgetting its record the two signs have a product law. The output regions are separated by more than $`2T`$, their past light cones are disjoint, the input is a product over sites including the reference at each site, and the final ancilla readout has no physical effect when forgotten. This step is precisely where an outcome-dependent Pauli on the physical data would change the argument.

Let $`\rho`$ be the joint output for this seed and $`p=\operatorname{Tr}Q\rho`$. If $`p>0`$, its squared fidelity to $`Q\rho Q/p`$ is $`p`$, by the positive square root of $`(\sqrt\rho Q\sqrt\rho)^2`$. Discard the syndrome and measure the two signs. Fidelity cannot decrease, so for some marginal probabilities $`a,b`$,

```math
p\le\frac{(\sqrt{ab}+\sqrt{(1-a)(1-b)})^2}{2}\le\frac12.
```

Finally average the **linear** quantity $`\operatorname{Tr}Q\rho`$ over seeds. No independence of the signs after averaging over shared randomness was assumed. Exact extraction would have $`p=1`$, yielding the claimed lower bound independently of grid area.

## Context and sources

Chu and Jiang, arXiv 2609.39705v3 (24 December), already give the exact unframed law for $`N\ge 2n`$ in Theorem 38 and the adaptive lower bound in Theorem 25. I take these results as prior work. The new arguments here are a final-only Pauli-frame construction across the whole space range and a robust unframed converse using a classical correlated bit in each conditional Choi state. I also spell out the exact packing down to $`2n-k`$.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10284) · [arXiv 2609.39705v3](https://arxiv.org/abs/2609.39705v3) · [arXiv quant-ph/0005101](https://arxiv.org/abs/quant-ph/0005101)
