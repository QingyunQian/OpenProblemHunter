# A space-sensitive bound for adaptive lookup

Consider the exact worst-branch isometry in [PC-90553](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90553). Let $q$ count all available circuit qubits, $N=2^a$ and $b$ be the word width. In the joint regime of part 1 we obtain

$$c(\Gamma_A)\ge 1/2,\qquad c(C_F)\ge 1/6$$

in **both** budgets C and D. In budget C we also obtain

$$1/6\le c(C_X)\le c(C_R)\le 1/2.$$

The lower bound for $C_X$ improves to $1/3$ if each X readout releases the qubit or resets it before reuse. The corresponding narrow floors on $C_X/2^a$ are $1/18$ unconditionally and $1/9$ with destructive readout. We do not determine the exact constants or decide if the clean adaptive upper bound one can be beaten.

[Low, Kliuchnikov and Schaeffer, §5](https://arxiv.org/pdf/1812.00954) count unitary circuits. [Li et al.](https://arxiv.org/pdf/2607.28260) address adaptive counting for sparse lookup. We retain a live-space bound when counting the possible stabilizer tensors, even with unbounded classical records. For the comparison upper bounds see [Sünderhauf](https://arxiv.org/pdf/2612.24817), [Motlagh](https://arxiv.org/pdf/2610.02321) and [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3746). The paired-row update in §4 is due to [the reviewer in that discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/3746#issuecomment-7894858415).

## 1. One tensor per table

Use the all-zero input for borrowed storage. Apply the circuit to half of $a$ Bell pairs with the remaining circuit inputs zero. Fix any nonzero complete branch and fix the classical controls accordingly. Refine any discard or reset into Kraus outcomes, selecting a nonzero refinement. This is legitimate even for a discarded record since a sum of positive Choi matrices of rank one in total can only have summands supported on that same line. Contract all final unused qubits against zero, including the restored borrowed ones. The nonzero ray on the remaining systems is therefore

$$\sum_x |x\rangle_R|x\rangle|D[x]\rangle.$$

This determines the entire table. The following contractions are identities for **counting**, with no postselection permitted in the actual lookup algorithm.

Replace each $T$ by an open resource input, a CNOT from the data to that input and a zero bra on the latter. Plugging in $T|+\rangle$ applies $T$ up to a scalar. For the inverse, apply the free $S^\dagger$ to the same resource first. For CCX use Hadamards around CCZ and the analogous three CNOTs and three zero bras with $\mathrm{CCZ}|+++\rangle$. A basis vector selects the matching resource coefficient in each case.

Instead of plugging in resource states, feed half a Bell pair at each resource input and leave the other half open. Contracting these free halves later with the **transpose** of the fixed resource ket recovers the desired ray, up to a scalar. The remaining tensor is nonzero and a pure stabilizer state up to scale. Indeed Bell and zero preparations, Clifford gates and fixed Pauli projections preserve this property. A commuting projection on a pure stabilizer state is deterministic or zero, and an anticommuting one replaces one generator after clearing the others. Contracting a fixed basis bra just removes a projected product factor.

Order its sites as the reference $R$, then resource halves in gate order and finally the $a+b$ outputs. Its length is

$$m=2a+b+k,\qquad k=\#T\ \text{(including inverses)}\quad\text{or}\quad k=3\,\#\mathrm{CCX}.$$

At a cut between gadgets the contraction factors through at most $q$ live qubits. A Pauli measurement with fixed outcome is a linear map on these wires. The already fixed classical record has no index to sum across the cut. A cut inside a resource group increases log Schmidt rank by at most three, and the end groups are bounded by their sizes. Thus all prefix Schmidt ranks are at most $2^{q+3}$. The order fixes the contraction rule, with consecutive triples for CCX. There is no need to encode the circuit, signs of inverse gates, times, or a feedforward tree separately.

## 2. Counting with an ordered cut bound

Let $r_j$ be the log base two of the Schmidt rank across cut $j$ and $h$ a uniform upper bound. Let $H_j$ be the signed stabilizer subgroup supported on the first $j$ sites. Its binary dimension is $d_j=j-r_j$ since the reduced density matrix is the normalized projector obtained by averaging $H_j$. This follows by tracing the stabilizer expansion of the full projector. One has $r_0=r_m=0$ and $|r_j-r_{j-1}|\le1$, by the two-dimensional site factor, so at most $3^m$ profiles.

Given $H_{j-1}$ embedded in $j$ sites, choose $d_j-d_{j-1}$ additional generators. For each generator, the binary centralizer of the old group has dimension $2j-d_{j-1}$ by nondegeneracy of the symplectic form. Quotienting by the old subgroup removes another $d_{j-1}$ dimensions. Choose a fixed unsigned representative and one sign, as changing representatives by old signed elements leaves the extension unchanged. The number of choices is bounded above by

$$2^{2(j-d_{j-1})+1}=2^{2r_{j-1}+3}.$$

Ignoring dependencies or mutual commutators among new generators only overcounts. There are $m$ additions altogether, and the final signed group uniquely specifies the ray. Thus the count is at most $3^m 2^{(2h+3)m}$. Summing over lengths through $m_{\max}$ costs at most a factor of two by geometric summation.

Take $h=q+3$. If cost $F$ suffices for all tables then, with $s=1$ for adaptive T count and $s=3$ for Clifford plus CCX,

$$bN\le 1+(2q+9+\log_2 3)(2a+b+sF).$$

Since $q\sim L\to\infty$ and $q^2=o(bN)$, this proves the two adaptive bounds throughout the stated regime.

## 3. Helper erasure

The unconditional $C_X$ lower bounds follow by inclusion in $C_F$ and the same finite count with $q=3a-1$ in the narrow case. Here we give a stronger bound in the destructive readout convention. Assume each X measurement releases its helper or resets it to zero before further use. This extra hypothesis matters because a retained X eigenstate can supply a coherent superposition.

For this convention, follow a fixed nonzero refined branch on computational basis inputs. Every input survives by the isometry requirement and stays a basis string up to a scalar on surviving wires. A destructive X readout contributes a phase and a constant magnitude. Track the binary space spanned by the constant one and Boolean wire functions, of dimension at most $q+1$. Free maps can only shrink it. A CCX uses two functions from the current space (at most $2^{2(q+1)}$ choices) and enlarges the available span by at most their one product. Its target and all later affine actions can be forgotten once the next subspace is specified.

After adjoining the product, record a subspace containing exactly the span presented to the next CCX, or at the final output. Record one such restriction also before the first gate. A drop by $d$ from dimension at most $q+2$ takes at most $(q+2)d$ bits, using the common kernel of $d$ linear forms in a canonical basis. The drops sum to at most $T+q+1$ by telescoping over $T$ products. Recording these nonnegative integers in unary with separators therefore costs $O(T+q)$ bits, and the final $b$ functions take at most $b(q+1)$ more. Padding with dummy zero products is allowed in the encoding. Thus

$$bN\le (3q+O(1))T+O(q^2).$$

This also recovers the reversible floor. In particular there is no factor depending on the number of free erasures.

## 4. Reversible upper bound in budget C

Apply the reviewer's paired-row identity in the **wide** regime. Set $a=6j$, $b=\lambda=2^j$, $L=2^{2j}$. The low $2j$ bits select a column. Build its $L$ one-hot indicators using a binary prefix tree. To split a parent indicator $p$ at address bit $x$, compute $px$ on a new zero wire by CCX and XOR it into the parent to leave $p(1+x)$. The root starts at one. This costs $L-1$ products and uses $L$ slots.

Pair the $N/L$ rows by one high bit. Compute the two row flags $r_0,r_1$ for each pair with $O(a)$ CCX, reusing a prefix AND ladder for each equality test after uncomputing its intermediate results. At most $a$ intermediate wires, two flags and two temporary control wires suffice beyond the $L$ indicators. For each data bit, let $A,B$ be its values in those rows, as functions of column. The functions $A,B,AB$ are all XORs of the indicators. Compute $A+r_1,B+r_0$ on the two temporary wires by CNOTs. Apply one CCX to the data bit, undo the controls, and XOR in $AB$. The net addition over the binary field is

$$(A+r_1)(B+r_0)+AB=Ar_0+Br_1$$

since the flags are disjoint. Uncompute the flags after each pair and invert the entire indicator tree at the end. Every address is preserved and all helpers are clean. The cost is

$$\frac{bN}{2L}+O(aN/L+L).$$

The normalized error tends to zero because $a/b\to0$, $q/L\to1$ and $L^2/(bN)\to0$. This gives the claimed upper bound along an allowed sequence, without any assertion about the exact narrow limits.

## Reproduction

Run `python3 check.py` with assertions enabled. It tests the tensor identities, all paired control and target combinations for column tables of widths one through five, and the prefix counts for all stabilizer spaces through three sites, including the multiplicity of signs. These checks illustrate the proof.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
