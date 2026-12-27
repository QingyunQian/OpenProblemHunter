# Inverse-depth energy density for a commuting refinement of the teleportation encoding

## Result

Let $W$ have $n$ wires and $D\ge1$ layers. Start the designated input ancillas in zero and allow an arbitrary witness on the remaining wires. In the teleportation representation of [Anshu, Breuckmann and Nguyen](https://arxiv.org/pdf/2309.16475), use one two-qubit Bell label per wire and layer. I give a list of commuting norm-one projector terms with the same encoded space. They can also be appended to the original parent list. If the average energy in the new list alone is $e$, then for any fixed fault fraction $\varepsilon>0$ the final reduced state is within trace distance
$$
 \min\left(1,\sqrt{\frac{2(D+1)e+2D p}{\varepsilon}}\right) \tag{1}
$$
of a state supported on the required coherent fault span, where $p$ is the total nonidentity probability per teleportation. In particular energy density of order $1/D$ suffices, including arbitrarily spread small violations. The bound holds without a locality assumption. Its relevance depends on the following sufficient conditions for **polynomial locality in D**.

* Bounded-range layers on a fixed-dimensional grid, or more generally polynomial-volume forward cones.
* An arbitrary wiring of two-qubit diagonal gates and single-qubit gates consisting of a constant number of diagonal epochs separated by arbitrary bounded-depth circuits. Inside an epoch one can interleave arbitrary single-qubit monomial gates. This includes non-Clifford angles and wiring with exponentially large directed light cones.
* The same classes with a small global budget of exceptional gates, in the comparison variant at the end.

The proof gives a refinement for these classes. It does not prove polynomial locality on unrestricted circuits.

## The encoding and proposed terms

Identify each Bell label with $I,X,Y,Z$ using a consistent teleportation phase convention. Write $K=nD$, and use a product of $K$ label states
$$
 |\phi\rangle=(|I\rangle+\delta\!\sum_{P\ne I}|P\rangle)/\sqrt{1+3\delta^2},\qquad
 p=3\delta^2/(1+3\delta^2).
$$
Transpose signs can instead be absorbed into the definition of a label. For label string $x$ write $U_x=W_D P_{x_D}\cdots W_1 P_{x_1}$ and set
$$
 V=\sum_x |x\rangle\langle x|\otimes U_x .
$$
This is the teleportation circuit with the Bell outcomes retained coherently. Contracting a pair with a Bell bra inserts its Pauli on the input to the next gate with a common scalar. Weighting by $\delta$ on each nonidentity outcome and normalizing gives the encoded space
$V(|\phi\rangle^{\otimes K}\otimes|0^a\rangle\otimes\mathcal H_{\rm witness})$.
Equivalently this formula defines the refinement, so no postselection or claims about the gap of the original parent are required.

Conjugate the following independent tests by $V$.

1. $I-|\phi\rangle\langle\phi|$ at each label.
2. $|1\rangle\langle1|$ at each initialized input wire.

These are commuting projectors, with common kernel precisely the displayed space and unit gap for the sum. The term list uses only label registers and final wires. If the original positive parent terms are retained as well, the joint kernel is unchanged. In (1) multiply $e$ by the ratio of total term count to new count, bounded by a constant for the original list.

## Low energy implies a small coherent fault count

Conjugate an arbitrary joint state back by $V^\dagger$. Work with its purification, keeping every environment. Let $A$ count ones on the prescribed ancillas and $N$ count nonidentity Bell labels in the label basis. Let $H$ be the independent tests before conjugation. For a single site write $R=I-|I\rangle\langle I|$, $Q=I-|\phi\rangle\langle\phi|$. For every vector, including one with spectator systems,
$$
 \|R v\|\le\|Qv\|+\sqrt p\|v\|.
$$
This follows by splitting at $Q$ and using the norm of $R|\phi\rangle$. Squaring gives $A+N\le 2H+2Kp I$ in quadratic form. No measurement of $H$ or commutation between $N$ and $H$ is assumed.

Project in the common basis of $A,N$ onto $A+N\le\varepsilon n$. The discarded mass is at most $(2(K+a)e+2Kp)/(\varepsilon n)$. If this is below one, normalized projection changes the purification by at most its square root in trace distance. Reapply $V$ and trace all but the output. Every surviving component is a circuit execution with at most $\varepsilon n$ faults. An input one can be made by an initial $X$, and the remaining faults are the recorded Paulis. Coincident errors may combine. Arbitrary coherence and witness dependence are allowed since the target is the **span** of those outputs. Partial trace gives a mixture supported in that span. This proves (1), using $a\le n$. For target distance $\tau\in(0,1)$ it suffices to choose
$$
 p\le\varepsilon\tau^2/(4D),\qquad e\le\varepsilon\tau^2/[4(D+1)] .
$$

## Why the terms have small support

A conjugated label matrix unit between letters $b,c$ is a controlled output operator. Holding the other labels fixed, its output factor is $U_{x[b]} U_{x[c]}^\dagger$. The entire prefix cancels, and the remaining expression propagates a one-wire Pauli product through a common suffix. Other letters of the same layer on different wires cancel too. A conjugated input test propagates $Z$ through the entire labeled circuit. It thus suffices that the propagated operator use polynomially many output wires and depend on polynomially many label bits in a **common** support over all assignments. This gives a term description by the corresponding restricted conjugation circuit on those wires. Each label is two qubits.

For a fixed-dimensional grid of dimension $b$, the spacetime cone has size $O((D+1)^{b+1})$. For a diagonal epoch the following sharper rule applies. Start with an operator on a set $S$ and expand in matrix units there. Controlled by the labels, single-site monomials permute the local basis and contribute phases. A two-wire diagonal gate on a wire in $S$ and one outside contributes only a diagonal factor on the outside wire. Such factors remain diagonal under all later single-wire monomials and commute with all remaining diagonal gates, including those between two outside wires. This argument is pointwise in all control values. Consequently the output support grows to at most $(D+1)|S|$, and the necessary labels lie on those wires through the epoch, at most $D(D+1)|S|$ locations. The bound holds for arbitrary interacting pairs. A bounded-depth block of general two-wire gates enlarges the current support by a constant. Iterating a fixed number of epochs is polynomial, independently of the width.

For example, match binary strings differing in bit $h$ at layer $h$ of a $D$-cube on $2^D$ wires, using controlled phases. The circuit graph cone from one wire spans the entire cube. The support rule only needs that wire, its $D$ neighbours and their labels for one epoch. Local Hadamards before and after the epoch permit a nontrivial interference computation. Thus the result is not confined to polynomial-size graph cones. The terms are specified by polynomial-size circuits on their supports. Explicit dense matrices would have exponential cost in the support size.

## Two robustness variants

First, the proof survives approximating each new projector in operator norm by at most $\eta$ using positive contractions. In (1) use $e+\eta$. The encoded space has energy density at most $\eta$ in the approximants. This allows inverse-depth implementation precision with a strict margin, though exact frustration freeness is then not promised.

Second, suppose a comparison circuit $W'$ on the same wires and layer schedule satisfies the locality criterion and differs from $W$ at $s$ two-wire gates. Use its encoding and checks. A substituted gate can be written as the target gate followed by a linear combination of at most 16 two-wire Pauli products, using at most two wire faults in each summand. Thus the fault span at budget $r$ for $W'$ is contained in the span at budget $r+2s$ for $W$, allowing the final boundary as in the question's source. For $2s\le\varepsilon n/2$, apply (1) with $\varepsilon/2$. This variant certifies the original noisy-output target, but its encoded ground space is that of $W'$. The main exact construction needs no gate substitutions.
