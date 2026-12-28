# Continuous control under bounds on physical influence

This appendix to the [width note](proof.md) applies the tangent-space
and semialgebraic argument of [Lu and Liu, Theorems 1 and 2](https://arxiv.org/pdf/2612.02000v2#page=2)
to exact operator supports of full physical unitaries. Their theorems
address circuit depth and arity, including a sharp depth threshold.
Here no circuit or gate decomposition is given. The additional step
is to bound the Pauli terms of a tangent generator directly by the
intersection graph of single-input supports. We make no sharpness claim.
The [construction of Shi](https://github.com/shiy1022/pc6852-cyclic/blob/dc4bc830f957c53cb2734b416ed34076501f7981/proof.md)
requires only discrete generators whose products are dense. Its
affirmative answer is compatible with the finiteness result here.

## Statement

Let $V$ encode any finite-dimensional subspace of $n$ physical qubits.
Assume operators supported on fewer than $d$ sites compress to scalars.
Consider the set of all code-preserving physical unitaries with forward
and reverse cone sizes at most $s$ and $b$, respectively, as defined in
the [noise appendix](cones.md). No stabilizer assumption is needed.
If

$$
             1+\min\{s(b-1),b(s-1)\}<d,                        \tag{10}
$$

the set of logical actions of individual such unitaries modulo phases
is finite. Consequently if merely the forward cone is bounded by a
fixed $s$ in a family with $d\to\infty$, each sufficiently large code
has only finitely many projective logical actions from such a single
application. Use $b=B_s(1)$ from the noise appendix. No bound on the
number of those actions uniform in code size is asserted. Products of
unbounded length need not satisfy the same cone bounds.

## Proof

Fix an allowed incidence graph, with edges from input $i$ to each
output in $T_i$. Allow the actual supports to be subsets of the
specified sets. There are finitely many such graphs for fixed $n$.
Let $U(t)$ be a differentiable path of code-preserving unitaries with
that support constraint, and put

$$
                 H=i U^\dagger\dot U.
$$

For each single-site Pauli $P_i$ one has

$$
          [H,P_i]=i U^\dagger
             \frac{d}{dt}\big(U P_i U^\dagger\big) U.
$$

The derivative inside the parentheses is supported on $T_i$, since
that linear space of matrices is fixed along the path. The right side
is supported on $N_i=\{j:T_j\cap T_i\ne\varnothing\}$ by reverse
influence. The set $N_i$ contains $i$ and has size at most
$1+s(b-1)$.

Expand $H$ in the physical Pauli basis. For each nonidentity term with
nonzero coefficient and for each $i$ in its support, take a $P_i$ that
anticommutes with its local Pauli factor. In the commutator this term
survives with **unchanged support**, because the product of two distinct
nonidentity single-site Paulis is another nonidentity Pauli up to phase.
There is no cancellation since right multiplication by $P_i$ is a
bijection on Pauli labels. Hence the support of that term lies inside
$N_i$ for every such $i$. In fact it is a clique of the graph in
which two inputs are adjacent when their forward supports intersect.

If $1+s(b-1)<d$, every Pauli term of $H$ compresses to a scalar.
Writing $W(t)=V^\dagger U(t)V$ and using exact code preservation gives
$i W^\dagger\dot W=V^\dagger H V$, a scalar. The projective logical
action is constant along the path. If instead $1+b(s-1)<d$, apply
the same argument to the inverse path with the transposed graph,
which also makes the original projective action constant.

Finally, for a fixed graph the unitary and code-preserving equations
are polynomial in real and imaginary matrix entries. The support
constraints are polynomial too, by requiring each $UP_iU^\dagger$
to commute with all single-site Paulis on the complement of $T_i$.
Thus the permitted unitaries form a semialgebraic set. As in
[Lu and Liu, proof of Theorem 1](https://arxiv.org/pdf/2612.02000v2#page=2),
use a finite partition into connected smooth semialgebraic strata.
Any two points in a connected smooth stratum can be joined by a
piecewise smooth path in it. The logical action is therefore constant
up to phase on each stratum. Taking the finite union over all strata
and all graphs proves (10).

The same proof gives a more specific test for a prescribed graph.
It is enough that either the input intersection graph or its
output-side counterpart has clique number below $d$. This test uses
operator supports before recovery and says nothing about thresholds
for faults arising inside an implementation.
