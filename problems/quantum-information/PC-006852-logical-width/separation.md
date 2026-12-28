# A thresholded family separating the criteria

This appendix to the [width note](proof.md) uses a Steane concatenation,
a random stabilizer code and a single controlled-Z. It is separate
from [Shi's affirmative construction](https://github.com/shiy1022/pc6852-cyclic/blob/dc4bc830f957c53cb2734b416ed34076501f7981/proof.md).
It illustrates an obstruction and does not supply candidate universal
generators. We use (1) and (2) of the width note and
[the input-noise estimate (7)](cones.md).


The maximum in (1) can give an obstruction when the ratio $D/d$ and
the minimum disjointness both stay bounded. We give a family of
indecomposable stabilizer codes with two logical qubits. Here
indecomposable means the code subspace does not factor across any
nontrivial partition of physical qubits. We make no claim of
indecomposability under entangling changes of physical coordinates.

**First factor.** Let $r\ge1$, $t=3^r$, and let $A$ be the $r$-fold
concatenation of the seven-qubit Steane code. It encodes one qubit.
All three logical classes have weight $t$ and fractional disjointness
$(7/3)^r$. Indeed for the seed the seven nonzero linear forms on
$\mathbb F_2^3$ give seven weight-three kernels with zero removed.
Each such triple supports any of the three Paulis by the same check
as for the 15-qubit seed, and each point is in three triples. At every
level use the same kernel on all active nodes, choosing independently
across levels. This realizes weight $3^r$ and site probabilities
$(3/7)^r$. Conversely any logical Pauli must act as a nonidentity
logical Pauli on at least three children, by commuting with the
child checks and the outer checks. Induction gives the lower weight
bound. The occupancy bound $w\delta\le 7^r$ gives equality for $\delta$.

For clarity about factorization, if a stabilizer code subspace is a
product, each factor is again a stabilizer code. Trace out the other
factor in the normalized projector, which is the sum of signed
stabilizers divided by the ambient Hilbert-space dimension. Only checks
trivial on the traced wires survive. The reduced support is the
stabilizer subspace on the retained wires. A product code encoding one
qubit must therefore have a factor encoding zero qubits, and no
minimum-weight logical representative can act on that fixed-state
factor. Its restriction there would be a stabilizer, removable at
strictly lower weight. The minimum representatives constructed for
$A$ cover every coordinate. Hence $A$ is indecomposable.

**Second factor.** There exists a one-qubit stabilizer code on
$N=16t$ wires with distance at least $t$. Choose a uniform isotropic
subspace of dimension $N-1$ in the binary symplectic space of dimension
$2N$, and lift a basis to commuting signed checks. The normalizer
space has dimension $N+1$. Each nonzero vector has probability

$$
     \frac{2^{N+1}-1}{2^{2N}-1}<2^{1-N}
$$

of lying in it, by transitivity of the symplectic group on nonzero
vectors. Transitivity follows by extending a nonzero vector and a
symplectic partner to a symplectic basis. With $\alpha=1/16$ the
number of nonidentity Paulis of weight below $t$ is at most

$$
 \sum_{j\le\alpha N}\binom Nj 3^j
 \le 2^{N[H_2(\alpha)+\alpha\log_2 3]} < 2^{N/2}.
$$

Here $H_2$ denotes binary entropy in bits. The binomial bound follows
by weighting the sum with $\alpha^j(1-\alpha)^{N-j}$, which is at
least $2^{-NH_2(\alpha)}$ in that range, and using $3^j\le3^{\alpha N}$.
The strict inequality uses $H_2(x)\le x\log_2(e/x)$ and $48e<256$.
The expected number of such nonidentity normalizer elements is below
$2^{1-N/2}<1$, proving existence. If the code factors, retain the
indecomposable part $B$ carrying its one logical qubit. Every logical
Pauli there extends by identity on the other parts, so its distance is
still at least $t$, and its length is at most $16t$. In particular
every nonidentity class of $B$ has $\delta\le16$.

**Connecting the factors.** Pick one site $u$ of $A$ and one site $v$
of $B$, and let $C=\mathrm{CZ}_{uv}(A\otimes B)$. This is a stabilizer
code because CZ is Clifford. Each endpoint admits a stabilizer of its
own original factor with an $X$ or $Y$ there. Otherwise a single $Z$
commutes with every check. Distance greater than one forces it into the
stabilizer up to sign, splitting off a fixed qubit and contradicting
indecomposability. Conjugate one such stabilizer from each factor by CZ.
The resulting two checks anticommute locally at precisely $u$ and $v$.
A factorizing partition cannot separate the endpoints, since their
restrictions to either side would anticommute. A product code has a
product vector fixed by both checks, which would give a simultaneous
eigenvector of these anticommuting restrictions. If the two endpoints
are instead on the same side, undoing CZ preserves factorization across
that cut. Tracing the normalized product projector to each of $A,B$
then gives a product across the induced cut in each factor, forcing
both original factors to lie wholly on the same side. This leaves no
nontrivial partition.

Use the logical labels inherited by conjugation. Both CZ and its
inverse have spread two. Applying (2) in both directions between the
two codes gives, for $c=w$ or $\delta$,

$$
     \tfrac12 c_{A\otimes B}(P)\le c_C(P)
              \le 2c_{A\otimes B}(P).
$$

The transport proof works unchanged between different codes when the
unitary maps one code onto the other. Consequently

$$
 \frac t2\le d_C\le2t,\quad D_C\le34t,\quad
 \delta_{\min,C}\le32,\quad \delta_{\max,C}\ge\tfrac12(7/3)^r.
$$

The weight ratio $D_C/d_C$ and the global minimum packing are
uniformly bounded. The diverging classwise maximum excludes dense
generators of any fixed spread for all sufficiently large $r$, even
on arbitrarily many identical copies. This also illustrates why a
condition on one well-packed class has a wider range of application.

**Threshold.** For storage, undo CZ, decode the factors separately
and restore CZ if physical re-encoding is wanted. Only ideal recovery
operations are assumed. At local stochastic input rate $p$, the undone
CZ leaves a physical channel on a random set of rate
$q=\sqrt{2p}$ by (7). The decoder never needs that set.

Use ordinary recursive one-error recovery on $A$. A node is declared
bad for analysis if at least two children are bad, with hit leaves
bad. A bad root has a binary tree of $2^r$ distinct hit leaves, with
at most $21^{2^r-1}$ possible witness trees. Its probability is bounded
by $(21q)^{2^r}/21$. For $B$ use minimum-weight Pauli syndrome recovery.
All supports of size below $t/2$ are correctable by distance, and with
$j=\lceil t/2\rceil$ the probability of a larger or equal integer
size is at most

$$
      \binom{16t}{j}q^j \le (32e q)^j.
$$

These bounds require no independence, even across the two factors.
For a good support, every Pauli term is corrected jointly. At each
good concatenation node the successfully decoded children are clean,
with at most one child carrying an arbitrary remaining operator.
Single-error syndrome recovery corrects its Pauli expansion. Keeping
all syndrome registers, each corrected term gives the same original
data state tensored with a term-dependent environment vector. This
extends by linearity to a joint channel on the good support, including
entanglement with a reference. The logical diamond error is at most
twice the sum of the two failure bounds. It tends to zero whenever
$p<1/[2(32e)^2]$. This verifies the stated storage threshold without
requiring efficient decoding.
