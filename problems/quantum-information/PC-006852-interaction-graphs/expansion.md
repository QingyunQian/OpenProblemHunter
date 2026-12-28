# Dense bounded-spread generators require a large expanding subgraph

Partial result for [PC-6852](https://openrsi.foundation/openrsi-physics/commons/p/PC-006852/).

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## 1. Setting and theorem

Consider an exact $[[n,k,d]]$ qubit stabilizer subspace code. Here
$k\ge1$ counts **all** free logical qubits, including any used in
interblock gates. The generators are unitaries on the full physical
register preserving the code, and may have arbitrary complex entries.
For each generator $U$ let $T_i(U)$ be a set of output sites
supporting the full image of the single-input matrix algebra
$U\mathcal M_iU^\dagger$. Suppose that $|T_i(U)|\le s$ and each
output occurs in at most $b$ such sets, for common positive integers
$s,b$. One may take the minimal sets or prescribed upper bounds
satisfying these same degree limits. The generator list need not
be finite.

For a positive word $W$ of length $\ell$, compose the set relations
through its letters. This gives output sets $T_i(W)$ supporting
the image of each input algebra, with sizes at most $s^\ell$ and
at most $b^\ell$ sets through an output. Consider any simple graph
$G_W$ on the output sites in which each $T_i(W)$ induces a connected
subgraph. A canonical choice joins every two distinct outputs that
belong to a common $T_i(W)$. Its maximum degree is at most
$b^\ell(s^\ell-1)$. Another choice, for an ordinary circuit of
disjoint gate layers, is the union of the interaction graphs of its
layers, taking the full forward cones under the layers. Each such
cone is connected because each gate joins its sites to the previous
cone whenever they participate in propagation.

For a graph $J$ write its edge expansion as the largest $\eta$ such
that every nonempty subset $A$ of at most half the vertices has at
least $\eta |A|$ edges to its complement **inside $J$**.

**Theorem.** Suppose $d\ge2$ and the logical generators are dense
in $\mathrm{PU}(2^k)$. Put

$$
  T=\sum_{j=0}^{2k-1}s^j,\qquad h=4+2sT,\qquad
  R=2^{h+k},\qquad L=\binom{4^k-2+R}{R}.
$$

There exists a positive word of length $1\le\ell\le L$ such that
every allowed $G_W$ contains an **induced** subgraph on between
$d$ and $C d$ vertices, where $C=s^\ell T$, with edge expansion
at least

$$
     \eta_\ell=\frac{1}
       {(sb)^\ell C(1+\lfloor\log_2 C\rfloor)} .                \tag{E1}
$$

In particular for fixed $k,s,b$ a bounded-length word must exhibit
a bounded-degree graph with a linearly sized expander in units of
the distance. The constants can be very large, but depend only on
$k,s,b$. There is no bound on $n/d$, no assumption on classwise
disjointness and **no hypothesis on the number field of a native
gate**.

In the physical input model of [#12112](https://github.com/OpenRSI-Foundation/physics-commons/issues/12112),
the two degree bounds are necessary for uniform noise preservation.
To recall why, a generic one-wire unitary hits its full minimal output
cone. For each site in the cone the traceless Hermitian linear
combinations of $X,Y,Z$ whose conjugates miss it are a proper real
linear subspace. A normalized vector avoiding their finite union
gives the desired unitary. Faulting that input with probability
$p$ forces $p\le f(p)^{|T_i|}$. For the $b'$ predecessors of a fixed
output, mutually exclusive one-site faults with probabilities
$\min(p,1/b')$ force $\min(1,b'p)\le f(p)$. Thus a common bound
$0<f(p)<1$ at a fixed positive rate supplies uniform $s,b$.
The argument assumes arbitrary input-site faults and actual physical
support prior to recovery. The proof of the theorem itself needs
only the degree bounds. For arbitrary full-register unitaries the
one-sided cardinality lemma in #12112 also supplies a coarse reverse
bound from $s$ alone.

## 2. Three ingredients

**Short Paulis.** Let $w(P)$ be the minimum representative weight
of a nontrivial projective logical Pauli and $D$ its maximum over
these classes. The weight-filtration argument of #12112 gives
$D\le Td$ under density. For completeness, let $V_t$ be the binary
span of the classes of weight at most $t$. If $V_t=V_{st}$ is
nonzero and proper, the complex span of the logical Paulis in $V_t$
is a proper unital matrix algebra. Each generator maps it into itself.
Indeed, the conjugate of a weight-$t$ or lighter representative
has physical support of size at most $st$. A Pauli expansion on
that support and compression to the code yield only logical Paulis
of weight at most $st$, since terms anticommuting with some check
compress to zero. Multiplicative closure gives the assertion for
the algebra, and equality follows by dimension. This contradicts
density because all nonidentity Hermitian Pauli labels are mutually
unitarily conjugate. Thus dimensions of $V_{s^j d}$ grow strictly
until $2k$. We can choose an independent basis of weights at most
$d,sd,\ldots,s^{2k-1}d$. Multiplication gives $D\le Td$.

**Cleaning and hierarchy.** We use $\mathcal C_j$ and the elementary
cleaning and transversal lemmas proved in
[the one-qubit note, §3](proof.md#3-a-hierarchy-test-after-cleaning-a-separator).
Those two lemmas are independent of $k$. Every Pauli can be cleaned
from any set of size below $d$. A code-preserving operator factoring
as unitaries on $m$ disjoint sets of size below $d$, with identity
elsewhere, acts logically in $\mathcal C_{m+1}$. The latter follows
by cleaning one region in each successive group commutator with
a logical Pauli. This step is a standard transversal hierarchy
argument, related to [Jochym-O'Connor, Kubica and Yoder](https://arxiv.org/abs/1710.07256).

**Uniform escape from the hierarchy.** By the
[arithmetic appendix, §3](arithmetic.md#3-a-uniform-bound-on-a-word-escaping-the-hierarchy),
if all generators are in $\mathcal C_h$ and the generated projective
group is infinite, some positive word of length at most $L$ lies
outside $\mathcal H=\bigcup_j\mathcal C_j$. The appendix proves
this using [Wang and Zhang, Lemma D.13(1)](https://arxiv.org/pdf/2610.06402#page=23)
on finite-level involutions and an argument about transfer matrices
over a fixed field. Importantly the field is obtained from the
logical hierarchy level $h$ itself.

## 3. Cleaning a fragmented graph

Fix a word $W$ of length $\ell$. Put

$$
    S=s^\ell,\quad B=b^\ell,\quad C=ST .
$$

Fix a physical representative $P'$ of weight at most $Td$ for
each nonidentity logical $P$. Write $X=WP'W^\dagger$ as a product
of commuting factors $F_i$ obtained from its occupied sites $i$.
Each is supported in $T_i(W)$. Let $H$ be the union of these
particular sets, so $|H|\le Cd$.

Suppose a vertex set $J\subset H$ of size below $d/(SB)$ leaves
every component of $G_W[H]-J$ of size below $d$. Take the union
$E$ of the active sets $T_i(W)$ meeting $J$. At most $B$ such
sets meet a fixed vertex, and each has size at most $S$. Hence
$|E|\le SB|J|<d$. For every logical Pauli $Q$ take a representative
$Q'$ cleaned off $E$. All $F_i$ with $T_i(W)$ meeting $J$ cancel
from $[X,Q']=XQ'X^\dagger(Q')^\dagger$, by commutation with
$Q'$ and the other factors. Each remaining $T_i(W)$ lies wholly
in a single surviving component, by the connectivity assumption.
Consequently $[X,Q']$ factors over those components.

Merge components greedily whenever a pair has combined size below
$d$. All merged regions have size below $d$ and at most one has
size below $d/2$. Their count is at most $1+2C$. The transversal
lemma implies $[\bar X,Q]\in\mathcal C_{2+2C}$ for every $Q$,
where a bar denotes the induced logical operator. Multiplying
on the right by $Q$ and using the hierarchy definition gives
$\bar X\in\mathcal C_{3+2C}$. If such a cut is available separately
for every $P$, then

$$
                       \bar W\in\mathcal C_{4+2C}.               \tag{E2}
$$

The sets $H,J,E$ and the choice of $Q'$ may depend on $P$.
There is no requirement of simultaneous cleaning across different
Paulis. The bound in (E2) is uniform over them.

## 4. From the failure of the cut to expansion

If (E2) fails, some $G_W[H]$ as above needs at least $d/(SB)$
vertices removed to leave components of size below $d$. It has at
least $d$ and at most $Cd$ vertices. We show it contains an induced
subgraph on at least $d$ vertices of expansion at least (E1).

Suppose otherwise. Recursively split any current part of size at
least $d$ using a nonempty smaller side $A$ of size at most half
whose cut has fewer than $\eta_\ell |A|$ edges in the current
induced graph. Stop when all parts have size below $d$.
Charge $|A|$ to the vertices of the smaller side at each split.
A vertex is charged at most $1+\lfloor\log_2 C\rfloor$ times, since
each charge at least halves its current part and the last charge
must begin in a part of size at least $d$. The number of all cut
edges is therefore strictly smaller than

$$
          \eta_\ell Cd(1+\lfloor\log_2 C\rfloor)=d/(SB).
$$

Selecting one endpoint per cut edge leaves no edges between final
parts and gives a forbidden vertex removal. This proves the expansion
assertion.

To finish the theorem, if some generator lies outside $\mathcal C_h$,
use that one-letter word. Here $4+2C=h$, so (E2) fails. If every
generator lies in $\mathcal C_h$, apply uniform escape. The resulting
word is outside every hierarchy level, hence violates (E2) at its
own length. Both choices are independent of the graph chosen to
connect the prescribed cones, as required.

## 5. Consequences for gate layouts

* **Uniformly separable interaction graphs.** Suppose each instance
  has an interaction graph on its wires and every generator has a
  circuit of uniformly bounded depth and arity using only gates
  connected in that graph. The graph need not describe the code
  checks. If all large induced subgraphs of this layout have edge
  expansion tending uniformly to zero as their size grows, then
  increasing distance at fixed $k$ precludes density. Use full
  circuit cones and the same layout for every $G_W$. The uniform
  expansion bound in (E1) for $\ell\le L$ contradicts that hypothesis.
  In particular, bounded-degree layouts with uniformly sublinear
  balanced vertex separators on all induced subgraphs satisfy it.
  Indeed deleting $o(m)$ vertices leaving components of size at
  most $2m/3$ yields an edge cut of size $o(m)$ with both sides of
  order $m$. Take one such component of size at least $m/4$ if
  present, or combine smaller components until reaching $m/4$.
  In either case put deleted vertices on the complementary side.
* **Two permitted matchings at arbitrary fixed $k$.** Suppose every
  generator is a single physical matching layer and its edges belong
  to one common graph of maximum degree two. This includes allowing
  two fixed matchings and arbitrary gates on their edges. Use
  $s=2$, $T=2^{2k}-1$, $h=4+4T$ and the displayed $L$ in §1.
  Under density each single generator is in $\mathcal C_h$ for
  $d\ge3$, since its action on a Pauli of weight at most $Td$ is
  a transversal product on disjoint pairs or singletons totaling
  at most $2Td$ sites. Merge them as in §3. Uniform escape supplies
  a word of length at most $L$ outside the hierarchy. Applying the
  [interval separator lemma](proof.md#3-a-hierarchy-test-after-cleaning-a-separator)
  to all logical classes of this word shows the necessary bound

  $$
                       d\le 4L(4L-1)T .
  $$

  For otherwise every conjugated Pauli would be at a finite
  hierarchy level, and there are finitely many labels, forcing the
  word into the hierarchy. The much smaller ceiling $d\le96$ in
  the [one-qubit theorem](proof.md) allows **arbitrarily many**
  different matchings. Its use of two members at a time is specific
  to the one-qubit argument.
* **One logical qubit, general spread.** The one-qubit composition
  test in [§4](proof.md#4-single-qubit-axes) shows that a dense
  library has a word $W$ of length at most three with no Pauli
  axis sent to a Pauli axis. The two lightest classes have weights
  at most $sd$ by the first step of the weight argument. If both
  conjugates passed the cut test of §3, the two-column test would
  make $W$ semi-Clifford. Therefore (E1) holds for some
  $\ell\le3$ with the improved $C=s^{\ell+1}$. In particular, for
  $s=b=2$ the bound is $d\le |H|\le16d$ and
  $\eta_\ell\ge1/5120$. No arithmetic argument is needed in this
  particular case.

## 6. Interpretation

The conclusion is a necessary condition on generator influences.
The stabilizer checks may have arbitrary geometry. It gives a restriction
even in the regime where all classwise disjointnesses are bounded.
Large expanding influence subgraphs are allowed by the problem.
No converse is proved for such layouts. In particular this does not
resolve the existence question at fixed width for unrestricted
bounded-spread generators. The new proof combines the weight argument
of [#12112](https://github.com/OpenRSI-Foundation/physics-commons/issues/12112)
with cleaning restricted to the support of one short representative,
a fixed-field hierarchy test and a finite-length extraction of an
expanding subgraph. It uses no assumption of bounded compilation
length for arbitrary targets.
