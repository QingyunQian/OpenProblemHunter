# Per-generator noise control and a fixed-qubit obstruction in a growing holographic code

Proposed solution to [PC-6854](https://openrsi.foundation/openrsi-physics/commons/p/PC-006854/).

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## 1. Result and conventions

This is a partial result under the tile-and-open-leg definition and per-generator convention. The logical actions vary with radius. Section 10 rules out a uniform universal logical set on any fixed finite collection of old inputs in this family. One fixed assignment of
stabilizer tensors to the regular hyperbolic $\{5,4\}$ tiling has the
following properties at **every** complete corona after finite
initialization.

* The boundary is a qubit stabilizer code. All interior logical legs
  already introduced are free inputs and remain protected thereafter.
  Their number $k$ grows without bound. There are no gauge inputs.
* The whole encoded register has a positive threshold for local
  stochastic boundary errors. One sufficient storage rate is
  $p<1/1575$.
* The disjointness in the question satisfies $D<14$.
* Six unitary generators preserve the same code and generate a dense
  subgroup of $\mathrm{PU}(2^k)$. Each is a circuit of at most two
  matching layers of gates on at most two physical qubits. Each
  maps stochastic input errors of rate $p$ to actual output errors
  of rate at most $\sqrt{2p}$ before recovery for $p<1/2$.
  An optional model with faults also after gates and idles gives
  $\sqrt{4p}$ for $p<1/4$.

Tensors may be site dependent. We use same-corona bonds and fixed
stabilizer states on some boundary wires. Every outer leg counts as a
physical qubit. Every complete corona is a Clifford isometry on
its old boundary inputs and any new bulk input. Individual tiles
are stabilizer tensors and need not be radial isometries.
The network specifies the code without postselection. The construction assumes
unrestricted connectivity on the boundary and ideal ordinary
recovery between generator applications. Compilation lengths may
depend on the radius. No geometric locality of boundary gates,
positive rate, fixed logical width, fast decoder or threshold for
faulty recovery is claimed.

**Earlier work.** [Denis Titov, #7881](https://github.com/OpenRSI-Foundation/physics-commons/issues/7881)
already gave a thresholded nested family with bounded disjointness.
His example rules out universal bounded-spread unitary gates on
that family. We use his [corona wiring in §4](https://github.com/DTitovAI/physics-commons-research/blob/e7a39ef3c61e9cd3c14d0201ab99acb590c97869/pc-6854-nested-stabilizer/proof.md#4-a-single-tiling-for-every-cut).
[Yueheng Shi, #11041 on PC-6852](https://github.com/OpenRSI-Foundation/physics-commons/issues/11041)
introduced storing intermediate encodings on independent logical
qubits, the protected Hadamard path, and a universal per-generator
construction on a growing register. We use his
[seed codes, path and error arguments](https://github.com/shiy1022/pc6852-cyclic/blob/dc4bc830f957c53cb2734b416ed34076501f7981/proof.md).
The steps added here are an excursion through a linear-distance code,
an infinite path with a moving interval of occupied encodings,
the introduction of protected inputs by coherent teleportation
along two arcs, and a fixed number of generators on every such
interval. Here universality means projective density at each radius
on the whole free logical register. Thus the answer depends on the family. Bounded disjointness
and a threshold allow universality in this sense and do not force it.

## 2. Encodings used on a path

An encoding in this section is a Clifford isometry from one qubit,
with all other inputs fixed to zero. Its image will be called a slot.
Slot lengths can be enlarged by adjoining zero wires. This convention
does not change the logical action.

### Two small CSS encodings

For $m=3,4$ the coordinates are the nonzero vectors of $\mathbb F_2^m$.
Let $A_m$ be the space of evaluations of linear forms and $J_m$ the
all-ones vector. Following Shi, encode a bit by

$$
  |b\rangle\longmapsto |A_m|^{-1/2}
          \sum_{a\in A_m}|a+bJ_m\rangle .
$$

The $X$ checks span $A_m$ and the $Z$ checks span
$(A_m+\langle J_m\rangle)^\perp$. A pure logical $X$ has support
vector in $J_m+A_m$ with minimum weight $2^{m-1}-1$. A pure logical
$Z$ is an odd subset whose labels sum to zero, with minimum weight
three. A mixed Pauli cannot lower the weight of either component.
Thus both codes have distance three. Pairwise CNOT between equal
encodings realizes logical CNOT by adding uniform cosets.

For $m=3$ one has $A_3^\perp=A_3+\langle J_3\rangle$, by parity of
intersections and dimension. The binary Fourier transform of the
coset state yields exactly the Steane logical Hadamard, with signs
$(-1)^{b\,\mathrm{wt}(x)}$ on $x\in A_3^\perp$.
For $m=4$ the even coset weights are 0 and 8, and the odd ones are
15 and 7. Hence bitwise $T=\operatorname{diag}(1,e^{i\pi/4})$
implements $T^\dagger$.

Write $B_r$ for $r$ concatenated levels of the 15-qubit code and
$n=15^r$. The code $B_{r+1}$ can be viewed as the 15-qubit outer
encoding followed by fifteen inner $B_r$ blocks. Equivalently append
one level at every physical leaf of $B_r$. CNOT remains transversal,
and bitwise $T^{(-1)^r}$ implements logical $T$ on $B_r$.
There is a Clifford encoder $E_r$ on $n$ wires using $O(n)$ elementary
gates. At the seed prepare four plus states, then apply an invertible
binary map sending the corresponding axes to a basis of $A_4$ and
the data axis to $J_4$. Basis completion and CNOT elimination suffice.
Repeat at every node of the encoding tree. Wire order and the data
axis are fixed throughout.

### A one-qubit code of linear distance

For each $n=15^r$, $r\ge1$, fix a stabilizer code $C_n$ encoding one
qubit with distance $d_n> n/6$, with a Clifford encoder $F_n$ of
length $O(n^2)$. A short counting proof suffices since we will
protect the other six positions while changing any one inner code.

Take a uniform $(n-1)$-dimensional isotropic space in
$\mathbb F_2^{2n}$ as the stabilizer space. Its symplectic orthogonal
has dimension $n+1$. Each nonzero vector has probability
$(2^{n+1}-1)/(2^{2n}-1)<2^{1-n}$ of lying in that orthogonal, since
any nonzero vector extends to a symplectic basis. Put $\alpha=1/6$.
The number of nonidentity Paulis of weight at most $\alpha n$ is
bounded by

$$
  2^{n(H_2(\alpha)+\alpha\log_2 3)}<2^{11n/12}.
$$

Indeed, for $j\le\alpha n$ use $3^j\le3^{\alpha n}$ in the binomial
sum and $\alpha^j(1-\alpha)^{n-j}\ge 2^{-nH_2(\alpha)}$, where $H_2$
is binary entropy in bits. The strict bound follows from
$2^{6(H_2(1/6)+(\log_2 3)/6)}=3\cdot 6^6/5^5<2^{11/2}$, which
can be checked by squaring. The expected number of such vectors in
the normalizer is below $2^{1-n/12}<1$ since $n\ge15$. This even permits exclusion
of low-weight stabilizers. One may choose the first passing
row-reduced basis in a fixed binary order, with positive generator
signs. To encode, eliminate one check at a time by local Clifford
basis changes and CNOTs reducing a Pauli string to one $Z$. The
remaining commuting checks can be cleared from that position by row
operations. Correct signs and reverse the elimination. This costs
$O(n^2)$ gates and fixes a logical frame. No efficiency of the
classical search is needed. For example, at $n=15$ one can also use
an explicit seed. On the 15-cycle put $K_i=X_iZ_{i-1}Z_{i+1}$ and
take consecutive products $K_iK_{i+1}$ along a path of fourteen
edges. The X projections give rank fourteen. Commutation with these
checks forces the fifteen commutation bits against the $K_i$ to be
constant. A Pauli on at most two sites cannot give all ones since
each site meets only three $K_i$. For the zero pattern it is a product
of $K_i$, by their full rank and commutation. A product with one
center has weight three. A product with two centers has a neighbor
outside the two centers hit only once, so also has weight at least
three. More centers already have more than two X entries. Thus the
minimum normalizer weight is three and $K_0$ is logical by odd X parity.

## 3. An infinite path of one-qubit encodings

Write the path as $V_0,V_1,\ldots$, and put $a_1=0$. Each step
acts by at most one elementary one- or two-wire Clifford $G_j$,
including identity, with

$$
                  V_{j+1}=G_j V_j .                             \tag{1}
$$

When widths differ, both sides of (1) are padded to the larger
width first. Later padding remains outside the gate. Fix a nested
wire order so that a new leaf encoder uses an existing data wire and
fourteen fresh zero wires, with that data wire retained among the
outputs. This needs no nonlocal ordering change. Equivalently use
explicit swaps, each decomposed into three CNOTs.

Level $r$ starts at $V_{a_r}=B_{r+1}$ on $15n$ wires. The following
instructions specify the path up to $a_{r+1}$.

1. Include an identity step to give two consecutive copies of
   $B_{r+1}$. Change the 15-qubit outer encoding to the seven-qubit
   Steane encoding on positions 1 through 7, one plus and seven zeros.
   This is the binary transformation in Shi's §3. Send a basis of
   $A_4$ to a basis of $A_3$ on the first seven positions and the
   eighth coordinate vector, and send $J_4$ to $J_3$ padded by
   zeros. Both lists of five vectors are independent. Extend them
   to bases and use a fixed CNOT decomposition of the binary map.
   Each outer CNOT is implemented by the $n$ pairwise CNOTs on the
   intact $B_r$ blocks. Include each physical CNOT as a separate
   path step.
2. While the outer code is Steane, change its seven inner blocks from
   $B_r$ to $C_n$, one at a time. On the selected block execute
   $E_r^\dagger$ and $F_n$ with the same data axis. Record every
   elementary step. At the encoding $V_{c_r}$ where all seven are
   $C_n$, reverse the entire excursion back to the seven $B_r$ blocks.
   The remaining eight positions are untouched.
3. Carry out Shi's protected Hadamard. On the seven Steane positions
   in turn, decode $B_r$, apply a Hadamard to the data axis and
   re-encode it. Complete one position before starting the next.
   Then undo the outer conversion from step 1. At the resulting
   index $h_r$ the isometry is

   $$
                   V_{h_r}=V_{a_r}H.                             \tag{2}
   $$

   In particular the two slot codespaces agree even though their
   input frames differ. We ignore overall phases.
4. Reverse the steps from $a_r$ through $h_r$, restoring the original
   logical frame and encoding. Then encode every physical leaf by the
   15-qubit seed, one elementary gate at a time, using fresh zeros
   as above. The end is $V_{a_{r+1}}=B_{r+2}$, which starts level
   $r+1$.

Use the quadratic elimination above and fix a serial order in each
instruction. The total number of steps is $O(n^2)$ because
the number of outer positions is constant. Hence $a_{r+2}=O(n^2)$
also, by the geometric sum over all levels up through $r+1$.

## 4. A schedule that retains every previously introduced input

A live slot is a freely occupied copy of some $V_j$. It carries its
own logical input and has a list of boundary wires. Distinct slots
have disjoint lists. Many slots can have the same index without
identifying their data. Additional wires are in known stabilizer
states independent of the logical register.

At checkpoint $r$ there are $1+a_r$ slots at $a_r$ and exactly one
at each index from $a_r+1$ through $a_{r+1}$ inclusive. The number
of slots is $1+a_{r+1}$. Start at checkpoint one
with one slot per index, following finite initialization.

To pass to checkpoint $r+1$, perform the following in order.

* Add one new free slot at every next index, in increasing order from
  $a_{r+1}+1$ through $a_{r+2}$. Section 5 explains how to prepare each
  such slot using only fixed states before the one layer on which its
  logical input is introduced. During this extension the whole level
  $r$ remains occupied.
* For $j=a_r,\ldots,a_{r+1}-1$ advance every slot still at $j$,
  one at a time, to $j+1$ using (1). This changes the encoding of the
  same freely occupied qubit. It never deletes a logical input.
  At every cut the occupied indices form an integer interval, and
  during this phase the whole level $r+1$ remains occupied. The last
  advance gives the next checkpoint.

During stage $r$ between these checkpoints every live index lies in
$[a_r,a_{r+2}]$ and the live count is at most $1+a_{r+2}=O(n^2)$.
There is always an entire level, including its marked indices
$a_\ell,a_\ell+1,c_\ell,h_\ell$, present for $\ell=r$ or $r+1$.
Use one common padded width for current live slots and any impending
addition. Before an increase, reserve more fresh zeros for every live
slot. This can be done over finitely many layers before the wider
encodings are needed. During the wait the previous padding still
works. The inclusion of additional zero axes is a choice of wire lists
and requires no data operation.

## 5. One nested hyperbolic network

We detail the wiring because a separate code chosen afresh at each
radius would not prove the assertion.

### Coronae and elementary operations

Use the regular right-angled pentagons of the $\{5,4\}$ tiling.
As in [Titov, §4](https://github.com/DTitovAI/physics-commons-research/blob/e7a39ef3c61e9cd3c14d0201ab99acb590c97869/pc-6854-nested-stabilizer/proof.md#4-a-single-tiling-for-every-cut),
one step adds all tiles incident to the previous disk at an edge or
vertex. The new tiles form a cycle. An edge tile has one inward edge,
two cycle edges and two outward edges. A tile inserted at a right
angle has two cycle edges and three outward edges.

Here is the geometric induction. The boundary of the initial pentagon
has only right angles. Glue one tile to each boundary edge. At an old
angle $\pi$ the two new neighbors meet along one side, and at an old
angle $\pi/2$ insert one further pentagon between the two neighbors
to complete four sectors. This annulus yields outer angles $\pi$ at
outer endpoints of shared cycle edges and $\pi/2$ at other corners.
To see that the abstract disk has no identifications in the plane,
develop the faces by reflection. The disk is simply connected and
four sectors close at every interior vertex. Development is locally
isometric to a convex region near each point, including on the
boundary. A shortest path in the compact disk therefore develops to
a local geodesic, hence a geodesic in the hyperbolic plane. Distinct
endpoints have distinct images. Every step includes all edge neighbors,
so the disks exhaust the tiling.

Give each edge one qubit. Each old boundary wire ordinarily continues
through its edge tile to the first of the two outward legs in a fixed
clockwise order. Every surplus leg is initialized to zero. Thus the
number of boundary wires at least doubles at each step, and retaining
all old wires leaves arbitrarily many fresh zeros available after a
finite wait. We may serialize any finite list of one-wire Clifford
gates and CNOTs, with one operation per corona. For a single-wire gate
replace the wire by its Clifford tensor. For a CNOT use the clockwise
arc from the control edge tile to the target edge tile. Pass the
control bit outward and also along the arc, route the arc bit through
intermediate tiles separately from their radial wires, and XOR it
into the target output at the target tile. Use fixed zeros on unused
cycle bonds at both ends. The arc has a unique consistent internal
bit for each control value, so the contraction yields the coherent
CNOT by linearity. When no CNOT is needed, all cycle bonds may be fixed
to zero. These wire, copy and parity tensors are stabilizer tensors,
as are zero preparations and Clifford gate tensors.

### Introducing a logical qubit by a deterministic Clifford corona

We give the full wiring of the layer that first opens a new logical
leg. The **whole corona**, regarded as a map from the old boundary
and the new input to the next boundary, is an isometry even on arbitrary
old boundary states. We use only one qubit per cycle bond. The idea
is coherent teleportation into a prepared encoded Bell state, with
the two Pauli controls routed along opposite arcs of the same cycle.

Fix the desired padded slot isometry $V=V_j$. Take a minimum-weight
nonidentity logical Pauli representative $P$ for this slot, and choose
one site $z$ in its support. A representative $Q$ of an anticommuting
logical class can be chosen with

$$
         \operatorname{supp}(P)\cap\operatorname{supp}(Q)=\{z\}.
                                                               \tag{3}
$$

Indeed, put $I=\operatorname{supp}(P)\setminus\{z\}$. Its size is
strictly below the slot distance. To see the cleaning step directly,
let $S$ be the binary symplectic stabilizer space and $S_I$ its
projection onto $I$. Each element of $S_I^\perp$, extended by zero
off $I$, is in the normalizer and thus in $S$ by distance. The
restriction of any logical representative to $I$ therefore commutes
with $S_I^\perp$ and belongs to $S_I$. Multiplying by a stabilizer
clears $I$. Applying this to the anticommuting class forces the sole
remaining overlap at $z$.

Choose signs and a single-qubit Clifford $D$ so that
$P V=V D X D^\dagger$ and $Q V=V D Z D^\dagger$. This is possible
since $V$ is a Clifford encoding of one qubit and the images of
$X,Z$ can be any anticommuting Hermitian one-qubit Paulis.
Reserve fresh boundary wires for a reference $R$ and for every
coordinate of $V$. In the cyclic order of these selected wires,
place $R$ first, then the sites of $P$ other than $z$, then $z$,
then the sites of $Q$ other than $z$. Sites outside the union of the
two supports may be placed anywhere. This is a choice of correspondence between
the slot labels and fresh wires. It is possible because the number
of spare wires grows without bound. Continuing the selected wires
radially through subsequent coronae preserves their cyclic order.
Other wires interspersed among them create no obstruction.

While all live slots pass outward unchanged, use the elementary
operations above to prepare the fixed stabilizer state

$$
       |\Omega\rangle =
               2^{-1/2}\sum_{x=0}^1 |x\rangle_R V D|x\rangle .
$$

Make an ordinary Bell pair on $R$ and the data axis, apply $D$ to
the data axis and then a Clifford encoder for $V$ on the reserved
data wires. Section 3 gives such an encoder by starting from $V_0$
and following the path to $V_j$. This may take many complete
coronae. There is **no** new open logical leg during preparation.
All preparation wires are in a fixed state independent of the
previous logical inputs, even though the reference is unencoded.

In the next corona, on the edge tile for $R$ introduce the new
open bulk leg $L$ pointing into the tile, distinct from all outer
edges. On $L$ apply $D^\dagger$, then perform CNOT from $L$ to $R$
and finally $H$ on $L$. Write the two computational output labels
as $a,b$ in that order. These are coherent controls. Keep both as
the two radial outputs of this tile. Also copy $b$ onto the clockwise
cycle edge and $a$ onto the counterclockwise cycle edge by ordinary
binary equality tensors.

The two arcs end at the edge tile for $z$. Each intermediate tile
passes its arc bit unchanged along the cycle. On the clockwise arc
control the local factor of $P$ by $b$, and on the counterclockwise
arc control the local factor of $Q$ by $a$. All unrelated radial wires
pass through unchanged. At $z$ use both incoming cycle bits and apply
$Q_z^a P_z^b$ to its radial wire, with the rightmost factor applied
first. The control paths end here. If a global minus sign is needed
for a Pauli representative, apply a phase $(-1)^b$ or $(-1)^a$ at
the source accordingly. The arcs share only their endpoints, and
(3) ensures that no intermediate tile needs both bits.

These are stabilizer tensors. The source is Clifford with fresh zeros
and two CNOT copies. Passing a bit and applying a controlled one-qubit
Pauli are Clifford operations. At the endpoint the two bit indices
may be summed out after control by contracting with unnormalized plus
bras. For fixed $a,b$ on the source **radial** outputs there is exactly
one internal assignment of all cycle bits. Thus the contracted map
is precisely the initial two-qubit change of basis followed by
the controlled unitary $Q^a P^b$, with $a,b$ retained at the source.
Together with fresh zeros it is a Clifford isometry on the full
input space. The local termination of the arc indices introduces
no physical measurement, projection or probabilistic branch.
As in the CNOT wiring, individual tensors need only be stabilizer
tensors. One may use computational-basis equality contraction on
bonds and absorb any scalar normalization into the local tensors.

On the prepared input, the state after the source basis change,
before controlled correction, is

$$
 \frac12\sum_{a,b=0}^1 |a,b\rangle
      V D X^b Z^a D^\dagger|\psi\rangle
  =\frac12\sum_{a,b=0}^1|a,b\rangle P^b Q^a V|\psi\rangle .
$$

The correction gives exactly $|+\rangle|+\rangle V|\psi\rangle$.
This is an isometry identity and hence works with any entanglement
among the new input, the existing inputs and an external reference.
The two source outputs are now fixed spectators. At the very first
cut with $L$ present the entire logical qubit occupies $V_j$.
By induction the boundary encoding at every cut factors, up to the
wire lists, as all the live slot isometries and a fixed pure stabilizer
state on the remaining wires. No previously assigned tensor changes.

For initialization use one free input at the center continued to one
boundary leg with zeros elsewhere. Encode that input into $V_0$ and
add the remaining slots for checkpoint one by the above procedure.
All these operations take finitely many layers. Each subsequent stage
also takes finitely many layers and contains at least one new layer.
Thus $r$ tends to infinity along the entire sequence of coronae. The
construction needs no promotion of gauge qubits and no omission of
any intermediate preparation or gate cut.

## 6. Storage threshold at every cut

Use the model in which the random support $F$ satisfies
$\Pr[A\subseteq F]\le p^{|A|}$ for every specified set $A$.
Conditional on $F$, allow an arbitrary joint quantum channel on $F$
tensored with identity on its complement. Recovery knows the radius
and the corresponding slot indices but has no access to $F$.
Discard the spectator wires, including any preparation in progress
and the padding. They are in a fixed state independent of the live
inputs before noise. Even for a joint channel this leaves a channel
supported on the hit live wires. If physical re-encoding is wanted,
the decoder restores the prescribed spectator state.

### Two inner recovery bounds

At local stochastic rate $q$, an intact $B_\ell$ block is recovered by
the ordinary recursive single-error decoder. In a support analysis
mark hit leaves bad, then mark a node bad if at least two children
are bad. A bad root needs a tree of $2^\ell$ distinct hit leaves with
at most $105^{2^\ell-1}$ choices, giving the bound

$$
              u_\ell(q)=\frac{(105q)^{2^\ell}}{105}.             \tag{4}
$$

This is Shi's concatenated witness estimate. A good node has only
one potentially bad child after the successful lower recoveries.
The single-error recovery corrects that whole error space. On $C_N$,
$N=15^\ell$, use a minimum-weight Pauli syndrome decoder. Fewer
than $N/12$ hit positions are always correctable. For
$j=\lceil N/12\rceil$ the failure bound is

$$
             v_\ell(q)=\binom Nj q^j\le(12e q)^j.                 \tag{5}
$$

Both bounds concern supports on which an entire error space is
corrected. In a coherent form of the decoder, each corrected Pauli
term gives the original data tensored with a term-dependent syndrome
state independent of the data. This also follows recursively from
the good-node argument. Expand an arbitrary joint operator over
several good blocks as a linear combination of tensor products of
Paulis. The same factorization holds with a joint environment, and
extends to each Kraus operator and arbitrary reference systems.
Neither bound assumes independent physical faults.

### All kinds of live slot

Set $q=15p$. For $p<1/1575$, one has $q<1/105$ and $12e q<1$.
Only a stochastic rate within each individual block is needed for
(4) and (5). We use a union bound across blocks. There are three
types of recovery actions.

* **Intact blocks or a partial transversal outer CNOT.** An outer
  CNOT is a matching serialized into individual physical gates.
  At a strict prefix undo that entire known partial matching, then
  recover the intact $B_\ell$ blocks and decode the known outer
  isometry. For any one inner block each leaf has at most two
  possible predecessors under the inverse matching. Within that
  block the predecessor sets of different leaves are disjoint,
  since each pair crosses between two distinct blocks. For any
  $w$ leaves in the block we can choose one hit predecessor per
  leaf in at most $2^w$ ways, each requiring $w$ distinct hits.
  Thus the rate within that block is at most $2p$. This argument
  does not assert a rate of $2p$ jointly across the two blocks.
  Complete outer CNOTs map the inner codes to
  themselves. The same description holds for reversing the path.
* **A change of one inner code or a one-position Hadamard.** The
  Steane outer code is in known local one-qubit frames on the
  completed positions. Discard the entire position in progress.
  Its internal circuit has no effect on the reduced state of the
  others. Recover the intact $B_\ell$ or $C_{15^\ell}$ blocks and
  undo their known frames. Correct the erased Steane position.
  The distance-three Steane code corrects this known single-position
  erasure. The same conclusion holds if the erased position is
  jointly hit with other blocks, by the operator expansion above.
  The remaining eight fixed outer positions can be discarded.
* **Appending a new leaf level.** Undo for each parent leaf its
  known prefix of the 15-qubit encoder, then discard the fourteen
  added axes and recover the original block. A leaf can be affected
  only by a hit in its own group of at most fifteen wires. The
  groups are disjoint, so hitting $w$ specified groups has probability
  at most $15^w p^w$ by choosing one hit per group. This gives rate
  at most $15p$ on the original block.

For example, the erasure rule needs no decoder that identifies a
change of code from noisy data. Its position is prescribed by the
slot index, and choosing a rule at each common endpoint once and for
all gives a single decoder for that radius.

At stage $r$ every live slot is covered by these rules with inner
levels at least $r$. Each slot uses at most fifteen intact blocks.
For $M$ live slots the probability of any bad support is at most

$$
  15M\left(\frac{(105q)^{2^r}}{105}
      +(12e q)^{\lceil 15^r/12\rceil}\right).                   \tag{6}
$$

Since $M=O(15^{2r})$, this tends to zero at every stated storage
rate, uniformly over the coronae of stage $r$. The whole-register
decoded channel has unhalved diamond error at most twice (6), by
correctness on good supports and the trivial channel bound on
the others. These are ideal decoders defined on all inputs, with
arbitrary syndrome outcomes on uncorrectable supports handled by
the same syndrome rules.

This also gives a deterministic distance check. A single hit reaches
at most one leaf of any one block in each of the three cases. At the
partial matching this assertion is per block. For $\ell\ge1$ we have
$\lceil 15^\ell/12\rceil\ge 2^\ell$. Thus any fixed support of fewer
than $2^r$ original hits is good in every live block. The same decoder
corrects all Pauli errors on all such supports. Factoring any Pauli of
weight at most $2(2^r-1)$ into two such errors and using the error
correction condition gives distance at least $2^{r+1}-1$.

## 7. Disjointness remains bounded

Every cut has a live $V_{c_\ell}$ for an entire level $\ell$.
Write $N=15^\ell$. In that slot the seven outer Steane positions
are encoded individually by $C_N$, and the other eight positions
are in fixed states. Choose a nontrivial logical Pauli on this slot
and identity on all others. For a physical Pauli representative,
commutation with the inner checks makes the restriction to each
of the seven blocks a normalizer Pauli. The outer induced operator
is a nontrivial logical Pauli of the Steane code. It touches at
least three outer positions. The representative therefore uses
at least $3d_N>N/2$ physical qubits **within those seven blocks**.
Neither other slots nor the fixed spectator state can reduce this
requirement, by the tensor factorization of the boundary code.

For any collection of distinct representatives using each physical
site at most $c$ times, sum occupation on these $7N$ sites. Its size
is at most $7Nc/(3d_N)$. This holds for the same logical class at
every $c$, so

$$
             D=\max_{c\ge1}\frac{\min_P N_c(P)}c
                     \ \le\ \frac{7N}{3d_N}\ <\ 14.
$$

This uses the support-counting bound of
[Jochym-O'Connor, Kubica and Yoder, Lemma 2(i)](https://arxiv.org/abs/1710.07256)
on the specified active subset, as in Titov's proof. It does not
use the ratio of the total boundary length to the distance.

## 8. Six generators at any radius

Order the $M$ live slots by nondecreasing index, breaking ties by
birth order. All have equal padded width. Neighboring slots either
have equal isometries or are at consecutive indices $j,j+1$.
In the latter case apply $G_j$ to the first slot and $G_j^\dagger$
to the second in parallel and then swap the two full physical slots
wire by wire. Equation (1) shows that the result swaps the logical
inputs exactly, retaining the prescribed isometry at each physical
location. For equal indices simply swap. Each such swap uses at most
two matching layers, and swaps on disjoint slot pairs can be done
concurrently.

Number the ordered positions from zero. Take these six generators.

1. Perform the logical swaps just described on the matching
   $(0,1),(2,3),\ldots$.
2. Perform them on the matching $(1,2),(3,4),\ldots$.
3. Perform the logical swap on positions 0 and 1 alone.
4. Choose the first occupied full level $\ell$ and one slot at each
   of $a_\ell,a_\ell+1,h_\ell$, using birth order in case of ties.
   Denote these by $A,A',B$. Perform a **physical** wirewise swap
   of $A,B$, with no converters.
5. On $A$ apply the bitwise phase giving logical $T$ on $B_{\ell+1}$.
6. Between $A$ and $A'$ apply the pairwise physical CNOT giving
   logical CNOT. The two encodings agree by the identity step.

All unused wires are acted on by identity. In items 5 and 6 only
the core of $B_{\ell+1}$ is needed. In item 4 the codespaces agree
by (2), so the generator is code preserving. Its logical action is
SWAP times $H_AH_B$.

The first two matchings in order give a full cycle, visiting the
even positions in increasing order from zero and then the odd
positions in decreasing order to one before returning to zero.
Thus 0 and 1 are neighbors on the cycle. Conjugating generator 3 by
powers of this cycle supplies all adjacent transpositions on it, hence
all permutations. In particular we can cancel the logical SWAP in
generator 4, leaving $F=H_AH_B$. For $P=T_A^2$, the identity

$$
                  P F P F P=e^{i\pi/4}H_A
$$

follows from $H_B^2=I$ and direct two-by-two multiplication on $A$.
This is the selective Hadamard calculation in Shi's §6, now applied
to two positions. Conjugation by permutations gives $H,T$ on each
specified slot and CNOT on every ordered pair. These gates are
[universal](https://arxiv.org/abs/quant-ph/9906054).
Every logical input participates as a free qubit, including any
slots advanced to the same index. No auxiliary logical state is used.
If bounded logical arity is preferred, allow the individual neighboring
logical swaps as generators in place of the first three. Each has the
same physical bounds, and together they give all permutations directly.

### Physical support before recovery

For each generator every input influences at most two outputs, and
every output has at most two possible input predecessors. For the
two-layer operations the second layer is a permutation. The bound
also applies to inverses. By conjugating arbitrary Kraus operators
on the hit set, the actual propagated error is supported within
the union of the corresponding output cones.

To cover $w$ designated output wires, choose the first uncovered
wire in a fixed order and branch over its at most two possible input
predecessors. Each chosen hit is new and covers at most two wires.
Every successful cover thus has a prefix of length $\lceil w/2\rceil$.
The union bound over prefixes gives

$$
 \Pr[A\subseteq\operatorname{supp}(E)]\le
      (2p)^{\lceil w/2\rceil}\le(\sqrt{2p})^w .
$$

This is Shi's covering argument, used on physical supports before
any recovery. It applies to arbitrary correlated errors drawn in
the stated local stochastic model. In particular
$p<1/[2(1575)^2]$ suffices for the storage decoder after a call.

One can also include noisy circuit locations. Arrange each generator
as a first matching of gates and idles followed only by SWAPs or
idles. Let the physical inputs and all operation locations together
obey one joint local stochastic bound. At a hit operation allow a
fault on its outgoing wires just after the ideal operation. Each
location affects at most two final outputs. In reverse an output
can depend on at most two input locations, one first-layer location
and one second-layer location. The support statement follows by
propagating each fault through the remaining ideal layers and taking
the union, even with correlations among selected locations. The
same count now gives $(4p)^{\lceil w/2\rceil}\le(\sqrt{4p})^w$.
This model retains ideal recovery. It is not a claim about faults
in the syndrome-extraction or recovery circuit.

## 9. Interpretation

The earlier [heterogeneous holographic constructions](https://arxiv.org/abs/2504.10386)
study transversal or recursively corrected logical operations.
The argument here controls the actual stochastic error support of
every generator prior to ordinary correction. The linear-distance
excursion ensures the global minimum in the disjointness definition
stays bounded. Other individual logical classes can still have many
nearly disjoint representatives. The register size and the number
of calls for logical synthesis grow. A claim that an entire compiled
word without intermediate recovery always preserves local stochastic
noise uniformly in radius would be stronger than the property proved
here. This distinction is central to Shi's §9 and to interpreting
the bounded-spread restrictions in
[Webster, Vasmer, Scruby and Bartlett](https://doi.org/10.1103/PhysRevResearch.4.013092).


## 10. Quantitative obstruction for old inputs

Follow a logical input introduced at least two stages earlier. The advancement rule in §4 brings it to index $a_r$ at checkpoint $r$ and hence to $B_{r+1}$. Inspection of §2 gives the minimum pure logical Z and X weights
$$
 w_Z=3^{r+1},\qquad w_X=7^{r+1}.
$$
Indeed a normalizer Pauli must normalize every inner block and reduce to a normalizer at the outer level. Its X component has at least seven occupied blocks if it has a logical X component, even with a Z component present. A nontrivial logical Z component needs at least three. Substitution of minimum pure representatives realizes the two products. The other slots and fixed spectators are tensor factors and cannot reduce either requirement.

More generally, compress any physical operator on fewer than $7^{r+1}$ wires to the logical space. Expand it in Paulis. Terms outside the normalizer have zero compression. Every surviving term is diagonal on the specified old input. Apply this observation to the conjugate of a minimum Z representative by a code-preserving unitary. If its logical action sends Z to X, its physical spread is at least $(7/3)^{r+1}$, as in [Webster et al., Eq. (9) and Theorem 1](https://doi.org/10.1103/PhysRevResearch.4.013092). Thus the logical Hadamard on this input has no uniformly local-noise-preserving implementation in that sense. For unitary operations confined logically to a fixed finite set of old qubits, bounded spread sends each Z into their diagonal algebra. By dimension the algebra maps onto itself, so every such gate is monomial. Their products lie in a proper closed subgroup.

For the generators here one step expands supports by at most two. For a word of length $L$ with $2^L3^{r+1}<7^{r+1}$ the compressed conjugate of Z has zero off-diagonal block on this input. The target X has off-diagonal block of norm one. Since conjugation by two unitaries at projective operator distance $\epsilon$ changes a norm-one operator by at most $2\epsilon$, this even rules out $\epsilon<1/2$ approximation to the desired Hadamard. In particular
$$
 L\ge \lceil (r+1)\log_2(7/3)\rceil .
$$
The argument counts ideal unitary calls, with ordinary recovery acting identically on the code. It does not lower-bound measurement-assisted compilation or protocols with extra initialized logical inputs.
