# Fixed Sweep at weak fields and loss of the Wilson covariance at high temperature or strong fields

## Statement

Consider the cubic torus and full Gibbs trace of PC-13378. Write $\beta=1/T$, $h=(h_x^2+h_z^2)^{1/2}$ and $C_L$ for the specified connected covariance after exactly $\lfloor\sqrt L\rfloor$ parallel rounds. There are absolute positive constants $b_0,h_0,b_1,h_1$ such that, for each fixed finite $\beta>0$ and fixed nonnegative fields,

* $\beta\ge b_0,\ h_x,h_z\le h_0$ implies $C_L\to1$.
* $\beta\le b_1$ **or** $h\ge h_1$ implies $C_L\to0$.

In particular the small-field interval does not collapse as the temperature decreases. Below I give sufficient inequalities for choosing all constants. They are conservative. No precise critical surface or assertion about every intermediate point of a finite-size crossover is intended.

The proof uses a positive expansion for the *measured* Gibbs state. The three needed facts are sparsity of magnetic defects, a sign symmetry on most histories even when the longitudinal field is nonzero, and a separate two-copy decoupling estimate for strong fields.

## 1. What has to be bounded

Sample one classical bit string $s$ with probabilities $\langle s|\rho_\beta|s\rangle$ in the $Z$ basis. Produce the two decoded signs $f_i(s)$ by the stated rule. This reproduces their quantum joint law exactly. Syndrome projectors and final observables are diagonal, and each feedback operation permutes the basis. Initial coherences never contribute to these probabilities.

The measured syndrome is the plaquette coboundary of $s$ over $\mathbb F_2$, hence a closed dual edge set. If Sweep clears it, the two signs agree by multiplying the final plaquettes in the strip between the loops. The covariance therefore obeys
\[
 C_L\ge1-2\Pr(\text{residual syndrome})-|\mathbb E f_1|\,|\mathbb E f_2|.
 \tag{1}
\]
Each $f_i$ depends only on edges in a tube of radius $O(\sqrt L)$ about its loop, since each simultaneous update has bounded range. These two tubes have distance $\Omega(L)$ and polynomial volume.

## 2. Positive activation variables

Take a Lie product formula with periodic imaginary time, step $\delta=\beta/n$, using one exponential for each term in $-H$ per slice in a fixed order. All the matrices are entrywise nonnegative in the $Z$ basis. The following estimates are uniform as $n\to\infty$ for each fixed $L$. There is no interchange of the thermodynamic and Trotter limits.

Up to scalar factors, a diagonal Pauli term of coupling $J$ has expansion
\[
 I+(e^{2J\delta}-1)\,\mathbf1_{\{\text{parity zero}\}},
\]
and an $X$ string has expansion
\[
 I+\tfrac12(e^{2J\delta}-1)(I+X_{\rm string}).
\]
Call selection of the second term activation, including the possibility of no actual flip in the second formula. In an active flip factor the history carries one free binary variable, toggling all bits of the string together. With the activation pattern fixed, all slice configurations and flip variables solve homogeneous binary linear equations, including periodic closure. Count them with equal weight. The all-zero history is always allowed.

Condition on all other activation choices, **not** on the individual spins. Adding a parity constraint retains between half and all solutions. Adding a free toggle leaves the old solutions at toggle zero and at most doubles the count, by linearity. Thus either activation has conditional odds in
\[
 [(e^{2J\delta}-1)/2,\ e^{2J\delta}-1].
 \tag{2}
\]
In particular over a block of duration $t$ a specified term is absent with probability at most $e^{-Jt}$ and appears with probability at most $2Jt$. These bounds hold under any conditioning on other activation slots by sequential exposure, using $(1+e^{2x})/2\ge e^x$. They multiply for requirements on disjoint sets of slots. Time blocks below can have exactly equal durations by restricting $n$ to multiples of a chosen integer.

## 3. Sparse defects imply success for this precise rule

Fix $t_0$ large, $\beta\ge t_0$. Look just in the first $t_0$ units after readout time zero (or take a number of slices with duration tending to $t_0$). If a plaquette was active and no single-link $X$ on its boundary was active in that interval, its parity at time zero must have been even. Star toggles preserve every plaquette. Thus the probability that a particular dual edge is defective is at most
\[
 q=e^{-t_0}+8t_0h_x.
\]
Of any $s$ specified plaquettes, at least $s/13$ can be selected with disjoint edge supports by greedy packing, since each of four edges meets at most three other plaquettes. Apply the conditional bounds to disjoint slots. For $q<1$ the probability of all $s$ defects is at most $p^s$ with $p=q^{1/13}$. No independence of errors is assumed.

Here are details of the erosion argument adapted from the [Sweep and chunk method](https://arxiv.org/abs/1809.10145). Use the dual positive-direction tail of each edge as its anchor, with torus sup distance. Several edges may share a tail, but remain distinct objects. Set $Q=128$ and $r_j=Q^j$. A level-zero chunk is one marked edge. A level-$(j+1)$ chunk consists of two disjoint level-$j$ chunks with combined anchor diameter at most $r_{j+1}$. Let $E_j$ be the union of level-$j$ chunks. If a level-$J$ chunk exists, one can specify a binary witness tree by choosing a representative leaf in the left child at each split, with the parent's representative inherited from it. Given that representative, the right representative has at most $3(2Q^j+1)^3\le81 Q^{3j}$ choices for a split at level $j$. Hence
\[
 \Pr(E_J\ne\varnothing)
 \le 3L^3 p^{2^J}\prod_{j=1}^J(81Q^{3j})^{2^{J-j}}
 \le 3L^3(81Q^6p)^{2^J}.
 \tag{3}
\]
We count only trees with distinct leaves when applying the probability bound, and upper bound their number by the unrestricted count.

Suppose $E_J$ is empty. At step $j$ the remaining edges are a subset of $E_j$. Form components joining anchors within $32r_j$, and peel every component containing a point $u\notin E_{j+1}$. Each peeled component lies within $2r_j$ of its chosen $u$. Indeed a first point of the component beyond this radius has distance at most $34r_j$ from $u$. Level-$j$ chunks witnessing the two points must be disjoint and their union has diameter at most $36r_j$, a contradiction. Peel entire components, even if some members belong to a higher level. The remaining edges are a subset of $E_{j+1}$. Thus a component peeled at $j$ starts at distance greater than $32r_j$ from any other component at the same or a later step. Each component is separately closed since incident edges are joined at every step.

For a small lifted box containing one closed component, no selected square leaves its axis-aligned box. The positive neighbors of the selecting vertex already attain both upper coordinates of the square. Every vertex of minimum coordinate sum incident to an edge has exactly two positive edges by closure and degree at most three in positive directions. Both are erased, and newly created edges start at higher sum. Consequently the minimum sum increases each nonempty round. A peeled component has vertex spans at most $4r_j+1$ in each coordinate and clears within $16r_j$ rounds. The small boxes lift consistently for the levels used below. During that time its own edges stay in the box, and every other independently evolving component can advance by at most one in sup distance per round for edge anchors (each new edge is opposite one previously present). The separation $32r_j$ therefore precludes contact even accounting for incident vertices. Applying this to the smaller scale of each pair shows by induction that the independent evolutions give exactly the simultaneous rule, including cancellations.

Choose $J$ maximal with $16Q^J\le\lfloor\sqrt L\rfloor$ for large $L$. Then $2^J$ grows as a positive power of $L$ and clearing succeeds with probability tending to one whenever $81Q^6p<1$.

## 4. Winding sign cancellation with both fields present

A product close to one need not give large covariance. The following construction prevents a longitudinal field from polarizing the individual decoded signs in the regime of interest.

Use $M=\lfloor\beta/t_0\rfloor$ periodic blocks of length $t=\beta/M\in[t_0,2t_0)$. At vertex $v$ introduce a bit $g_{v,j}$ at each block boundary. Fix the spatial cocycle $\ell$ supported on the $z$ seam. We want to shift the actual edge histories by
\[
 s_{vw}\longmapsto s_{vw}+\ell_{vw}+g_v+g_w
 \quad(\bmod 2).
 \tag{4}
\]
Construct a spacetime constraint graph on $(v,j)$ as follows.

* In block $j$, a vertex with no active star imposes $g_{v,j}=g_{v,j+1}$.
* If a longitudinal term on $vw$ was active at least once in the block, join the four endpoint-time nodes by the two vertical equalities and the constraint $g_{v,j}+g_{w,j}=\ell_{vw}$. In particular both endpoint potentials must remain fixed within this block.

If the graph equations are consistent, choose a solution using the pattern alone. In each block change a potential needing a change at any one active star there, complementing that star's free toggle. Leave all other toggles unchanged. This interpolates (4) at every microstep, respects periodicity and preserves every active longitudinal constraint. The added cochain stays flat at all times. Thus we have an involution of uniform histories with the same syndrome at time zero. The entire correction is unchanged and each decoded loop sign is reversed. Therefore $|\mathbb E f_i|$ is at most the probability that the graph equations are inconsistent.

Inconsistency requires a cycle with odd seam winding. Such a cycle uses at least $L$ spatial steps. To bound its probability, call a vertex-block bad if it lacks a star or has an incident active longitudinal term. The probability is at most
\[
 q_z=e^{-t_0}+24t_0h_z.
\]
Witness slots are disjoint on any collection with no equal-block nearest neighbors. View each bad vertex-block as occupying its two time endpoints. Horizontal constraints are only between adjacent bad blocks and vertical constraints require a bad block. An inconsistent component thus induces a connected set of bad blocks of spatial diameter at least $\lfloor L/2\rfloor$ in the graph with same-block spatial and consecutive-time vertical adjacency. This holds also for one time block with periodic identifications. Any simple path of $s$ distinct blocks has an independent selection of at least $s/7$ for the slot bound. A union bound from at most $ML^3$ starting points and at most eight choices per step gives exponential decay if $8q_z^{1/7}<1$. Equations (1) and (3) prove the low-temperature claim. Choose $b_0=t_0$ large enough for the two strict inequalities at zero fields and then choose $h_0>0$ small enough to preserve them.

## 5. A different expansion for disorder

We now bound covariance directly, without assuming small individual means. Group the two fields on a given edge into one single-qubit exponential. In the product formula place this field layer after the stabilizer factors in each slice. Write $H_e=h_xX+h_zZ$. For $h>0$ let $\psi$ be a real, nonnegative unit eigenvector of $H_e$ at $+h$. Its components satisfy $\psi_0\ge\psi_1$ and $\psi_0^2\ge1/2$. The transfer on a free time interval is
\[
 e^{tH_e}=e^{-th}\big[I+(e^{2th}-1)|\psi\rangle\langle\psi|\big].
 \tag{5}
\]
At $h=0$ use identity. Retain the original activation expansion for stars and plaquettes.

Two conditional estimates will be used.

1. Stabilizer activation odds are bounded above by $e^{2\delta}-1$ even after combining fields. Expand all other field factors by (5). A rank-one term gives separate nonnegative weights at the two ends. Each such one-bit weight is a nonnegative combination of the constant one and a hard constraint setting the bit to zero. After this expansion each summand is again a homogeneous count. The previous upper comparison holds termwise and survives summation.
2. On a free edge segment of duration $t$, conditional on the stabilizer pattern and on any other choices of field **terms**, the chance of choosing identity in (5) is at most
\[
 u(t)=\big[1+(e^{2th}-1)/4\big]^{-1}.
\]
Indeed for each homogeneous summand of the rest, the identity joins the endpoints. Among the joined solutions at least half have common value zero. They contribute at least $\psi_0^2$ each to the rank-one option before its coefficient, proving the odds comparison. This statement does not condition on microscopic endpoint values.

## 6. Replica cancellation and spatial paths

Take two independent histories. Then
\[
 2C_L=\mathbb E[(f_1-f'_1)(f_2-f'_2)] .
\]
It suffices to connect the two tubes with a graph in which exchanging copies on any component preserves the weight. If there is no connection, exchange every component meeting the first tube. The integrand changes sign. Thus $|C_L|$ is at most twice the probability of connection.

Here are explicit graphs and their probability estimates. Call two distinct primal edges adjacent if they share a star or plaquette, with degree at most $2\cdot5+4\cdot3=22$. Split time periodically into equal blocks. Call an edge-block touched if any incident stabilizer is active in **either** copy during the block. Conditional on other stabilizer slots, the probability of being touched is at most $24t$, from six terms, two copies and estimate 1. Joint bounds multiply for edge-blocks with disjoint incident slots.

*For high temperature*, take one block of length $\beta$ and connect touched edges that are adjacent. Untouched edges form isolated components. Every active interaction lies within a component, so swapping the entire histories, activation patterns and toggles there is weight preserving. The union of touched edges is unchanged. A connection between tubes requires a path with $\Omega(L)$ distinct touched edges. At least one in 23 of a simple path can be selected greedily with disjoint slots. The union bound is exponentially small if $22(24\beta)^{1/23}<1$. This is uniform in the fields.

*For strong fields*, fix a small $\tau>0$. If $\beta\ge\tau$ use $\lfloor\beta/\tau\rfloor$ blocks, so $\tau\le t<2\tau$. First fix the stabilizer patterns of both replicas. On each edge-block untouched in the union, contract the entire field line separately in each copy and expand the resulting matrix by (5). No signs are inserted in block interiors. The readout is at the periodic time-zero boundary. Make an edge-block bad if touched or if untouched but at least one copy chose identity. Good blocks have separate, identical endpoint factors in both copies.

Take nodes to be edge bits at block boundaries, with copies paired. A bad block connects its edge's two time endpoints. Within a block connect adjacent touched edges at the lower boundary. A good block makes no connection at all. Every internal variable or factor in a touched block on an edge belongs to the component of both endpoints of that edge. An active stabilizer belongs to the same component as all edges it touches. For a free bad block swap the whole choice of transfer terms on swapping that component. Good blocks cause no restriction on swapping only one end since their product of endpoint weights is already symmetric separately at each end. The touched pattern, the free-block contraction convention and the bad graph are invariant under these exchanges. Scalar coefficients from inactive stabilizers are constant. These observations give the required involution in the jointly expanded two-replica sum.

For a specified list of $s$ bad edge-blocks, select at least $s/23$ having pairwise disjoint stabilizer slots. For any specified subset of the selected blocks required touched, use estimate 1. Conditional on the entire stabilizer pattern, the remaining selected blocks if untouched must each have an uncut copy. Estimate 2 and sequential exposure bound that event by $(2u(\tau))^{\#\text{remaining}}$. Summing over the possible subsets bounds the joint bad event by
\[
 (48\tau+2u(\tau))^{s/23}
\]
when the base is below one. A connection between tubes induces a simple path of $\Omega(L)$ bad edge-blocks, with adjacency through consecutive times on one edge or adjacent edges in one block. There are at most 24 neighbors and polynomially many starts for fixed $\beta$. Thus it suffices that
\[
 24(48\tau+2u(\tau))^{1/23}<1.
\]
Choose $\tau$ small enough for this inequality at $u=0$ and for the preceding high-temperature inequality at $\beta=\tau$. Then choose $h_1$ sufficiently large to satisfy the strict inequality and take $b_1=\tau$. Shorter periodic intervals are already covered by high temperature.

These are bounds for the full periodic mixed state. No projection onto a topological sector, assumption of independent noise on the measured slice, replacement of the recovery map, or fit of a finite-size transition was used.

## An explicit choice

For example take $b_0=1000$, $h_0=e^{-600}$, $b_1=e^{-100}$ and $h_1=e^{110}$, far from optimal. Both $q,q_z$ are then smaller than $e^{-580}$ in the low-temperature argument, whereas $\log(81\cdot128^6)<35$. In the disorder argument $t=\tau=e^{-100}$ gives $u(\tau)<e^{-100}$ for $h\ge e^{110}$, and $24(50e^{-100})^{1/23}<1$. These numbers only certify nonempty open regions. The strict inequalities within the proof allow other choices.
