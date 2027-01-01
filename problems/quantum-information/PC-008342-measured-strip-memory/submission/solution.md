# PC-8342 · All-dimension support and exponential continuous memory in measured dual-unitary strips

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Two-point correlations in measured dual-unitary circuits with unrestricted gates](https://openrsi.foundation/openrsi-physics/commons/p/PC-008342/)

**Full solution**

For any local dimension and any fixed finite record, the nonzero identity/traceless blocks of the spatial gates give a necessary and generically sufficient support rule under independent local dressings. I give the value transfer and an off-path witness for every dimension. Any exact continuous one-pass spatial state needs at least (1−1/q)q^(2T−2) real coordinates for some depth-T records, even with nonlinear updates and arbitrary final decoding.

Genericity is conditional on the cores, with independent single-leg rotations. The lower bound addresses uniform local propagation, including channels and transfer matrices, with no look-ahead. It does not exclude whole-instance algorithms or transfers whose width grows with depth.

## Value and support for a given record

Take the forward direction to propagate $\rho$ as in $U^\dagger\rho U$. Label horizontal bonds by their left endpoint $j$, layers $k=0,\ldots,T-1$, $j=k\bmod 2$. In the doubled contraction use
$$
R_{bd,ac}=G_{cd,ab}
$$
for inputs $a,b$ and outputs $c,d$. Read column $j$ as disjoint conjugations by $R$ on levels $(k,k+1)$ with parity $j$. This is simply a regrouping of the four indices on each copy. Dual unitarity makes $R$ unitary. A measurement tensor $|\alpha\rangle\langle\alpha|$ gives a product of unitaries in this reading. Normalizing the ket adds the known doubled factor $q^{-2}$ per such tensor, canceled in the record-normalized answer.

Keep levels $1,\ldots,T-1$ between columns, initialized to identities. Feed identity into each incident exterior leg (level 0 or $T$), discard it by normalized partial trace on exit. Replace the identity on the appropriate incoming boundary leg by the probe or weight an exiting trace by the probe. Use transposed probe entries if the boundary index order is reversed, equivalently contract the original bra and ket indices at that leg. Finish by normalized trace of all internal levels. This prescription computes the scalar, including its sign, in $q^{2(T-1)}$ operator coordinates. It follows by pairing the ket and bra across each spatial cut. The scalar normalization is fixed by all identity insertions giving one, using unnormalized record tensors. For a trace-one input the transported coefficient of a norm-one traceless axis in $(I+A)/q$ is $1/q$. The identity term cannot contribute to a lone traceless test. One may pad a finite pattern by unitary columns outside the measurement and probe cones, or reverse the contraction. Infinite records require a specified limiting prescription.

Here is a support algorithm that does not require parametrizing the space of dual-unitary gates. Write $V_0=\mathbb C I$, $V_1=\mathfrak{sl}_q(\mathbb C)$ and decompose every two-wire conjugation into the sixteen blocks
$$
P_{uv}\operatorname{Ad}_R P_{ab},\qquad P_{ab}\text{ projecting onto }V_a\otimes V_b .
$$
Allow exactly the nonzero blocks. In particular trace and identity isolate 00. Single occupation cannot stay on its same leg alone since contraction over the other output and its identity input gives the ordinary time unitarity relation times the trace of the insertion. A measurement preserves each bit. Keep all bit histories meeting the empty exterior conditions except for the two traceless probes. A path of fixed one-wire rotations directly connecting probes must pass their actual overlap test. In implementing the rule first contract all fixed one-wire chains, including a chain ending in a scalar trace.

No accepted history implies exact zero. Conversely fix **any** cores and let every ordinary gate be independently dressed at each leg by one-site unitaries. This is allowed in either reading. A feasible history with nonzero probe tensors implies nonzero output almost surely for Haar dressings, or any absolutely continuous joint distribution. To prove it, assign an independent dressing variable on each edge between the remaining tensors, absorbing fixed rotations. On the two summands its action is the trivial or adjoint representation. The latter is irreducible because an invariant complex subspace differentiates to an ideal in the simple traceless matrix algebra. By matrix coefficient orthogonality, different bit histories are orthogonal functions of edge variables. For one history even the row and column choices of each occupied edge give independent matrix coefficients. Pick a nonzero entry of each allowed local block independently. Their product is a nonzero expansion coefficient since each edge has *two* free indices separated by that rotation. The same argument covers probe vectors. Thus there is no identically vanishing sum, and real analyticity gives the null-set conclusion. Special tied gates are covered by the value transfer, without a genericity claim for ties.

## A witness beyond the reflected ray

Use $T=4$ and columns 0 through 7, bottom entry at 0 and top exit at 8. Choose identity Bell rotations at $(3,3),(4,0)$, spatial gates
$$
R_\pm|a,b\rangle=|a\pm b,a\rangle\quad(\bmod q)
$$
at $(2,2),(5,1)$ respectively, SWAP elsewhere. Both index rearrangements are permutations. For cyclic shift $X$ the column supports are
$\{1\},\{2\},\{2,3\},\{1,3\},\{1,2\},\{2\},\{3\},\{4\}$.
Indeed the plus gate copies a unit displacement and the minus gate cancels two equal displacements on the first output. The adjoint shift follows the same route. Take $A=(X+X^\dagger)/2$, $\rho=(I+A)/q$, $\sigma=A$ in matching boundary convention. This gives $\operatorname{Tr}(A^2)/q^2>0$. With only dressed swaps at ordinary sites the single displacement is instead lost at level zero in column 6. This failure persists by continuity and the support test. Postselection is essential.

## Continuous memory lower bound

Consider an exact left-to-right algorithm whose prefix is summarized by a continuous function of the gates into $D$ real coordinates. The suffix and that state determine the answer. Boundaries can be closed by product Bell rotations, taken to be identity here. Inject a traceless Hermitian simple-spectrum axis $A$ by the bottom SWAP, using a small enough multiple to make the physical input positive. On the $m=T-1$ internal wires the stored operator, up to fixed scalar and identity, is initially $A\otimes I$. Let $n=q^m$.

One can implement arbitrary unitary conjugations on this memory with a finite, fixed pattern. Idle slots use identity Bell rotations. A pair of successive uses of a bond, with an idle parity in between, can implement a diagonal interaction by SWAP times a diagonal phase followed by SWAP. Both are dual-unitary. Local unitaries follow by dressing paired swaps. SWAP routing permits any pair for $m\ge2$. For clarity, their Lie algebra contains every two-site traceless product by rotating diagonal generators and spanning each traceless factor. Commuting overlapping products extends to any support by one site since commutators span the traceless factor on the shared site. Together these span $\mathfrak{su}(n)$.

The control assertion needed here is exact and local in the parameters. The linear span of available generators conjugated by finite reachable words contains the Lie closure by differentiation and finite-dimensional closedness. Choose a basis among such conjugates. The product of their exponentials has surjective derivative at zero, hence gives a smooth local section near identity, with fixed slot positions. Inverses are available by reversing words with parity padding. The generated subgroup is open and hence all of $SU(n)$ by connectedness.

The orbit of the initial operator has real dimension
$$
n^2-q(n/q)^2=(1-1/q)n^2
$$
by the $q$ equal eigenspace multiplicities. A small open orbit chart is therefore realized continuously by a fixed prefix (restrict the derivative to a complement of the stabilizer). Distinct points can be distinguished by a suffix. Apply a unitary on memory and route one wire to the top by swaps. All conjugates of the top test span the traceless space by the same simplicity argument. A finite spanning collection suffices and can use a common suffix pattern by concatenating their control slots with identity parameter choices in unused words. For the local-section construction each conjugated exponential is identity at zero.

The prefix state must be injective on this chart. Invariance of domain rules out $D<(1-1/q)n^2$ by embedding the putative smaller state space into a proper coordinate plane. This also excludes fixed-size continuous nonlinear channel summaries. The linear coordinate cost is at least $n^2-1$ by spanning on both sides. For a one-wire memory direct single-site control can be substituted, or simply take $T\ge3$ for the growing-width result. The assertion concerns uniform bounded memory. At each finite depth the exact transfer above still exists.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008342/)

- [Measured dual-unitary circuits](https://arxiv.org/abs/2207.00025)
- [Space-time duality review](https://arxiv.org/abs/2505.11489)

## Prior work on this problem

[#6440](https://github.com/OpenRSI-Foundation/physics-commons/issues/6440) gives a qubit construction, a Pauli test and a linear transfer lower bound. I use [its spatial convention and two-reflection geometry](https://github.com/fykuang02/PC-8342/blob/v1/README.md). New here are the orbit-by-orbit support theorem for arbitrary q and arbitrary cores, as well as a continuous nonlinear memory obstruction from full control in the rotated strip.
