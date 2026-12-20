# A logical matrix factor from a one-way ground-space test

## Statement and scope

[PC-12929](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12929) asks for **a part** of the coherent space. Here is an operational choice, including a test specifying exactly when this part is nontrivial. It involves the availability of a channel on just the reference density matrix. There is no hypothesis about its action on a family of encoded states.

Fix a collection of probe Hamiltonians on the surface. Use bounded local terms, polynomially many, a ground projector $P_L$ of fixed rank $d$, and a gap bounded below by an inverse polynomial (a constant suffices). Require local indistinguishability in operator norm,

$$P_L A P_L = a_A P_L + O(L^{-\infty})$$

for bounded quasi-local tests. For specifically topological probes one can restrict to gapped topological codes on closed surfaces. A concrete single choice below is the ordinary toric code as a function of genus. The probe list is fixed independently of the input state. Arbitrary finite stacks can be tested individually.

**Test.** There is a quasi-local channel $D$ with output energy above the probe ground energy $O(L^{-\infty})$ on the reference alone. All circuits and estimates here are families in $L$. A trivial rank-one probe is always allowed.

**Result.** For each passing probe the *physical* locally indistinguishable set has a coherent copy of its logical Hilbert space, up to the negligible errors in the question. In particular, there are a single preparation channel on the logical matrix algebra and a readout inverse on that algebra, with extreme representatives of its pure states. The preparation for this assertion is an encoding of states, with no depth restriction. Readout to the probe uses $D$. One may keep the list of all such Hilbert spaces, or take the largest dimension in any fixed finite probe list. The resulting Hilbert space up to isomorphism is invariant under two-way quasi-local connectivity. In the latter prescription ties are harmless. Simultaneous independent storage requires testing a joint probe.

The invariant can be trivial. The result neither classifies every mixed phase nor identifies a preferred basis, a unique largest subspace across all possible probes, or an isomorphism induced by *every* connecting channel. In particular a two-way connection need only work on the named reference states. The two examples below show why both the allowance for a trivial answer and the distinction from the entire coherent space matter.

## Local tests and extremality

Write $\epsilon$ for a generic superpolynomially small quantity. Polynomial factors, finite sums and fixed positive powers preserve this class. Local balls of any polylogarithmic diameter suffice for circuit light cones. The argument also applies to a larger test family closed under these enlargements and admitting negligible-tail truncation, with the same probe condition. Bounds are uniform over norm-one operators on the stated balls (otherwise pick a violating sequence). We use polynomially many ancillary sites, or equivalently group ancillas at each physical site and test the all-zero projector for that group.

A rate class such as $O(L^{-\infty})$ specifies no unique numerical tolerance at finite $L$. For precision we give both of the following forms of extremality.

* At finite resolution we construct compact convex sets of **physical density matrices** with exact extreme projective copies. The allowed families of these sets exhaust the prescribed local tests modulo negligible trace distance in both directions. No physical sequence is discarded up to that accuracy.
* For the full set we also give the compact state-space statement. Use all bounded observable sequences, fix any free ultrafilter on sizes to take simultaneous limiting expectations, and take the weak-star closed convex hull of the admissible families. This is the standard compact convex realization of asymptotic states. We prove extremality there without a choice of finite tolerances. The quantitative preparation and recovery estimates hold along the ordinary size sequence, before taking this limit. We make no identification of extreme points of two arbitrary nearby finite convex bodies. Extremality in an unclosed quotient by infinitesimals would be a different convention.

## 1. Why a test on one state gives an entire factor

Let $V$ be the local circuit dilating $D$, retaining all environments $B$, with fresh inputs $a$ in $|0\rangle$. Write $\widetilde\rho=V(\rho\otimes 0_a)V^\dagger$ and put the probe on $A$. For any locally indistinguishable $\sigma$, the pulled-back local energy terms have the same expectations as for $\rho$ up to $\epsilon$. Thus $\operatorname{Tr}[(1-P)\widetilde\sigma]\le\epsilon$ by the gap. Projecting and normalizing gives a state on $P\otimes B$ within $\epsilon$ in trace norm (purify and use the pure-state trace distance).

For a local joint operator $M$ on $A,B$ we have

$$(P\otimes I) M(P\otimes I)= I_d\otimes M_B+O(\epsilon),\qquad
M_B=d^{-1}\operatorname{Tr}_{P}[(P\otimes I)M(P\otimes I)].$$

Indeed take the $d^2$ logical blocks. Matrix elements between arbitrary unit vectors of $B$ are tested by sandwiching $M$ between these vectors, leaving a local norm-bounded operator on $A$. Thus the bound costs only fixed logical dimension, independent of the dimension of $B$. In particular $M_B$ is supported on the same residual patch. This works even for entangled logical and residual states.

Let $\eta_0$ be the residual marginal of $\widetilde\rho$. In the output coordinates the entire allowed body is, modulo $\epsilon$,

$$
 \{\,\omega\text{ on }\mathbb C^d\otimes B:
            \operatorname{Tr}_{d}\omega\text{ locally agrees with }\eta_0\,\}.
\tag{1}
$$

Necessity follows by testing residual operators alone. Conversely every such $\omega$ agrees on all joint local tests by the block identity. This includes the output images under $V$ of every initialized input-ancilla projector. The union bound for their commuting failure projectors gives at most $\epsilon$ probability of any violation. Hence applying $V^\dagger$, dropping the input ancillas and then reattaching them and applying $V$ changes $\omega$ by only $\epsilon$ in trace norm. This proves (1) in physical coordinates, including the converse. In particular the whole logical density matrix can be replaced while keeping a fixed residual state. Decohering just the logical basis would fail this test.

## 2. Physical extreme sheets at finite resolution

Here are details ensuring that the use of the ancillas does not just produce a logical quotient with no physical realization. Let $R=V(I\otimes 0_a)V^\dagger$ and let

$$
 F=d^{-1}\operatorname{Tr}_P[(P\otimes I)(I-R)(P\otimes I)] .
$$

This positive operator has expectation $\epsilon$ on every allowed residual family by (1), using the maximally mixed logical input. For a superpolynomially small cutoff $\delta_L$ put $S=1_{F\le\delta_L}$. A residual with expectation $\le\delta_L^2$ loses at most $\delta_L$ weight under the cut. Any given admissible family, together with the reference, admits such a cutoff. The same projection works for a correlated joint state by looking at its marginal.

On $P\otimes S$ the norm of the compressed failure operator is at most $d^2\delta_L$. For a positive block matrix its quadratic form on a sum of $d$ components is bounded by $d$ times the sum of the diagonal forms, by Cauchy–Schwarz. Each diagonal block is bounded by $dF$. Thus the map $T=\langle0_a|V^\dagger$ restricted to $P\otimes S$ has $I-d^2\delta_L\le T^\dagger T\le I$. Its polar isometry $W$ differs from $T$ by at most $d^2\delta_L$ for large $L$. Uniformly on this subspace $V(W\otimes |0_a\rangle)$ differs from inclusion by at most $d\sqrt{\delta_L}+d^2\delta_L$. In particular $W$ embeds the **whole tensor product** in the original physical Hilbert space.

Choose any nonempty compact convex residual body $K_L$ on $S$ defined by local trace-distance tolerances to $\eta_0$ that are superpolynomially small for each fixed allowed test scale. The physical body is

$$
 W\{\omega\ge0:\operatorname{Tr}\omega=1,\ \operatorname{Tr}_d\omega\in K_L\}W^\dagger .
\tag{2}
$$

Every family from (2) passes the physical tests by the uniform bound. Conversely project any allowed lifted state to $P\otimes S$ as above and choose tolerances enclosing its marginal and the projected reference. The polar estimate gives a representative in (2) at negligible trace distance from the original physical sequence. Tolerances may be specified for each polylogarithmic scale separately, with the trivial bound on as yet uncontrolled scales. This proves the exhaustion assertion and also works simultaneously for any fixed finite set of input families.

Take an extreme $\eta$ of $K_L$. **The same** $\eta$ works for every ray $\psi$. The states $W(|\psi\rangle\langle\psi|\otimes\eta)W^\dagger$ are extreme in (2). In a convex splitting both logical marginals must equal the same rank-one projector. Positivity then forces both states to be products, and residual extremality finishes the proof. Continuity gives a projective copy inside a connected component. Linear extension to all matrices retains superpositions. Readout by $D$ has negligible error even with an external reference by the operator norm bound.

## 3. Full limiting face, without selecting cutoffs

For clarity fix a free ultrafilter and take simultaneous limits of all bounded observables as specified above. States annihilate sequences of operators whose norms tend to zero. The forward dilation with projection and the reverse circuit descend on these closed convex bodies to inverse affine continuous maps by (1). Projection can be made a channel by filling the failed outcome with a fixed state, since the weight is negligible on admissible inputs. These maps are continuous because their adjoints send bounded sequences to bounded sequences. The identity on generating families extends to their closures.

Take the compact convex image under the residual marginal, and choose any of its extreme states $e$ by compact convexity. For each logical density matrix $x$, $x\otimes e$ is in the joint body. Indeed the channel replacing the logical factor by $x$ preserves the generating families by (1), hence also the closure. The same pure-marginal argument works for states of the full observable algebra: positivity and Cauchy–Schwarz kill all blocks involving the orthogonal complement of the ray. Since $d$ is fixed, finitely many logical blocks exhaust every bounded observable sequence. Thus $\psi\otimes e$ (writing the ray for its density matrix) is extreme in the **full** body and the inverse affine map preserves this. The copy is continuous even in state norm, with distances equal to logical trace distances by contractivity both ways. A limiting residual state need not be a single sequence of finite-size extremizers. The finite matrix construction in §2 provides the separate ordinary-size realization.

## 4. Invariance and nontriviality

If $C$ maps $\rho'$ to $\rho$, compose $D C$. Local errors negligible on $\rho$ suffice, by the local energy test. Depth stays polylogarithmic. Thus every passing probe of $\rho$ passes on $\rho'$. The other direction proves equality of probe lists and the same abstract logical Hilbert space for the selected probe. In particular the invariant survives perturbations connected in the sense asked. It requires no local inverse on intermediate states and no Markov-length assumption.

For a concrete lower and upper test, take a bounded-geometry toric code on a fixed genus-$g$ surface with macroscopic systole and dual systole. Star and plaquette checks give the gap and rank $2^{2g}$ (two check dependencies and Euler's formula). In a small disk the centralizing Pauli strings are homologically trivial stabilizers up to phase, and all others have zero compression. This proves the probe condition by the exact erasure property on disks. The identity passes for any ground state. Conversely every locally indistinguishable state is supported on the ground space up to negligible error by its local check energies. No larger fixed logical dimension can pass: the orthogonal encoded states from §1 would be distinguishable with probability tending to one inside a space of dimension $2^{2g}$, where the uniform success probability for $d$ messages is at most $2^{2g}/d$ by summing POVM traces.

For a mixed example add independent diagonal random bits to the edges, perform phase flips controlled by those local flags and retain the flags. Undoing the gates and dropping the flags returns the toric state, and the forward channel prepares the mixture. Its invariant is therefore exactly the same. The mixture has a gapped purification using local flag pairs. Starting with a pure toric ground state, its physical and normalized vectorized correlations obey the local clustering condition by the product ancillary construction and finite-depth gates. This example requires access to the flags and does not assert correction of arbitrary unflagged dephasing.

In the other direction a product pure reference has only one locally indistinguishable state up to negligible distance, by the input-projector union bound. The maximally mixed product state is two-way connected to it by on-site replacement. It admits very large incidental coherent families. For instance take a fixed number of random orthogonal vectors on the full lattice. Each fixed superposition has Haar-distributed local reductions with expected squared Hilbert–Schmidt error at most the inverse complement dimension by the swap second moment. Testing basis states and pair superpositions with phases $1,i$ controls all blocks by polarization. Converting to trace norm costs at most the square root of the patch dimension. A union bound over disks of radius up to $\sqrt L$ on a regular two-dimensional lattice gives exponentially good local indistinguishability for a suitable choice. These pure physical states are extreme. Yet the invariant there is trivial. The hypotheses cannot guarantee positive logical capacity for every reference.

## Relation to the literature

The question comes from [§II C of the classification paper](https://arxiv.org/pdf/2405.02390). [Local reversibility](https://arxiv.org/abs/2507.02292) and [finite Markov length](https://arxiv.org/abs/2404.07251) treat stronger notions of recoverability. [Dressed higher-form symmetries](https://arxiv.org/abs/2611.19442) studies recovery and logical operators, particularly for deterministic recovery. Here we use a single low-energy output test, retain the complete environment and lift a projective family of extreme states. The channel need not be an operator-algebra homomorphism on the entire input space.
