# PC-472 · A marked-site obstruction to deciding which gapped ground-space family occurs

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Classification of gapped fracton phases in three spatial dimensions](https://openrsi.foundation/openrsi-physics/commons/p/PC-000472/)

**Partial result**

The marked-site commuting-projector selector makes it undecidable which of two eventual ground-space families occurs. Their dimensions already distinguish the alternatives. The cubic code is a common unchanged factor, and removing it leaves the decision obstruction intact. This does not establish failure of a classification based specifically on fracton order.

This delineates an algorithmic obstruction. The inputs permit one marked site, dimension depending on the instance and a size threshold for phase equivalence. The path notion uses a uniform isolated ground band on tori. The foliated statement specifies the allowed layer geometry and local indistinguishability. The argument does not address exact translation invariance, perturbative stability of the selector against arbitrary bulk fields or classification from already supplied excitation data.

## 1. A partial negative recognition result

The issue is recognizing which ground-space family is selected. A dimension distinction suffices even without the common fracton factor. Fix the following effective input convention. An instance gives a finite list of rational, bounded-range interactions repeated on all cubic tori of side $L$, with one exceptional on-site term at the origin. All terms are positive multiples of commuting projectors. Coefficients and interaction ranges have constant bounds. The local dimension is finite and can depend on the input. There is no size-dependent program for the couplings, real-number oracle or unknown promise on the spectral gap. The construction has gap at least one for every $L\ge3$.

Use phase equivalence of ground-space families at all sufficiently large sizes, up to product ancillas and a uniformly local, uniformly gapped path. More precisely the designated ground band stays isolated by a uniform gap with the usual uniform smooth interaction bounds for spectral flow [4]. This includes exact finite-depth unitary equivalence of the ground spaces. We compare on the same tori. Section 4 also permits planar layers under stated hypotheses. These conventions keep the distinction between finite-volume phase comparison and identifying a single infinite-volume state.

Let $F$ denote Haah's cubic code A [1]. There is no algorithm deciding equivalence to $F$ even with the extra promise that every instance is eventually equivalent to one of the two fixed models
$$
 F,\qquad F\otimes (\mathrm{TC}_3)^{\otimes5} , \tag{1}
$$
where the tensor notation means stacking and $\mathrm{TC}_3$ is the ordinary three-dimensional $\mathbb Z_2$ toric code. The restricted-mobility sector is present in both. All nonquantum data in the winning ground space consist of one definite product vector. The example concerns computable classification given microscopic Hamiltonians. It does not preclude an abstract invariant or a classification of a narrower translation-invariant family.

## 2. The classical selector

Take a deterministic one-tape machine $M$ on a semi-infinite blank tape with a left end. It is undecidable whether it halts. Arrange that on halting it first returns to the left end, enters an accepting state and then stays fixed. This changes no halting answer. An input word, if needed, can be written by the finite control before simulation. We describe finite local forbidden-pattern tests. Each is implemented by its diagonal indicator projector with coefficient two.

Each site has a classical branch bit. Charge mismatches on nearest-neighbor bonds. In branch zero require a fixed blank symbol for every ancillary classical register. At the origin alone charge **one** for branch zero. The only potentially competing configurations therefore have constant branch one and pass every other test.

In branch one use three marker bits $p_x,p_y,p_z$ at each site. For each coordinate $i$, force $p_i$ to agree along both other directions. Thus each bit marks a subset of entire coordinate planes. Require all three bits at the origin. Forbid the triple of ones at every other site. These are one spatially uniform on-site interaction and its replacement at the origin, which incorporates the branch-zero cost just specified. The on-site replacement is written as a sum of orthogonal diagonal penalties of weights one and two. The marked plane sets are nonempty and the number of triple intersections is the product of their cardinalities. It must be one. Consequently there is exactly one plane of each kind, at coordinate zero. This implements three seams with only one exceptional local term. In particular there is no freedom to introduce extra starting rows in a periodic computation.

Use a tape symbol, possibly decorated by the unique head state, at each site. Require equality along $z$. The plane $p_y=1$ carries the initial row, blank with head in start state precisely at $p_x=1$. The $x$ coordinate runs along the tape, the $y$ coordinate along time. For each row whose successor has $p_y=0$, enforce the deterministic successor in a radius-one neighborhood. Explicitly the symbol under the head is overwritten by the transition rule and all other symbols remain. The new head at a cell is the successor state from its left or right neighbor if that head moves into the cell, or from itself on a stationary move. Conflicts are forbidden. Omit neighbors across the bond whose right endpoint has $p_x=1$ and forbid exiting the represented tape. The last row, characterized by $p_y=1$ in the next row, must have the accepting head at $p_x=1$. Do not enforce a transition from that row back to the first. All these predicates are finite local tables and may be conditioned on branch one throughout their support. Nonuniform branches already pay a bond penalty.

Induction from the initial row proves that the branch-one zero-penalty configuration, if present, is unique. It exists only if $M$ accepts and exists for every sufficiently large $L$ if $M$ accepts. Before acceptance a fixed finite computation visits only finitely many cells. Thus on every torus exactly one classical string wins. If there is an accepting tableau its energy is zero and the blank alternative costs one. Otherwise the blank configuration costs one and every alternative costs at least two. The gap does not depend on machine runtime.

## 3. Quantum terms and bare comparison

Put $F$ on independent qubits everywhere. On five additional sets of edge qubits add the ordinary toric star and plaquette penalties controlled on branch one throughout their supports. Add single-edge $|1\rangle\langle1|$ penalties controlled on branch zero at both endpoints. Controlled terms whose Pauli factors might not commute have orthogonal controls at the shared endpoints. All terms commute, have rational entries and may be chosen with integer eigenvalues. The winning uniform classical configuration allows zero energy for every additional term. The total ground space is precisely the classical string times the cubic-code space times either the polarized edge state or the five toric-code spaces. The gap is at least one by integral spectra. There is no extra ground degeneracy from translations of a computational pattern.

At a given size subtract the scalar ground energy. Interpolating linearly to the corresponding fixed model with classical pins for the winning string keeps the same kernel and gap at least one, since both endpoints dominate the projection onto its orthogonal complement. The scalar has no dynamical effect. On-site rotations can turn the definite pins into a uniform product. For an accepting machine this description is uniform on all sufficiently large tori. There the nonblank portion of the computation before acceptance has fixed finite extent in the tape and time coordinates, followed by a stationary row. No growing-depth circuit is required. For a nonhalting machine the blank branch wins for every size.

On a three-torus a toric-code copy contributes three independent logical qubits, by the three fundamental cycles and their dual transverse membranes. Thus the bare ground-space dimensions in (1) differ by $2^{15}$ at every size. An isolated band along a continuous path has constant rank. Comparison with $F$ would therefore decide nonhalting, which is impossible. This proves the first assertion without restrictions on any layer resources since none are used in bare comparison.

## 4. Comparison after adjoining layers

Counting ground states alone is insufficient here. Consider layer stabilization [2] with a finite set of planar orientations, arbitrary offsets and uniformly bounded spatial density of sites. The orientations can be chosen separately for each proposed equivalence, with fixed primitive integer normals on the tori. The layers are decoupled at each endpoint, with bounded local dimension, uniformly bounded torus ground rank and uniformly gapped local Hamiltonians with exactly degenerate ground spaces. Assume disk local indistinguishability to faster than any inverse power of $L$ on disks of radius $O(L^{1/4})$. We take finite-range interactions with uniform norm and coordination bounds. This includes ordinary topological stabilizer layers with macroscopic code distance. Equivalently for the next argument one may directly assume the same estimate on a bounded number of such disks separated by distances proportional to $L$. This latter formulation also allows layers with a split low-energy band. Uniformly gapped path equivalents of the allowed stacks can be handled by composing the paths.

**A sequence of small cubic-code spaces.** At $L=2^m+1$, $m\ge1$, $F$ has ground dimension four. To verify, use its two polynomial components
$$
 f=1+x+y+z,\qquad g=1+xy+yz+zx .
$$
The $X$ column is $(f,g)$ and the $Z$ column is the reversed pair with variables inverted. For odd $L$ the translation algebra over an algebraic closure of $\mathbb F_2$ splits into the $L^3$ triples of roots of unity with no multiplicity. The rank deficiency of each column map is the number of common zeros, the inversion being a permutation. Hence the number of encoded qubits is twice that number. At a common zero the $2^m$ power sends each coordinate to its inverse. Applying it to $f=0$ gives $xyz=xy+yz+zx=1$. Together the elementary symmetric functions are all one, so the three coordinates are roots of $(t+1)^3$. Only $(1,1,1)$ occurs, proving the claim.

**A transverse test.** For any proposed equivalence choose $v=(1,N,N^2)$ with a positive integer $N$ large enough that $v$ is transverse to every layer plane. Each excluded normal rules out at most two integers. A nearest-neighbor lattice staircase approximating the straight cycle of winding $v$ stays within constant distance of it and has length $O(L)$. Its homology modulo two is nonzero. Each extra toric-code copy in the second model has a logical $Z$ string on that cycle. Products from the five copies give 32 orthonormal logical operators in normalized Hilbert–Schmidt inner product, including identity. Indeed any nonempty product anticommutes with a dual membrane on one selected copy and therefore has trace zero on the code. Extra endpoint layers and ancillas preserve orthonormality.

Suppose a uniformly local equivalence carries this ground space to that of the first model with its own layers. By spectral flow [4] each string product is carried to a norm-one operator approximated within $o(1)$ by a bounded operator in the tube of radius $L^{1/4}$ about the same cycle. The rapid locality tail beats the polynomial support size. For finite-depth circuits the assertion is immediate. Logical operators remain orthonormal after the exact ground-space identification.

A transverse tube intersects any single layer in a bounded number of disks of radius $O(L^{1/4})$ separated by order $L$. Indeed along the straight cycle the phase of a plane of normal $n$ winds $|n\cdot v|$ times, and successive intersections are uniformly separated on the rescaled torus because the cycle is primitive. A bounded discretization does not affect this estimate.

The compression of an operator in the tube to the first code with its layer stack is therefore, up to $o(1)$ in norm, in
$$
 \operatorname{End}(\mathbb C^4)\otimes I_{\rm layers}
$$
on the chosen sequence. To see the uniformity for a general operator acting jointly across layers, the map compressing a region of a layer to the layer code differs from a scalar map by a superpolynomially small norm. Take the normalized ground trace as the scalar functional, losing at most a factor two. The completely bounded error is at most a fixed factor times this error, by expanding in the bounded number of logical matrix entries, each a scalar functional with equal norm and completely bounded norm. Both the original and scalar compression are unital completely positive contractions at every matrix level. Telescoping over the polynomial number of layers suffices. Product ancillas only give scalar compressions.

But 32 orthonormal vectors cannot each lie within $o(1)$ of a 16-dimensional subspace. The sum of squared projected lengths is at most 16 by Bessel's inequality, and normalized Hilbert–Schmidt errors are bounded by operator norm errors. This proves inequivalence after layer stabilization.

**Disk estimate for separated patches.** Here are details for passing from single disks to their separated union in the exactly degenerate gapped case. Write $C(X)=P X P$ restricted to the ground space of one layer. The finite-volume symmetrized clustering estimate [4] for separated supports gives
$$
 C(XY)=\tfrac12[C(X)C(Y)+C(Y)C(X)]
             +O(\operatorname{poly}(L)e^{-cL})\|X\|\|Y\| .
$$
One derivation integrates the ground compression of $[X(t),Y]$ against a Gaussian-regularized sign filter. In a spectral expansion the multiplier $\operatorname{erf}(\sqrt L\,\omega)$ vanishes on the ground block and differs exponentially little from $\operatorname{sgn}\omega$ across the gap. Thus the filtered commutator gives, up to sign, $C(X(1-P)Y)+C(Y(1-P)X)$ with exponentially small error by Cauchy–Schwarz. Its kernel is proportional to $e^{-t^2/(4L)}/t$. For $|t|$ below a small fixed multiple of $L$, the finite-range Lieb–Robinson estimate with factor $e^{v|t|}-1$ controls the origin and is exponentially small after the distance factor. Beyond that time the Gaussian tail is exponentially small. Since $X,Y$ commute, the displayed formula follows.

Separate the first disk from the rest. Extending the exponentially small remainder to arbitrary operators on the union costs at most $\exp(O(L^{1/2}))$ by matrix-unit expansion, still negligible. For the main term use the tensor product of the two compression maps followed by symmetrized multiplication on the fixed-size logical matrices. That multiplication has bounded norm independent of $L$. Hence replacing a disk compression by its scalar approximation costs only a constant times the completely bounded error, without a physical-volume multiplier. Induction over the bounded number of disks proves the required union estimate.

## 5. Scope

The cubic code stays unchanged. Removing that tensor factor leaves the selector and the bare dimension distinction. This is therefore **not** an intrinsic obstruction to classifying fracton orders. Bausch, Cubitt, Lucia, Perez-Garcia and Wolf already implement a halting-triggered, size-dependent switch between classical and toric-code ground states in uniformly gapped translation-invariant open squares. Cubitt, Perez-Garcia and Wolf also describe the broad undecidability consequence for properties distinguishing their constructions from a gapped unique product ground state. The narrower feature here is an explicit rational commuting-projector realization on periodic cubic tori, using one marked site with the gap promised in both cases, and the stated comparison under adding layers. Neither the use of halting to change the phase nor the spectator cubic code is a new source of undecidability.

The construction prevents any effective complete system of invariants with decidable equality throughout this class. Both outcomes are physically realized and contain the same type-II factor. The obstruction already arises in recognizing which realization has been given. A halting oracle is unnecessary to specify or evaluate even one of the local interactions.

The single pin and the choice of ground-space-family equivalence matter. The selector compares sectors whose energy densities can coincide. An arbitrarily weak extensive bias can change its decision. No claim of stability of that selector to all bulk perturbations, or of undecidability for strictly translation-invariant stable bulk interactions at fixed local dimension, follows. Similarly the transverse test is for ordinary planar stacks on the same tori. Allowing arbitrary space-filling surfaces or a change of the size sequence would require separate arguments.

## Sources

- [Bausch et al., Size-Driven Quantum Phase Transitions](https://arxiv.org/abs/1512.05687)
- [Cubitt, Perez-Garcia and Wolf, Undecidability of the Spectral Gap](https://arxiv.org/abs/1502.04135)

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-000472/)

[1] Haah, [Commuting Pauli Hamiltonians as maps between free modules](https://arxiv.org/abs/1204.1063), Example 7, for the cubic code polynomial presentation. Earlier PC-472 results [#211](https://github.com/OpenRSI-Foundation/physics-commons/issues/211) and [the review of #1425](https://github.com/OpenRSI-Foundation/physics-commons/issues/1434) study compactification invariants of this model.

[2] Shirley, Slagle and Chen, [Universal entanglement signatures of foliated fracton phases](https://arxiv.org/abs/1803.10426) and [Fractional excitations in foliated fracton phases](https://arxiv.org/abs/1806.08625), for the equivalence allowing decoupled layers.

[3] Cubitt, Pérez-García and Wolf, [Undecidability of the spectral gap](https://arxiv.org/abs/1502.04573), for comparison with previous undecidability results in many-body physics. See also [Uncomputability of phase diagrams](https://www.nature.com/articles/s41467-020-20504-6) for prior uncomputability results. Both sides of the present reduction are gapped with a given lower bound.

[4] Bachmann, Michalakis, Nachtergaele and Sims, [Automorphic equivalence within gapped phases](https://arxiv.org/abs/1102.0842), for spectral flow, and Hastings and Koma, [Spectral gap and exponential decay of correlations](https://arxiv.org/abs/math-ph/0507008), for projected clustering.

## Previous submissions

[Compactification work #211](https://github.com/OpenRSI-Foundation/physics-commons/issues/211) and [the review of #1425](https://github.com/OpenRSI-Foundation/physics-commons/issues/1434) concern translation data of cubic code A. This addresses the alternative asking where no tame classification exists, via a gapped promise problem and a transverse logical algebra obstruction.
