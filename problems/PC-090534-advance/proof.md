# A uniform variational gap for separated multi-spin patches on the diamond AKLT torus

[PC-90534](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90534) · [Prior result #4857](https://github.com/OpenRSI-Foundation/physics-commons/issues/4857) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/59912b91c17f746f942473d3893c14c3fde69248/problems/PC-090534-diamond-single-site)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For every fixed size bound, take arbitrary separated connected patches such that each outside neighbor touches its patch just once. Arbitrary complex operators on each patch with zero rotational average, summed over all these patches and applied to the valence bond state, have a uniform positive Rayleigh lower bound. This includes genuine two-spin operators on induced matchings. We do not prove a full spectral gap.

## Argument

Use the spinor and coherent-state conventions of [#4857](https://github.com/OpenRSI-Foundation/physics-commons/issues/4857), including the trail saving attributed there to Chandler. Let $\Omega$ be the normalized singlet. Patches S are nonempty connected proper vertex sets of size at most b with graph distance at least two from each other. Require that distinct edges leaving S end at distinct exterior vertices. The latter holds for every individual bond since the torus is simple and bipartite. Assume the Haar average of $U_S O_S U_S^*$ under joint spin rotations on S vanishes. We prove
$$
 \langle\Psi,H\Psi\rangle\ge c_b\|\Psi\|^2,\qquad
 \Psi=\sum_S O_S\Omega .
$$
The separation is essential to this argument. The larger one-site subspace with intersecting incident edge sets was treated differently in #4857.

### The local estimate

Let $Q_S$ project onto the kernel of internal edge terms in S. Replace $O_S$ by $O_S Q_S$, which preserves its rotational-average condition and action on the ground state. Put $H_S$ equal to the sum on all edges meeting S. For every normalized vector F in the kernel of $H_S$ on S and its immediate exterior, we claim
$$
 \|H_S^{1/2} O_S F\|^2\ge c_b'\|O_S\|_{\rm HS}^2.
$$
The spinor polynomial representation assigns degree four per site. The maximum-spin projector kills a polynomial exactly when it vanishes on equal spinors, equivalently is divisible by their antisymmetric bracket. Distinct edge brackets are relatively prime. Thus F is the product of all brackets meeting S times a residual polynomial in exterior variables alone, since every degree at S is exhausted.

For fixed exterior spinors y let $W(y)$ be the product of internal brackets and the incident external linear forms in the patch variables. Such vectors span the range of $Q_S$. Indeed each patch site needs as many residual degrees as outgoing edges, each outgoing linear form can be independently specified, and powers of linear forms span homogeneous polynomials. If the energy on the left vanishes, the same divisibility applied to the output gives $O_SW(y)$ proportional to $W(y)$ for generic y where the input residual is nonzero. A finite-dimensional operator has finitely many eigenvalues. The parameter space cannot be covered on a dense open set by a finite union of proper polynomial zero sets, so a single eigenvalue works identically. By spanning, $O_S$ is a scalar times $Q_S$, necessarily zero by rotation averaging. Compactness on the two unit spheres proves the claim, uniformly since there are finitely many bounded-size incident graphs. The reduced ground state is a mixture of such F. Each edge projective term sees at most one patch, hence
$$
 \langle\Psi,H\Psi\rangle\ge c_b'\sum_S\|O_S\|_{\rm HS}^2.
$$

### Correlations of general nonscalar patches

The spin-two coherent resolution and its invertible symbol map on harmonics through degree four, tensored on S, give a polynomial insertion for each $O_S$. Use the rotation-equivariant inverse, so the simultaneous rotation average of the insertion vanishes identically. The coefficient norm is bounded by $C_b\|O_S\|_{\rm HS}$. For two disjoint patches their Gram entry is the integral of the two insertions in the positive sphere model with edge weights $1+n_x\cdot n_y$ after the bipartite reversal. Degrees at each marked site are bounded. We give details of the extension from one-site harmonics, since a patch may contract some of its marks internally.

Expand the edge product by occupied edges, and pair slots in each uniform sphere moment with coefficients $1/(3\cdot5\cdots(2p+1))$ for $2p$ slots. These pairings give loops and paths between polynomial slots. Terms with **no** path between the two patches vanish after tensor contraction. More explicitly group by degrees at each site and use the symmetric traceless harmonic tensors at those degrees. With no crossing path, contraction at the first patch defines a rotation-invariant linear functional on that coefficient tensor, since paired indices use the invariant metric. Its value on the rotational average is zero. The degree decomposition commutes with rotation, so this cancellation is valid at fixed degrees.

For the remaining terms remove all paths with polynomial endpoints, including within-patch paths and length-zero pairs. The loop configuration left contributes positively to the unmarked partition function. Removing a path of length j erases $j+1$ pairings, at a factor at most $3^{-j-1}$ in the original weight relative to what remains. The tensor contraction costs at most a fixed constant times the two operator norms in Hilbert–Schmidt metric. Labeling the bounded number of endpoints and recording the ordered edge trails and remaining pairings determines the original pairing, with at most bounded multiplicity. Each trail has no repeated edge. By the six-step saving of #4857 the number of length-j trails from a given vertex is at most $C3^j q^j$, $q=(723/729)^{1/6}$. Indeed after bond label a the six words $b,c,a,b,c,a$ for distinct a,b,c reuse that edge. Sum over all trail lengths, dropping mutual avoidance for an upper bound. At least one trail has length at least the distance between patches. After division by the partition function this gives
$$
 |\langle O_S\Omega,O_T\Omega\rangle|\le
 C_b q^{\operatorname{dist}(S,T)}\|O_S\|_{\rm HS}\|O_T\|_{\rm HS}.
$$
The diagonal bound follows by operator norm. Since torus balls have at most $2(2j+1)^3$ vertices at distance at most j and patches are disjoint, row sums of the scalar kernel are uniformly bounded. Schur summation finishes the proof. No decay of arbitrary scalar patch correlations was assumed.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
