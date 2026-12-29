# The cost of fully addressable T gates on arbitrary subspaces of the cubical tower


Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver


**Partial answer to [PC-90433](https://github.com/OpenRSI-Foundation/physics-commons/issues/3548).** We bound how much of one proposed parent code can carry individually addressable T gates. We allow a new encoding onto any subspace and do not require the gates to preserve the parent code off that subspace. The existence problem for other families stays open.

## Result

Take the eight-axis CSS tower of [Li, Li, Han, Zheng and Liu](https://arxiv.org/pdf/2612.39619#page=49), equations (5.53)–(5.54), at $\ell=3$. Use their sufficiently large fixed parameters with odd $M\ge257$ and $\nu\ge4$. Fix a finite radius on the base and take a sufficiently large tower member. Write $K$ for its number of logical qubits. Let $\mathcal D$ be a subspace of dimension $2^k$ inside that code. Assume that in one encoding onto $\mathcal D$, for **every** individual logical qubit some product of diagonal physical factors acts as T on it and identity on the other $k-1$ qubits, up to a global phase. Each factor may read any set of bits in a neighborhood of the specified radius, including local parity extensions. The original bits read by a factor must be in one such neighborhood. There is no other restriction on the number or the angles of the factors.

Then the number of discarded logical qubits has the following lower bounds, with each row interpreted under its stated assumptions.

| Subspace | Gates | Lower bound on $K-k$ |
|---|---|---|
| Arbitrary | Arbitrary local diagonal factors as above | $10^{-12}K$ |
| Arbitrary | Integer powers of physical T on bits or local parities | $K/1501$ |
| Affine binary support in the parent coset basis, including any stabilizer subcode | Arbitrary local diagonal factors as above | More than $K/30$ when $K>0$ |
| Same affine support, using the specific weights and truncation in the paper | Arbitrary local diagonal factors as above | $(1/6+37/(3\nu))K$ |

The main point of the first row is uniformity in the field size and the absence of a support assumption. We have made no attempt to optimize that constant. The bounds allow a positive rate of individually addressed bits. In particular they are compatible with the selected logical subspace used in [equations (5.59)–(5.60) of Li et al.](https://arxiv.org/pdf/2612.39619#page=51).

A further result applies to **any** distance-$d$ parent code. To realize a restriction of relative dimension $2^{-c}$ by a new stabilizer code with extra systems under a specified unitary, at least $c$ members of every independent generating list must touch at least $d$ old sites after conjugation. We also give a quantitative obstruction for approximate containment. The [proof for auxiliary systems](ancillary.md) specifies the ambient spaces and the decoding hypothesis.

## Reading the proofs

* [Mixed differences](differences.md) extend the local relations in [#13542](https://github.com/OpenRSI-Foundation/physics-commons/issues/13542) to independent inputs. A local product normalized to one on the coboundaries takes sixteenth-root values and has zero fifth additive differences on all cocycles. With the stated parameters the normalized values in fact form the full cyclic subgroup of their largest order, attained on one field line.
* [Projection and rank](rank.md) bounds the number of independent linear forms whose tensor squares can agree with mixed polarizations of quadratics having a large common zero set. Section 4 already proves the physical T result on arbitrary subspaces.
* [Affine supports](support.md) uses three separated sets of scalar characters and a second-order lift in the group algebra. [The common-period refinement](sixth.md) exploits the construction's specific weights. [The exact lift](lift.md) proves that a residual square obstruction vanishes, which will allow additional restrictions in the next argument.
* [Entropy reduction](entropy.md) handles a general subspace by selecting one representative for each joint eigenvalue tuple. Four translates of this set control signs of second differences. Their entropy bounds the analytic rank of the tuple of quadratic labels. A trilinear slice-rank theorem then leaves many linear labels on a large subset.
* [The cubic argument](cubic.md) finishes the arbitrary-angle, arbitrary-subspace bound. One more difference produces cubic exponents modulo four. Each biased linear combination becomes quadratic on a slice that may depend on the combination. The mixed matrix there is forced by the exact lift. Averaging independent diagonal entries bounds the size of the common zero set.

The prior affine-support bound in [#13542](https://github.com/OpenRSI-Foundation/physics-commons/issues/13542) lost a fraction $1/[E:\mathbf F_2]$. Its separate one-half bound was for a specific phase mechanism. The uniform estimates here use the underlying local tensor calculation and the same distance hypothesis. They are specific to the stated tower. The [verification log](log.md) links the dependencies, finite tests and [dated record](trace/README.md).
