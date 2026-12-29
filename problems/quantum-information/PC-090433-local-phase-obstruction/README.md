# Full-space T is impossible for bounded-range diagonal gates in the eight-axis cubical tower

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**A partial answer to [PC-90433](https://github.com/OpenRSI-Foundation/physics-commons/issues/3548).** The question asks for full individual addressability by physical T powers on *some* good Pauli-LDPC family. We rule out an entire gate class on one candidate family. The existence question for other codes is open.

## Theorem

Take the CSS codes of [Li, Li, Han, Zheng and Liu, arXiv:2612.39619, equations (5.53)–(5.54)](https://arxiv.org/pdf/2612.39619#page=49) for $\ell=3$ and sufficiently large fixed parameters as in that paper, with odd walking-place parameter $M\ge257$. Fix any finite radius in the base, then take a sufficiently large member of the congruence tower. A product of diagonal physical phases, each reading bits inside one such neighborhood, can act on the **entire** logical space with just two distinct eigenvalues only if their ratio is $-1$.

In particular no such product acts as T on one logical qubit and identity on all others. This holds up to any global phase and for any encoding isometry onto the full code. It allows all of the following.

* Arbitrary real angles and arbitrary diagonal functions within each bounded neighborhood.
* Any binary bases inside the stalks, as well as adjoining local parities to each computational string with the same amplitudes. The radius is measured on the original input bits. There is no upper bound on the number of factors.
* Both physical T powers and the higher physical rotation level used in [equation (5.60)](https://arxiv.org/pdf/2612.39619#page=51). Every parity of bits from a single top cube of the total space reads bits in a single top cube of the base.

**Number of eigenvalues.** The [stronger spectral bound](values.md) forces at least four distinct values if any ratio has order at least four, and at least eight if any ratio has order at least eight. In particular a gate on just two logical qubits cannot have eigenvalues separated by a phase of order eight.

**Scope.** In [equation (5.59) and the following paragraph](https://arxiv.org/pdf/2612.39619#page=51) Li et al. evaluate their chosen gates with complementary logical bits set to zero. This narrower subspace may have different spectra. The result here is compatible with that action and does not address changing the code by adding logical constraints, growing interaction ranges, or general circuits containing nondiagonal gates. The proof takes the original tower description and its growing distance as inputs. It uses no assumptions about locality of the encoding isometry.

**Subcodes.** If the gate actions need only hold on a stabilizer subcode, or on any subspace with affine binary support in the original coset basis, [a counting consequence](subcodes.md) still forces loss of at least a fraction $1/[E:\mathbf F_2]$ of the original logical qubits. For the four-point mechanism discussed below this fraction improves to one half.

## How the proof works

An arbitrary local phase pattern can be reduced on the cocycles to a bounded-order dyadic phase because it must be constant on every stabilizer coset. On each field line we can then look at its Fourier coefficients for scalar multiplication. The geometry and jet evaluations of the code force many of those coefficients to vanish, even modulo higher powers of two. A nonconstant Boolean function cannot have these gaps modulo four.

The proof is organized to permit checking the arithmetic and the geometric parts separately.

1. [Spectral theorem](phases.md). This proves the statement with the local relation theorem as its input. It also gives a more flexible sufficient condition on $M,\nu$.
2. [Transfer of local relations](polynomial.md). This is the step from tensor products to general functions, including repeated Frobenius powers in characteristic two. It uses a filtration by polynomial degree and a detection argument over an infinite extension, followed by a lift one binary digit at a time.
3. [Center complexes](multi/box.md). A degree-two cocycle dual gives two shifts in homological degree. The base dimension is eight, so five factors already suffice without any separation condition. Fewer factors need a separated pair of twists in each tree direction.
4. [Twisted tensor calculation](multi/README.md), Sections 1–4. These verify the local evaluation rank, compute the homology on products of trees and justify descent through the fiber group, including in characteristic two. Section 5 gives a separate local decomposition for multilinear relations.

## Two complementary shorter results

* [A four-point test](special/README.md) covers the specific Pontryagin mechanism and its indicated extensions. If complementary bits in a binary linear coordinate system are frozen and the remaining bits are all to be individually addressed by such gates, **at least half must be frozen**.
* [A local bilinear test](special/physical.md) addresses all physical T patterns on this tower with local parity bits and gives a lower bound on the rank of any nonzero logical polarization. These two tests do not require the larger sufficient bound $M\ge257$ of the general spectral theorem.

For comparison, [Meiburg, arXiv:2609.38996](https://arxiv.org/abs/2609.38996) treats fully addressable good CSS codes, and separately addresses other sparsity and subsystem regimes. Prior results [#3989](https://github.com/OpenRSI-Foundation/physics-commons/issues/3989), [#13075](https://github.com/OpenRSI-Foundation/physics-commons/issues/13075) and [#13476](https://github.com/OpenRSI-Foundation/physics-commons/issues/13476) give general necessary conditions. The present theorem uses the geometry and field structure of the cubical codes, without a small upper bound on check weight or qubit participation.

See the [verification log](log.md) and [selected dated records](trace/README.md). The finite examples illustrate individual proof steps. The asymptotic exclusion is analytical.
