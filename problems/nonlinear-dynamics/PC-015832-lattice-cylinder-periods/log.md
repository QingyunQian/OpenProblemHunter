# Research log for PC-15832

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The proof separates angular coverage from radial resolution. The orbit count gives arcs, while the mean square bound controls the lengths lost to correlations. Removing branch levels gives subcylinders of fixed area fraction. Repeated multiples then allow the fraction to be arbitrarily small.

## Verification

BNRW Thm 3.7 includes the O(T²) critical-line second moment at weight zero and allows residual poles strictly between 1/2 and 1. The factor R⁻² in Plancherel offsets the second moment up to frequency R. The surviving angular windows occupy a fixed fraction for each fixed accuracy. The same positive-area sets give near-return for every fixed finite family of multiples, so the 1/N upper limit for a common continuous spectral vector is impossible. No inference about singularity of a convolution is made.

## Scope

The posted second question concerns Lebesgue singularity for observables on the product. Mutual singularity between the factors alone does not settle that question. I do not settle arbitrary surfaces.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015832/)

[Official PC-015832](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/791.json) · [Chaika and Forni, Question 1.5 and Theorem 1.3](https://arxiv.org/pdf/2003.00890) · [Chaika and Hubert](https://arxiv.org/pdf/1510.05955) · [Burrin, Nevo, Rühr and Weiss, §§2–5](https://arxiv.org/pdf/1905.01493) · [Smillie and Weiss](https://www.math.tau.ac.il/~barakw/papers/nst.pdf)

## Prior work on this problem

Chaika and Hubert obtain disjointness with a typical-surface quantifier, and note the torus cover case. Chaika and Forni exclude common eigenvalues for almost every pair on every fixed surface. I use the Eisenstein estimates of Burrin, Nevo, Rühr and Weiss to handle arbitrary fixed lattice surfaces without averaging their shapes. The simultaneous-multiples argument also treats common continuous spectrum. No matching Commons submission was found.

## Revision · 2027-01-01 06:18:42 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17483#issuecomment-8271752287)

Corrected the disjointness attribution, specified the arithmetic and torus-cover cases in Remark A.14, and separated the maximal-type conclusion and the issue of comparing different lifted multiples.

Spectral strengthening on lattice surfaces and finite translation covers via simultaneous lifted return times. No general fixed-surface theorem outside this class.
