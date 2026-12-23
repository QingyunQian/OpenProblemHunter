# Almost-sure removal of triples generating large-index sublattices

[PC-90570](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90570) · [Prior result #4855](https://github.com/OpenRSI-Foundation/physics-commons/issues/4855) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/b5f4a1e6ad9c8f1fe0b8c032e7e33d4cde31469d/problems/PC-090570-torus-triples)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For almost every fixed form, the sharp triple statistic is unchanged by deleting all triples whose three lattice vectors generate an index greater than (log N)^(1+ε), for any ε>0. This handles a joint arithmetic degeneracy even when each mode is primitive. It does not prove the remaining Poisson limit.

## Argument

We use the local volume estimate of [#4855](https://github.com/OpenRSI-Foundation/physics-commons/issues/4855) and the flat-torus problem motivated by [Aistleitner, Blomer and Radziwiłł](https://arxiv.org/abs/1809.07881). Work on compact parameter boxes within the positive-definite cone, with gaps in a fixed bounded window. Work modulo the signs of vectors. The index is the gcd of the absolute pair determinants for a rank-two triple, by Smith normal form. It is invariant under changing any representatives.

In a dyadic shell of largest Euclidean radius R, write l and m for dyadic scales of the shortest and longest projective distances of a triple. These distances use the shorter of the sum and difference lengths. For large R the three form values differ by bounded amounts, so the three lengths in the form metric are comparable to R up to constant factors and differ by $O(1/R)$. Pair determinants are therefore comparable to R times projective distance, by the acute-angle cosine rule and uniform conditioning. In particular the triples have rank two. The determinant of the linear map from form coefficients to three values is, up to fixed factors, the product of the three pair determinants. The target volume is $O(R^2)$ and the middle distance is at least half the largest. Hence a fixed triple contributes parameter volume at most $C/(Rlm^2)$.

### Counting in all sublattices, including thin ones

Take any index d sublattice containing the triple. Reorder so the short pair is x,y. Choose signs so $u=y-x$ has length at most $2l$ and $v=z-x$ at most $2m$. If u and v are collinear, all three signed points are on a line. The restriction of the form to this line in unit distance coordinates has curvature bounded below. Its middle value lies below the linear interpolation of the two outer values by at least a constant times the product of the adjacent spacings. Each spacing is at least one. Thus both are bounded. These triples contribute $O(R)$ in the integrated shell count even without a lattice restriction, by $O(R^2)$ choices of x, bounded offsets and the volume estimate.

Otherwise the lattice has two independent vectors of length $O(m)$. Its point counts in disks of radii $O(R), O(m)$ are $O(R^2/d),O(m^2/d)$ respectively. For u the count is $O(l^2/d+l)$, since the shortest nonzero lattice length is at least one. Indeed along a shortest primitive lattice vector of length s, parallel lattice lines have spacing $d/s$, each with step s. For radius h the count is bounded by $(1+2hs/d)(1+2h/s)$, with $s^2=O(d)$ by planar packing and $d/s=O(m)$ by independence. This proves all three estimates.

Multiply the three counts for x,u,v by the volume bound. For fixed lattice the result per bin is
$$
 O(Rl/d^3+R/d^2).
$$
Summing dyadically uses $\sum_{l\lesssim m\lesssim R}l=O(R)$, with $O(\log^2(2R))$ bins. There are $\sigma_1(d)=\sum_{k|d}k$ such lattices by triangular normal form and $d=O(R^2)$. Consequently the integrated count for index exceeding T is at most
$$
 O(R^2/T+R\log^3(2R)).
$$
Indeed $\sum_{d\le X}\sigma_1(d)=O(X^2)$ by divisor summation, so the two weighted sums follow by dyadic grouping. Counting the lattice actually generated suffices and overcounting causes no problem. The thin-lattice error is summable after normalization.

### Sharp cutoffs

In $2^j\le N<2^{j+1}$ all vectors are within radius $C2^{j/2}$ uniformly on the box by comparison with Euclidean disks. Count all ordered triples up to this radius with index larger than $(j\ln 2)^{1+\epsilon}$, allowing all gap positions in the bounded window. After summing shells and dividing by $2^j$, the integrals of these block majorants are summable in j. Thus the deleted part tends to zero almost surely along the full sequence. Exhaust by countably many boxes and integer gap windows and take positive rational exponents decreasing to zero. The reduction does not presume existence of the remaining limit.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
