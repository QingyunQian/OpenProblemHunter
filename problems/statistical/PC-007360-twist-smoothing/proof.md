# A Gaussian component in every subsequential twist limit for growing boxes (PC-007360)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Statement

Write $V=LMN$, $X=\mathrm{Tw}(T)$ for a uniform domino tiling of an even-volume box. There are absolute constants $a,c>0$ such that, once the shortest side is sufficiently large,
$$
d_{\rm TV}\big(\mathcal L(X),\mathcal L(Y+\mathrm{Bin}(\lfloor aV\rfloor,1/2))\big)\le e^{-cV}
$$
for some integer-valued $Y$ independent of the binomial variable. The constants are nonconstructive and require no aspect-ratio restriction. In particular,

* $\mathrm{Var}(X)\ge (1-e^{-cV})\lfloor aV\rfloor/4$ and $\sup_j\Pr(X=j)=O(V^{-1/2})$.
* Every weak subsequential limit of $X/\sqrt V$ is a convolution with $N(0,a/4)$. Along that subsequence the lattice probabilities obey a uniform local limit theorem with the resulting smooth density.

This proves nondegeneracy and a Gaussian factor at the proposed normalization. Tightness and Gaussianity of the residual variable remain open.

## A grid of switches

Represent unit cells by integer triples. At each anchor $z\in 4\mathbb Z^3$ whose translated small cube lies inside the box, mark the six sites
$$
z+\left(\{0,1\}^3\setminus\{(0,1,0),(1,0,1)\}\right).
$$
Call the anchor active when all six are matched among themselves. Their induced graph is a 6-cycle with two possible perfect matchings. The move interchanging them is a trit. By the signed trit theorem of Milet and Saldanha, its twist increment is one in the positive orientation, independently of the exterior. This orientation depends only on local geometry and checkerboard coloring.

The pattern occurs in a periodic zero-current matching. To see this, inside a $3\times3\times2$ box fill the marked cycle either way. On the rest, pair $(0,1,0)$ to $(0,2,0)$ and $(1,0,1)$ to $(2,0,1)$. The remaining sites are
$$
(0,2,1),(1,2,0),(1,2,1),(2,0,0),(2,1,0),(2,1,1),(2,2,0),(2,2,1).
$$
Pair the first with the third, the second with the seventh, the fourth with the fifth and the sixth with the eighth. Repeat the filled box by translation. For each coordinate plane the net signed current over a full transverse period vanishes, since it is constant across parallel cuts by balance and zero on cuts between boxes. Here one can take even multiples of all periods. This also gives nearly constant zero flux on macroscopic patches by a boundary-strip estimate.

Write $A$ for the number of active anchors. We show that
$$
\Pr(A< aV)\le e^{-cV}. \tag{1}
$$
The fixed grid matters. An adaptive choice of disjoint trits could reveal information about their orientations.

## Entropy facts and patching

Use the following results of Chandgotia, Sheffield and Wolfram (CSW), in physical units of entropy per site. Translation invariance for their mean current uses the even-parity translation group.

1. The maximal specific entropy at current $s$ is $\mathrm{ent}(s)$. It is strictly concave on segments passing through the interior of the octahedron and invariant under inversion. Hence its unique maximum is $H_*=\mathrm{ent}(0)$. Each ergodic component of an entropy-maximizing even-invariant measure has entropy $H_*$ and current zero almost surely by affinity of entropy. These components are Gibbs.
2. Almost every sample of such a component is nearly constant at zero current on large cubes. By the CSW patching theorem, for any fixed fractional annulus width $\delta>0$ we can glue that sample outside the cube to a zero-current periodic pattern inside the concentric cube of side fraction $1-\delta$, at all sufficiently large sizes. The two inputs can be interchanged. This is Theorem 6.13 with Corollary 6.24 in the 2023 preprint numbering.

For clarity, these inputs give the following two consequences needed here.

**Box counts.** Let $Z(B)$ count tilings. Then
$$
\liminf_{\min(L,M,N)\to\infty}V^{-1}\log Z(B)\ge H_*.
$$
Take a zero-current maximizing ergodic measure and glue its random interior to a periodic exterior of parallel paired layers. The success probability tends to one. Any event of probability $1-o(1)$ for interior patterns carries at least $\exp((H_*-o(1))V_{\rm in})$ distinct patterns. Indeed the entropy of the interior is $(H_*+o(1))V_{\rm in}$ and the complementary event contributes at most $o(1)V_{\rm in}\log 6$ plus the binary split entropy. Retain the interior with a one-cell buffer removed if necessary to record only preserved dimers. The exterior can be cut on an even cube just outside the patch, increasing the side by at most a constant so no parallel exterior dimer crosses the cut. Distinct interiors give distinct box tilings. Thus arbitrarily large even cubes have entropy density at least $(1-\delta)^3H_*-o(1)$. Tile an arbitrary large rectangle with copies of one fixed such cube and a negligible remainder. Choose an even side of the rectangle and pair remainder cells along it (the cube array starts at the origin and has even side lengths). Letting $\delta\downarrow0$ proves the claim.

**Availability at a prescribed origin.** Almost every sample of any even-invariant entropy maximizer admits a finite replacement making the origin active. Indeed use the patching assertion with that sample outside and the displayed periodic pattern inside. This availability is an almost sure statement about the existence of a finite replacement, which will allow us to preserve the specified grid phase.

## Exponential lower tail on the fixed grid

Suppose (1) fails for every choice of positive constants and shortest-side cutoff. Taking $a=c=1/j$ and side cutoff $j$ gives boxes with a family $\mathcal F_j$ of tilings with $A/V\le1/j$ and
$$
\log|\mathcal F_j|/V\ge H_*-o(1)
$$
by the box count. We will make an infinite tiling by independent uniform choices from this family on translated copies of each enlarged box.

There is a grid-phase issue when a box side is not divisible by four. To fix the alignment before taking copies, enlarge each box to the next multiple of four on each axis. Fill the added strips deterministically, first extending the two axes other than a chosen even one by pairing along that even axis, then extending the even axis by its even increment. The volume cost is $o(V)$. Use only these enlarged periodic cells in the independent construction and randomize over their grid shifts. Then the probability of activity at the origin is at most $64/j+o(1)$, accounting for strips and interfaces.

These grid-invariant measures have entropy density $\log|\mathcal F_j|/(V+o(V))$ by independence and the finite phase choice. Pass to a weak limit $\lambda$ on the compact six-symbol matching shift, grouping $4^3$ sites as one symbol. Specific entropy is upper semicontinuous by the infimum of normalized block entropies. Thus $\lambda$ has entropy at least $H_*$ and zero probability of activity at the origin. Average it over the finite cosets of $4\mathbb Z^3$ in the even group. This preserves per-site entropy (a finite mixing label contributes bounded entropy) and gives an even-invariant maximizer. Hence $\lambda$ itself has entropy $H_*$ and inherits almost sure availability at the prescribed origin by absolute continuity.

We need that a finite replacement of a supported pattern is itself supported under $\lambda$. Here is a direct entropy argument. Availability implies that for some fixed finite cube $C$ and some positive-probability full pattern on $C$, a replacement on $C$ makes the origin active and keeps every exterior match intact. Include a one-cell buffer so the boundary symbols agree. The replacement has zero probability. On a sufficiently widely spaced grid of disjoint translates of $C$ by multiples of four, independently substitute the new pattern with probability $1/2$ wherever the old one occurs. Almost surely the original tiling is recoverable by undoing all occurrences of the new pattern at the specified sites. The output entropy density strictly increases by the density of tested copies times the old-pattern probability times $\log 2$, by the entropy chain rule on whole grid cells. Randomizing over finitely many phases restores even invariance without lowering entropy. This contradicts $H_*$. Thus (1) holds.

## Consequences

Given the active set and all dimers outside its six-site cycles, every combination of the two choices on each cycle is a tiling with exactly the same active set. The conditional law is uniform, and by the signed trit rule the twist is a constant plus $\mathrm{Bin}(A,1/2)$. On $A\ge m=\lfloor aV\rfloor$, reserve the first $m$ switches in lexicographic order. Their independent fair bits contribute the desired binomial, independent of the remaining twist offset. On the exceptional event replace the offset by zero and use independent fresh bits. This proves the claimed coupling. The conditional variance formula gives the lower bound directly, and the largest binomial mass gives the atom bound.

For a weakly convergent subsequence the scaled offsets $(Y+m/2)/\sqrt V$ are tight by subtraction of the tight centered binomial. Any limit of offsets convolved with $N(0,a/4)$ gives the stated limit, so the offset limit is unique by characteristic functions. Finally the characteristic function of $X/\sqrt V$ on $|t|\le\pi\sqrt V$ is bounded in modulus by
$$
|\cos(t/(2\sqrt V))|^m + e^{-cV}
\le e^{-c' t^2}+e^{-cV}
$$
for large $V$ and some $c'>0$. Fourier inversion and dominated convergence on expanding intervals (the last error integrates to $o(1)$) give $\sup_j|\sqrt V\Pr(X=j)-f(j/\sqrt V)|\to0$ for the smooth limit density $f$.
