# PC-1326 · An exact shell algorithm and a transverse splitting transition for stealthy tori

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Connectivity of the stealthy hyperuniform ground-state set as constraints increase](https://openrsi.foundation/openrsi-physics/commons/p/PC-001326/)

**Full solution**

For any finite box I give a terminating construction of the component maps at all feasible shells. In a rectangular family N=4m the last connected transverse space splits in one shell into 2m−1 distinct unlabelled components. These then disappear in pairs down to one. The same split persists in every d≥2.

Finite N. The general construction takes the actual reciprocal shells as input. It need not be computationally cheap and implies no universal thermodynamic critical χ.

## What to count

Take the torus in fractional coordinates. For each shell form the map from the new path components to the preceding ones by inclusion. A fibre with two or more elements is precisely a split of surviving states. An empty fibre is extinction. Even equality of successive component counts need not settle the question. Here is both an exact finite prescription for these maps and a family where a large split can be evaluated analytically.

### Arbitrary dimension

Order the nonzero integer vectors up to sign by reciprocal metric length, retaining ties. Stop at the length of $N$ times a shortest vector. Indeed the first $N$ power sums along that direction cannot all vanish, by Newton's identities and the nonzero product of the phases. This gives a finite list even for skew boxes. If the metric is supplied numerically, exact shell order including ties is needed. Algebraic metrics suffice for effective enumeration.

Anchor label one at the origin. Use $d(N-1)$ complex variables on unit circles. For each representative $a$ put in the two real polynomial tests
$$
 1+\sum_{j=2}^N\prod_{b=1}^d z_{jb}^{a_b}=0,
$$
using conjugates for negative powers. Include collision diagonals if they are to be deleted. Compute one sign-invariant cylindrical algebraic decomposition for the entire list including the circle tests. Keep the cells on the circles. Join two cells if either meets the closure of the other. This is decidable by real quantifier elimination, using for instance a point in the first cell with points of the second in every positive radius. At each prefix take the induced graph on the cells satisfying the tests, deleting forbidden cells if applicable.

Each cell is path connected. At an incidence, semialgebraic curve selection connects the incident point to the approaching cell. Conversely a graph component is relatively closed in the retained union by finiteness and the incidence test, hence also relatively open. Thus graph components give exactly the answer, including on singular strata. Keep the old graph component of one cell from each new component. Report these maps at the cumulative vector-pair counts divided by $d(N-1)$. If finer topology is wanted, the standard compatible semialgebraic triangulation theorem applied to the compact torus and the finite family of closed zero sets realizes the entire closed filtration as subcomplexes. Forbidden diagonals can then be subtracted.

For identical particles identify components related by a permutation followed by reanchoring, which is again polynomial on circles. Testing intersection of the transformed cells with cells suffices. An orbit projects to a path connected set, since each member projects to the same set. Its preimage is clopen, proving separation even at nonfree orbits. Apply the orbit operation at both ends of each map. This prescription needs no generic rank or smoothness assumption.

### A split with exact shell and multiplicity

Let $N=4m$, $m\ge2$, and choose orthogonal reciprocal lengths $1,3m$ and, for $d>2$, all others greater than $4m$. Work below $K=4m$. Once $K\ge 2m$, the first-coordinate phases are a regular polygon. Indeed the first $2m$ elementary symmetric functions vanish by Newton, and their complements vanish by conjugation times the total product. Only the constant and leading terms of the root polynomial remain. Thus each cyclic label order is fixed. Extra coordinates give a free torus of dimension $(d-2)(N-1)$ per labelled order.

For $K\ge3m$ let $p=\lfloor\sqrt{K^2-9m^2}\rfloor$. Index polygon positions by $j$ modulo $N$ and write the transverse unit phases as $u_j$. The only additional conditions are vanishing DFT coefficients at $-p,\ldots,p$. For $p<2m$ this gives
$$
 u_j=\zeta^{(p+1)j}P(\zeta^j),\quad \zeta=e^{2\pi i/N},\qquad \deg P\le D=N-2p-2.
$$
Divide out constant phase. If $p\ge m$, then $2D<N$. Hence $|P|^2-1$ is identically zero on the circle by sampling. A polynomial of constant modulus is a monomial, since two distinct extreme nonzero coefficients give an uncancellable extreme autocorrelation. There are precisely $N-2p-1$ slopes. Rechoosing polygon origin only changes the constant phase. No permutation identifies different slopes, since the actual point set in the first two coordinates determines the ratio at consecutive positions. For each slope the extra-coordinate torus is connected and remains so on quotienting. Labelled counts acquire the factor $(N-1)!$.

The crucial preceding shell has $p=m-1$, $D=2m=N/2$. Now sampling implies exactly
$$
 |P(e^{it})|^2=1+a\sin(Dt),\qquad -1\le a\le1.
$$
Indeed all lower harmonics vanish, the constant is one, and only a pure imaginary extreme coefficient is allowed. This whole space modulo phase is connected. To see this, for $0<|a|<1$ multiply the displayed Laurent polynomial by $z^D$. Its roots are $D$ reciprocal-conjugate pairs, with $z^D$ on a common imaginary ray at reciprocal radii (solve $w^2+(2i/a)w-1=0$). Every spectral factor selects one root of each pair, by factoring $P(z)z^D\overline{P(1/\bar z)}$. Conversely every selection works after normalizing the modulus at $z=1$, by matching roots and constant multiplier. Continue each selection to $|a|=1$ with sign fixed. All choices coalesce there. Continue to zero and each inner root contributes a factor $z$, each outer root a constant, up to phase, as is clear by normalizing each linear factor at one. Thus every monomial degree from zero through $D$ is reached from either endpoint. At zero only monomials occur. This proves the path claim including the degenerate cases.

Consequently the first separation of those surviving slopes is **exactly** at $K=\sqrt{10}\,m$. Just before it all communicate within each order. At it the unlabelled count is $2m-1$, and
$$
 \chi_{\rm split}=\frac{\lfloor\sqrt{10}\,m\rfloor+2m+1}{d(4m-1)} .
$$
The numerator counts axial pairs plus the transverse row with second index one. Thereafter the count falls by two at each mixed-row increment until $p=2m-1$. At $K=\sqrt{13}\,m$ no mode survives, so the last feasible count of constraints uses $\lceil\sqrt{13}\,m\rceil-1$ axial pairs and $4m-1$ row pairs. This covers the entire high-cutoff tail including any intervening axial shells.

In one dimension the regular-polygon regime has a single unlabelled point, consistent with the earlier circle classification. Here the same axial rigidity still permits extensive splitting in the transverse coordinates. Changing the transverse reciprocal length moves the split (replace $3m$ by $h$ with $2m<h<\sqrt{12}\,m$ and require $2h>\sqrt{h^2+4m^2}$). Adding dormant coordinates changes the reported fraction again. The shell geometry therefore matters alongside dimension.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001326/)

- [Stealthy interaction setting](https://arxiv.org/abs/1503.06436)
- [Stacked-slider ground states](https://arxiv.org/abs/1508.04728)
- [Nearest stealthy configurations](https://arxiv.org/abs/2609.22365)

## Prior work on this problem

[The circle result in #10232](https://github.com/OpenRSI-Foundation/physics-commons/issues/10232) treats d=1. I handle arbitrary shell lists and give a higher-dimensional unlabelled split, including a path construction at the immediately preceding shell.
