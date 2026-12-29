# PC-5434 · BCC dominates a fixed FCC neighbourhood near its endpoint, with only a boxed comparison at χ=0.58

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5434) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11967#issuecomment-8173446938) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/e35f88592a6b8297e50385a1fe1c1414b6fb3b59/problems/statistical/PC-005434-stealth-crystal)

## Result and scope

Let $\Lambda$ be a Bravais crystal of density $\rho$ with reciprocal lattice $\Gamma$ (including $2\pi$), and $K<\min_{G\in\Gamma\setminus0}|G|$. Work in periodic supercells growing by integer dilations of a primitive cell, with $N$ sites. Use the step potential and subtract its common stealth ground energy. Define the restricted configurational partition function $Z_\Lambda$ by requiring one particle at each site $s$ with displacement $\|u_s\|_\infty\le bT^{1/4}$ for any fixed $b>0$. Include the usual $1/N!$, canceled by site assignments. Define
$$
D_\Lambda=\frac{1}{|\mathcal B|}\int_{\mathcal B}
\left(3-\#\{G\in\Gamma:|q+G|\le K\}\right)_+\,dq
$$
on a reciprocal fundamental cell $\mathcal B$. Then both upper and lower thermodynamic limits give
$$
\lim_{T\downarrow0}\limsup_{N\to\infty}
\frac{-T\log Z_\Lambda}{N T\log(1/T)}
=\frac32-\frac{D_\Lambda}{4},
\qquad\text{likewise for }\liminf . \tag{1}
$$
This uses the **full nonlinear** interaction. The neighborhood is chosen to keep quartic costs at the thermal scale for harmonically free modes. A positive fraction of such modes makes an unconstrained harmonic determinant singular.

The comparison below concerns these restricted crystal weights. It does not show that the unrestricted canonical law concentrates on these neighborhoods. Phases involving larger displacements, defects and non-Bravais order can affect equilibrium.

## Uniform control and exponential-volume bounds

Write $S$ for the finite translation group of sites modulo the supercell and $k$ for the supercell wavevectors with $0<|k|\le K$. Up to a fixed positive factor the energy is $\|A(u)\|_2^2$ with
$$
A_k=N^{-1/2}\sum_{s\in S} e^{ik\cdot s}(e^{ik\cdot u_s}-1).
$$
Let $J$ be the real linearization at zero. Group the $k=q+G$ by the characters $q$ of $S$. Each $q$ has a bounded number of aliases, independent of $N$. The transform normalized by $N^{-1/2}$ is unitary on sites. Expand the exponential in Cartesian monomials, applying this transform to each monomial in $u_s$. For degree $m$, the norm contribution is bounded by
$$
C\sqrt N\,(3K\|u\|_\infty)^m/m!,
$$
since each coefficient multiplier has magnitude at most $K^m$, and the bounded alias multiplicity costs a fixed factor. Thus $\|J\|\le C$ and $\|A-Ju\|\le C_b\sqrt{NT}$ on the neighborhood. If $E$ denotes the energy,
$$
c\|Ju\|^2-C_bNT\le E\le C\|Ju\|^2+C_bNT . \tag{2}
$$

At character $q$ the linear map is the matrix of rows $i(q+G)^\top$ for included wavevectors. Counting its complex singular values over all characters counts real singular values on displacement space, since opposite modes are paired by conjugation and self-opposite characters have real displacement coefficients. Equivalently complexify the real translation-invariant Gram matrix. Outside a null set of $q$ the rank is the smaller of three and the alias count. Indeed two different vectors are generically independent and three collinear reciprocal centers would span at least twice the minimum reciprocal distance, too much for a ball of radius $K$. For three noncollinear centers the exceptional plane through them has measure zero. The $q=0$ exception is negligible. Riemann sums now give $\dim\ker J/N\to D_\Lambda$. For arbitrarily small fixed $\zeta>0$ the number $m_\zeta$ of singular values at least $\zeta$ satisfies
$$
\lim_{\zeta\downarrow0}\liminf_N m_\zeta/N=3-D_\Lambda.
$$
For example choose continuity thresholds for the limiting singular-value distribution. The symbol is piecewise continuous off finitely many sphere boundaries in a bounded cell.

For the lower partition bound, use the orthogonal sum of central sections of coordinate cubes of radii $bT^{1/4}/2$ in $\ker J$ and $b\sqrt T/2$ in its orthogonal complement. This lies in the neighborhood and has energy at most $C_b NT$. A central section of a unit-radius cube in dimension $3N$ by any subspace has volume at least $e^{-CN}$. Indeed central sections are largest among parallel sections by Brunn–Minkowski, and the projection to the orthogonal complement lies in a radius $\sqrt{3N}$ ball of volume at most $e^{CN}$ in any dimension up to $3N$ by the ball volume formula. Apply Fubini. Hence, with $m=\mathrm{rank}\,J$,
$$
Z_\Lambda\ge e^{-C_bN}T^{m/2+(3N-m)/4}.
$$
For the upper bound use (2) and integrate a full Gaussian on the $m_\zeta$ stiff axes. The projection onto the others lies inside a ball of radius $b\sqrt{3N}T^{1/4}$. This gives
$$
Z_\Lambda\le e^{C_{b,\zeta}N}T^{m_\zeta/2+(3N-m_\zeta)/4}.
$$
Taking limits in the stated order and finally $\zeta\downarrow0$ gives (1).

## Reversal for boxes shrinking as $T^{1/4}$

The following enclosures at $\chi=0.58$ are outward rounded from the exact integers in the check.

| Direct lattice | Lower bound for $D_\Lambda$ | Upper bound |
|---|---:|---:|
| FCC | 0.19033 | 0.21563 |
| BCC | 0.13819 | 0.16343 |
| SC | 0.15250 | 0.17980 |

Thus FCC has a strictly lower coefficient in (1) than either of the other two, by at least $0.0026$ even against SC. This agrees in sign with the finite Wang–Landau comparison.

Here is the certificate. Use reciprocal units in which the FCC crystal has reciprocal centers at integer triples of common parity, BCC at integer triples of even sum, SC at all triples. The respective covolumes $v$ are $4,2,1$ and $K^3=9v\chi/(2\pi)$. Cubic reflections reduce integration to $[0,1]^3$ since in the first two cases $2\mathbb Z^3$ is a period lattice. For SC the unit cube is already a period. Only coordinates $-1,0,1,2$ need be considered for the first two crystals since $K<2$, and $0,1$ for SC since $K<1$. Split the last two coordinates into a $96\times96$ grid. For each center bound the squared transverse distance by the extrema at the cell corners (no integer lies in the interior of a grid interval). This encloses the possible first-coordinate intervals, using $3.1415926<\pi<3.1415927$ and integer square roots rounded out and in. A sweep integrates the deficiency with all outer intervals for a lower bound and all inner intervals for an upper bound. The stored denominator includes the transverse cell count. The script uses exact integer arithmetic for this computation.

For an analytic comparison near the FCC endpoint, halve the preceding FCC reciprocal coordinates. Write $R$ for the rescaled cutoff, so $\chi=4\pi R^3/9$. Put $e=3/4-R^2$ and take $0<e\le0.01$. In the central Voronoi cell of the body-centered reciprocal lattice use cubic symmetry to write $x\ge y\ge z\ge0$ for the coordinates of $q$. Then $x\le1/2$ and $x+y+z\le3/4$. The origin is within range because $|q|^2\le3x/4$. The two centers $(1/2,1/2,\pm1/2)$ are both within range if
$$
x+y-z-|q|^2\ge e.
$$
Failure implies $x/4< e$ and hence $x(1-12e)<e$ by $|q|^2\le3x^2$. The deficient region lies in a cube of half-side $e/(1-12e)$. With reciprocal cell volume $1/2$ and deficiency at most two,
$$
D_{\rm FCC}\le32(e/(1-12e))^3<0.000047.
$$
In the even-sum integer reciprocal coordinates of BCC the cutoff is $4^{1/3}R$. On the Euclidean ball of radius $0.038$ about zero only the origin contributes because $4^{1/3}\sqrt{3/4}+0.038<\sqrt2$. The reciprocal covolume is 2. Deficiency two there gives

$$
D_{\rm BCC}\ge 4\pi(0.038)^3/3>0.000229.
$$

Thus the comparison of boxes with side proportional to $T^{1/4}$ reverses on approaching this endpoint. Continuity of $D$ in the cutoff follows by dominated convergence off sphere boundaries, giving at least one crossing of the boxed coefficients. For side proportional to $T^\alpha$, $1/4\le\alpha\le1/2$, the identical two bounds with soft lengths replaced by $T^\alpha$ give coefficient $3/2-(1/2-\alpha)D$. The nonlinear error is still $O(\sqrt{NT})$. In particular all three tie at $1/2$.

## Opposite bound in a fixed neighbourhood

Write $Z^\delta$ for the same configurational integral in a **temperature-independent** site box $\|u\|_\infty\le\delta$, small enough for site assignments to be disjoint. Put $c_T^\delta=-\log Z^\delta/[N\log(1/T)]$. For each crystal and $\eta>0$, there is $\delta_0>0$ such that every fixed $0<\delta\le\delta_0$ satisfies

$$
(3-D)/2-\eta\le\liminf_{T\downarrow0}\liminf_N c_T^\delta
\le\limsup_{T\downarrow0}\limsup_N c_T^\delta\le3/2-D/4 .
$$

The right bound uses the enclosed shrinking box. For the left one, differentiating the monomial expansion above gives
$\sup_{\|u\|_\infty\le\delta}\|DA(u)-J\|_{2\to2}\le C\delta$
for $\delta\le1$, uniformly in $N$. Indeed one factor in a degree-$m$ monomial becomes a displacement variation $h_s$, giving input norm at most $\delta^{m-1}\|h\|_2$ for each of $m$ choices. The same alias bound sums the resulting exponential series from $m=2$.

Choose $\zeta>0$ so the stiff input subspace $E$ of singular values at least $\zeta$ has $\liminf_N\dim E/N\ge 3-D-2\eta$. Choose $\delta_0$ with $C\delta_0\le\zeta/2$. Fix the orthogonal coordinate $y\in E^\perp$. On each convex fibre of the site box map $x\in E$ to $P_{JE} A(x+y)$, projecting in the real output metric. The difference between this map and $Jx$ is $\zeta/2$-Lipschitz, by integrating the derivative bound on the segment in the fibre. The map is injective, with Jacobian determinant in absolute value at least $(\zeta/2)^{\dim E}$. Projecting away the rest of the energy and changing variables therefore bounds each fibre integral from above by $(C'\sqrt T/\zeta)^{\dim E}$. The $y$ projection has volume at most $e^{C''N}$ as in the Gaussian bound. This proves the lower coefficient bound. The choice of $\delta_0$ precedes both limits.

### Consequence near the FCC endpoint

Throughout $0<3/4-R^2\le0.01$, the fixed-box FCC lower coefficient bound exceeds the BCC upper bound by at least

$$
0.000229/4-0.000047/2-0.000010>0.000023
$$

using $\eta=10^{-5}$. At each such fixed cutoff the BCC site neighbourhood therefore has exponentially greater weight at sufficiently small $T$, even compared to the **entire** sufficiently small fixed FCC site neighbourhood. This conclusion allows different commensurate sequences for the two structures. It does not account for arbitrarily displaced configurations, dislocations, phase mixtures or other candidates. At $\chi=0.58$ the fixed-neighbourhood bounds overlap. There the sign and crossing refer only to the shrinking boxes.


## Scope of the conclusion

This compares local configurational integrals in commensurate cells with the thermodynamic limit first. No preference in unrestricted crystal free energies, equilibrium phase or transition point follows. The reversal at intermediate χ concerns shrinking boxes alone.

[Sources and reproduction](README.md)
