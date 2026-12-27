# PC-15708 · Restricted minimality admits branching and rotating quadrupoles, and can fail even at smooth steady limits

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Normalize sphere area to one. Write $G=(-\Delta)^{-1}$ on mean-zero fields and $E(f)=\langle f,Gf\rangle$ (twice kinetic energy). Angular momentum fixes the degree-one projection $L$. We use the question's $K$, intersecting the weak-* rearrangement closure with the energy and momentum constraints. A witness against minimality of $f$ must have **both** $\Delta\psi\in K$ and $\Pi_\psi f\in K$ with $\Pi_\psi f\ne f$. We give affirmative examples for both pattern questions, a whole class on which every limit is minimal, and a family of actual limits with such a witness.

## 1. A saturated class and a quantitative test

Let $Q$ denote the degree-two projection. On the fixed energy and momentum surface set
$$
 D(f)=\|f-L\|_2^2-6E(f-L)
 =\sum_{\ell\ge3}\left(1-\frac6{\ell(\ell+1)}\right)\|f_\ell\|_2^2 .
$$
Thus $0\le D(g)\le D(f_0)$ for every $g\in K$, by weak lower semicontinuity of squared norm. For every admissible projection $P$ of $g$ into $K$,
$$
 \|g-Pg\|_2^2=D(g)-D(Pg)\le D(g).
$$
In particular **every** member of $K$ of degrees one and two is minimal. When the initial datum is of these degrees all of $K$ is minimal, including all weak-* limits. Indeed transport preserves the histogram and the Euler invariants. Energy is weakly continuous by compactness of $G$. For these smooth examples one can also check the entire evolution directly.

Take $f_0=z+(3z^2-1)$, where $(x,y,z)$ are Cartesian coordinates. This is steady, since it and $\psi=-G f_0$ are zonal. The stream function is a quadratic with vertex $z=-1/2$. The two distinct latitudes $z=-1/2\pm d$, $0<d<1/2$, have the same stream function but different vorticities because $f_0=-6\psi-2z$. This is a branched minimal limit on an interval of values.

Take now $f_0=z+x^2-y^2$. Since $\psi=-f/6-z/3$, the Euler equation is rigid advection by the generator of rotation about the polar axis with angular speed of magnitude $1/3$. Thus the field is unsteady and periodic and every rotation on its orbit is a minimal late-time limit. It has four separated vortex cores in the precise sense of disjoint disks cut out by high positive and high negative vorticity thresholds. In longitude $s$ and height $z$, the profile is $z+(1-z^2)\cos 2s$, with two strict maxima $5/4$ at $z=1/2$ and two strict minima $-5/4$ at $z=-1/2$. The Hessians are definite and the pole values are $\pm1$. These are genuine time-dependent four-core examples with nonzero momentum.

## 2. A smooth steady field which is not minimal

For any integer $m\ge16$ put $N=m^2$, $p=(3z^2-1)/2$ and
$$
 f(z)=m^{-1}p(z)+\cos(N\pi z).
$$
Take **this same field as initial datum**. It is smooth, zonal, mean zero and even, so it is its own late-time limit and has zero momentum. We construct an admissible projection that changes it.

### Rearrangement room

A positive integral-preserving operator $T$ on bounded functions with $T1=1$ sends $f$ into its weak-* rearrangement closure. For completeness, partition the sphere into equal-area rectangles in $(s,z)$, with diameters tending to zero. The matrix of averages of $T1_{C_j}$ on cells $C_i$ is doubly stochastic. Split each target cell into strips of the specified area fractions and each source cell into matching pieces. Piecewise area-preserving affine maps between matched pieces realize the matrix in cell averages for cellwise constant input. Replacing $f$ by its cell averages costs $o(1)$ in $L^1$ before and after either operation, by positivity and continuity of $f$. Testing against cell averages of continuous functions and then using density gives weak-* convergence. This uses measurable area-preserving rearrangements. The same closure follows for smooth area-preserving diffeomorphisms by the usual approximation of rectangle permutations. Here is one construction. Subdivide and round the matrix to a rational doubly stochastic one (in a nonintegral matrix the fractional edges contain a cycle, and alternating perturbations to the first integral entry on either side decompose it into a convex combination of permutations by induction, whose weights can be approximated). Then permute equal subrectangles by adjacent transpositions. Inside a pair of adjacent rectangles a smooth Hamiltonian half-turn exchanges them outside arbitrarily small area. Indeed in centered rescaled coordinates use concentric level curves of $X^{2k}+Y^{2k}$ in the union rectangle. The enclosed area divided by two as Hamiltonian gives period two since its derivative with respect to the level is half the coarea integral giving the original period. The time-one map is central inversion by symmetry. Flatten the Hamiltonian near the center and outer edge and let $k$ grow, losing arbitrarily little area. All supports avoid the coordinate seams and poles. The sum of losses can be made arbitrarily small for a finite permutation.

In particular a mean-zero $g$ lies in this closure if $\|g\|_\infty\|f\|_\infty<\|f\|_2^2$, using the kernel
$1+g(X)f(Y)/\|f\|_2^2$. Streamline projections are also such operators, being conditional averages.

Consider a smooth even stream function $q$ sufficiently close to $p$ in $C^2$. Scale it by a positive factor so that $E(\Delta\psi)=E(f)$. This does not change its streamline projection. We check the strict kernel inequality for $q=p$ and hence for all nearby $q$. In fact
$$
 \sqrt{E(f)}\le \frac1{m\sqrt{30}}+\frac{\sqrt{1+\log(N\pi)}}{N\pi}.
$$
For the cosine part $w$, $(Gw)'=-\sin(N\pi z)/(N\pi(1-z^2))$. The energy integral on $0<z<1$ is bounded using $1-z^2\ge1-z$ and $|\sin(N\pi z)|\le\min(1,N\pi(1-z))$, splitting at $(N\pi)^{-1}$ from the pole. At $q=p$ the scaled Laplacian has sup norm $\sqrt{30E(f)}$. This is below $1/10$ for $m\ge16$ (the bound decreases and $\log(256\pi)<7$). Meanwhile $\|f\|_\infty\le17/16$ and $\|f\|_2\ge1/\sqrt2-1/(16\sqrt5)> 2/3$. Evenness under the antipodal map ensures zero momentum. Thus $\Delta\psi\in K$.

### Balancing the projection energy

Choose a bump $a(z)$ supported in $1/4<z<1/2$, extended evenly to the south, and set $q=p+\epsilon a(z)\cos 2s$. For these perturbations let $P=\Pi_q$. For any smooth zonal $h$ one has, uniformly,
$$
 (I-P)h=\epsilon\frac{a(z)h'(z)}{p'(z)}\cos 2s+O(\epsilon^2),
$$
with zero coefficient outside the perturbed bands. To see this, label a northern contour by its unperturbed height $u$ so $q=p(u)$. The graph is $z=u-\epsilon a(u)\cos 2s/p'(u)+O(\epsilon^2)$. Its conditional density in longitude is proportional to $|\partial z/\partial u|=1+O(\epsilon)$. The first-order oscillation of $h$ averages to zero and the constant term is unchanged by normalizing the density. The southern band is identical under reflection. Elsewhere the latitudes are unchanged. Taking small perturbations keeps the graphs regular and the formula is uniform for bumps in a fixed finite-dimensional bounded family.

Write $r=(I-P)f$ and $b=a\cos(2s)/p'$. Then
$$
 \lim_{\epsilon\to0}\frac{E(Pf)-E(f)}{\epsilon^2}
 = E(b f')-2\int b^2 f'(Gf)' .
$$
Indeed the change is $E(r)-2\langle (I-P)Gf,r\rangle$ by orthogonality. In the northern band $(Gf)'=z/(2m)-\sin(N\pi z)/(N\pi(1-z^2))>0$. In some subinterval $f'=3z/m-N\pi\sin(N\pi z)<0$, so a nonzero bump $a_+$ there yields strictly positive change. For negative change choose support very close to a simple zero of $f'$ on its positive side, so $0<f'< 12(Gf)'$. Such a crossing exists by the full sine oscillations in the band and nonzero cosine at the crossing. Since $bf'$ has azimuthal frequency two, $E(bf')\le\|bf'\|_2^2/6$, giving strict negative change for this bump $a_-$. Reflection preserves both sign tests.

Interpolate with $a=(1-t)a_++ta_-$ on disjoint supports for fixed sufficiently small positive $\epsilon$. The energy is continuous by the contour formula and the changes at the endpoints have opposite signs. Some $t$ therefore gives equality. The leading $L^2$ norm of $r/\epsilon$ is bounded away from zero uniformly along this interpolation by disjointness, so $Pf\ne f$. The contour projection preserves antipodal evenness, hence zero momentum, and belongs to the rearrangement closure as above. Both required memberships hold. This proves nonminimality for the entire family.

These examples resolve compatibility of both patterns with the restricted criterion and disprove universal minimality of actual limits. They do not classify every initial datum or show that generic mixing creates these patterns.
