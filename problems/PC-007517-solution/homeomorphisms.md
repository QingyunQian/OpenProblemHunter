# An obstruction even with homeomorphisms as factors

Use the group $`\mathcal G`$ of **orientation-preserving** homeomorphisms of the plane preserving Lebesgue area. All supports and all growth rates at infinity are allowed. The following results strengthen the [smooth answer](proof.md).

**Theorem.** There is a split surjective homomorphism of abstract groups

```math
\mathcal G\longrightarrow
 \mathcal C=C([0,\infty),\mathbb R)/C_b([0,\infty),\mathbb R),
\tag{A}
```

where the denominator consists of the bounded continuous functions. It kills compactly supported elements. A splitting can be chosen in the smooth radial twists. On the bi-Lipschitz subgroup its image consists exactly of the classes with a Lipschitz representative, and the homomorphism there records the lifted angular displacement at log area, up to bounded error.

In particular, with $`r=\pi|z|^2`$, choose an angular shift in turns equal to $`c\log r`$ for large $`r`$, smoothly cut off to zero for $`r\le1`$. For every $`c\ne0`$ this smooth map is outside the commutator subgroup even of $`\mathcal G`$. It and its inverse can both have Lipschitz constant less than $`1+\epsilon`$ for any prescribed $`\epsilon>0`$, by choosing $`|c|`$ sufficiently small. Orientation preservation matters. Conjugating a radial twist by a reflection inverts it.

## 1. Varying the area level

First let $`f`$ be smooth and area preserving, equal to the identity near the origin. Work on the cylinder with area coordinates $`q\in\mathbb R/\mathbb Z`$, $`r\in\mathbb R`$, extending $`f`$ by the identity on $`r\le0`$. Write $`b_f(q,r)`$ for the real lift of the change in $`q`$, zero on the lower tail. Use $`Q_t(f)`$ of the main proof with the integer level replaced by any $`t>0`$, thus $`p=r-t`$. Set $`Q_0(f)=0`$. By the [sharp one-sided estimate](sharp.md) and the same proof as for integer levels,

```math
Q_t(f)+Q_t(g)-t\le Q_t(fg)\le Q_t(f)+Q_t(g).
\tag{B}
```

We need the additional estimate, for $`0\le u\le v`$,

```math
-\int_u^v\max_q b_f(q,t)\,dt\ \le Q_v(f)-Q_u(f)
 \ \le -\int_u^v\min_q b_f(q,t)\,dt .
\tag{C}
```

The derivative of the marking is important here. The image circles alone do not determine (C).

Fix a compact range $`0\le t\le T`$. As in the main proof realize $`f`$ on a neighborhood of the band $`[0,T]`$ by a compactly supported Hamiltonian isotopy, using the translated cylinder map initially translated far up and cutting off its normalized velocity Hamiltonian. It is the identity throughout on $`r\le0`$. Thus the marked action and the lifted angular changes on this band agree with the prescribed ones by continuation from below.

Here are details giving a single smooth generating family for the comparison. Divide this isotopy into $`N`$ steps sufficiently close to the identity in $`C^1`$. For each step use its new angle $`q_i`$ and old momentum $`r_{i-1}`$ as coordinates. A smooth periodic function $`S_i(q_i,r_{i-1})`$ then satisfies

```math
q_{i-1}=q_i+\partial_r S_i,\qquad r_i=r_{i-1}+\partial_q S_i ,
```

with lifts following the isotopy. Indeed $`(r_i-r_{i-1})dq_i+(q_{i-1}-q_i)dr_{i-1}`$ is closed by area preservation, and its period is zero by the lower tail. Normalize $`S_i=0`$ there. Its derivatives are compactly supported in momentum and it is bounded. The action for the primitive $`(r-t)dq`$ on this step is

```math
S_i+(r_{i-1}-t)(q_i-q_{i-1}),
```

as is seen by taking its differential and checking the lower normalization.

Start at $`r_0=t`$ and take the sum of these expressions as a function of $`q_N`$ and the $`2(N-1)`$ real fiber variables $`q_i-q_N,r_i-t`$ for $`1\le i<N`$. Use common lifted angles in the differences. The initial $`q_0`$ does not enter because its coefficient is zero. The fiber critical equations give the stated matching equations by differentiation, with $`q_0,r_N`$ recovered from the two endpoint formulas. These are regular generating equations: the full matching system is solved successively from $`q_0`$ by the small-step twist-coordinate invertibility $`\partial q_{i-1}/\partial q_i\ne0`$ at fixed $`r_{i-1}`$, and eliminating the two endpoint variables preserves regularity. The remaining base derivative on the fiber critical locus is $`r_N-t`$. The sum there gives exactly the marked primitive by telescoping the differentials. Its quadratic part

```math
\sum_{i=2}^N (r_{i-1}-t)(q_i-q_{i-1})
```

is fixed and nondegenerate in the fiber coordinates. The rest and its first derivatives are bounded uniformly. As in Section 1 of the main proof, cut off the rest outside a large fiber ball, without changing any fiber critical points or the induced marking.

At each fiber critical point the partial derivative in $`t`$, holding these fiber coordinates fixed, is

```math
\sum_i\partial_r S_i=\sum_i(q_{i-1}-q_i)=-b_f(q_0,t).
```

In particular this holds at every full critical point. Apply the sublevel comparison of the main proof to this family and its reversed path, using the maximum and minimum of the right hand side on short time intervals. Passing to Riemann sums proves (C) also at nongeneric levels. This uses the marked top selector against the zero section from the main proof.

## 2. Extension across the loss of smoothness

We give the approximation details for the annuli in use. A plane area homeomorphism $`f`$ preserving orientation can be matched on any given closed round disk by one of compact support. Take a larger round disk containing both the given disk and its image in its interior. Join the prescribed boundary maps of the intervening annulus by a homeomorphism onto the target annulus, using planar Schönflies and interpolation of the boundary parametrizations. The two annuli have equal area, and the image of the inner circle has area zero by area preservation. Correct the transported area on the target annulus by the boundary-fixing [von Neumann–Oxtoby–Ulam theorem](https://arxiv.org/pdf/2302.01481#page=8), Theorem 2.1. The normalized measures are nonatomic, positive on open sets and zero on the boundary. This proves the matching assertion.

For a compact annulus in polar area coordinates, any area homeomorphism equal to the identity near the boundary can be approximated uniformly by smooth area diffeomorphisms equal to the identity near the boundary. We include a proof to keep track of the support.

First use ordinary smooth approximation fixed near the boundary, by [Hatcher, Theorem B and the refinements immediately following](https://ems.press/content/serial-article-files/52184#page=2). The resulting pushforwards of area have positive smooth densities, one near the boundary, and converge weakly to area. Fix a fine rectangular grid in $`(q,r)`$. Correct the total mass of each rectangle first. Choose a spanning tree of the adjacency graph and small disjoint coordinate disks across the interior edges of the tree, one per edge and meeting just its two rectangles. The needed signed transfers along the tree tend to zero by weak convergence, since all grid edges are area null. For example solve successively at leaves. Each transfer is realized by a smooth diffeomorphism supported in its disk. Indeed straighten the edge and flow in its normal direction with a nonnegative compactly supported smooth speed positive across a smaller rectangle. For a fixed small positive time a fixed open set crosses the edge and no mass crosses backwards. Its mass is bounded below for all sufficiently late approximants by weak convergence. The negative flow does the opposite. Intermediate times give the required signed transfer by continuity. Disjointness means the total displacement is bounded by the largest disk diameter.

Write the resulting density as $`1+F`$. It has the correct integral in each cell. There is a smooth vector field $`W`$ with divergence $`F`$, tangent to the grid and zero near the annulus boundary. With radial rows $`[a_j,a_{j+1}]`$ choose smooth unit-integral functions $`\rho_j`$ supported in their interiors. In a lift starting at an angular grid line $`q_0`$ set

```math
\begin{aligned}
 I_j(q)&=\int_{a_j}^{a_{j+1}} F(q,r)\,dr,\\
 W^q(q,r)&=\sum_j \rho_j(r)\int_{q_0}^q I_j(s)\,ds,\\
 W^r(q,r)&=\int_{a_0}^r \left(F(q,u)-\sum_j\rho_j(u)I_j(q)\right)du .
 \end{aligned}
```

Each $`I_j`$ integrates to zero on every angular grid interval. This verifies periodicity and all the stated properties. Flow $`W/(1+(1-s)F)`$ for $`0\le s\le1`$. The continuity equation transports $`1+F`$ to one, keeping every cell invariant. The displacement of the last correction is at most the cell diameter. Taking finer grids proves uniform approximation. Uniform convergence on a compact annulus to a homeomorphism also gives uniform convergence of inverses.

Let $`\mathcal H`$ now denote the subgroup of $`\mathcal G`$ fixing some neighborhood of the origin pointwise. For a member fixing a specified round disk, first use compact matching on larger and larger disks and then annular approximation, always retaining a common smaller fixed disk. This produces smooth members converging with inverses on compacta. For inverse convergence at the matching step, note that the increasing image disks exhaust the plane.

For smooth approximants $`f_i,f_j`$, subadditivity (B) bounds $`Q_t(f_i)-Q_t(f_j)`$ from above by $`Q_t(f_j^{-1}f_i)`$ and the opposite difference by $`Q_t(f_i^{-1}f_j)`$. The latter two maps tend to the identity with a common fixed disk. Their normalized angular changes tend uniformly to zero on every bounded radial interval, by continuity of the small branch of the angle difference on a compact annulus and normalization on the disk. By (C) the functions $`Q_t(f_i)`$ converge uniformly on bounded intervals, independently of approximations (use a common smaller disk). Denote the resulting function again by $`Q_t(f)`$. Both (B) and (C) pass to the limit, using compact convergence of compositions and of the normalized lifts.

## 3. A split quotient at infinity

For $`f\in\mathcal H`$ define

```math
\Psi(f)(u)=-e^{-u}Q_{e^u}(f),\quad u\ge0,
```

taken modulo bounded functions. Formula (B) gives additivity. If $`f`$ has compact support its lifted angular displacement is eventually a fixed integer and is bounded globally. Thus (C) gives $`\Psi(f)=0`$. Compact matching near the origin gives $`\mathcal G=\mathcal G_c\mathcal H`$ with $`\mathcal G_c`$ the normal subgroup of compactly supported maps. As in the main proof, this defines the homomorphism on $`\mathcal G`$ by quotienting out $`\mathcal G_c`$.

On the smooth radial twists $`q\mapsto q+\theta(r)`$ equal to the identity with $`\theta=0`$ near zero the formula is

```math
\Psi(f)(u)=e^{-u}\int_0^{e^u}\theta(r)\,dr \pmod {C_b}.
\tag{D}
```

Given a continuous function of $`u`$, approximate within one by a smooth function $`H`$ (use a locally finite smooth partition on intervals of oscillation less than one). For large $`r`$ set

```math
\theta(r)=\frac{d}{dr}\big(rH(\log r)\big)=H(\log r)+H'(\log r),
```

cutting off near zero. Then (D) represents the desired class. The map from the real vector space of smooth profiles vanishing near zero to $`\mathcal C`$ is linear and onto, and a real linear right inverse exists by choosing preimages on a vector space basis. Profiles add under composition of twists. This proves the splitting. In particular the corresponding summand of the abelianization has real dimension continuum, using the independent classes of $`e^{cu}`$ for $`c>0`$ and the cardinality of continuous functions.

## 4. What the quotient detects at bounded distortion

Suppose $`f\in\mathcal G`$ is bi-Lipschitz in the Euclidean metric. For all sufficiently large $`u`$ let $`B_f(q,u)`$ be any lift of its angular displacement at $`r=e^u`$. Such a lift exists there since large positively oriented image circles wind once around zero. It is unique up to a **single** integer. On this end $`B_f`$ is Lipschitz in $`(q,u)`$ with $`q`$ in turns. Indeed $`|f(z)|`$ is comparable to $`|z|`$ for large $`|z|`$. Along angular or log-area paths the speed of $`z`$ is bounded by a constant times $`|z|`$ times the parameter speed. The angular speed of the image is bounded using the Lipschitz constant and division by $`2\pi|f(z)|`$. Integrate along such paths, using absolute continuity, and subtract the initial angular change. In particular the oscillation in $`q`$ is bounded uniformly.

Take a representative in $`\mathcal H`$ agreeing with $`f`$ outside a compact set. It need not be bi-Lipschitz inside that set. Its normalized lift on the end agrees with $`B_f`$ up to a constant integer. Thus (C) gives, for any fixed $`q_*`$,

```math
\Psi(f)(u)= B_f(q_*,u)\pmod {C_b},
\tag{E}
```

where we extend the right side constantly below its lower cutoff. Indeed the contribution of a bounded area interval to the average is bounded, and on the remaining interval $`t\le e^u`$ the discrepancy in the integrand is at most $`C(1+u-\log t)`$. Its integral divided by $`e^u`$ is bounded. Replacing the lower cutoff in the integral of the constant $`B_f(q_*,u)`$ costs $`O((1+u)e^{-u})`$.

Conversely every Lipschitz function of $`u`$ can be extended constantly to the left and convolved with a fixed smooth compactly supported probability density. This changes it by a bounded amount and gives a smooth function $`H`$ of bounded derivative. Now use the angular profile $`\theta(r)=H(\log r)`$ for large $`r`$, cut off near zero. In orthonormal polar frames the differential is a shear with off-diagonal entry $`4\pi r\theta'(r)`$, so both map and inverse are globally Lipschitz. Equation (E) proves the exact image assertion. In particular the same linear splitting argument on this subspace works with smooth bi-Lipschitz twists.

Taking $`H(u)=cu`$ proves the example at the beginning. With fixed smooth cutoff the shear entry is bounded by a constant times $`|c|`$, giving the stated simultaneous Lipschitz control. More generally, for any $`0<\alpha\le1`$ one can use $`u^\alpha`$ on $`u\ge1`$. Their classes are linearly independent modulo bounded functions by comparing the largest power in any finite combination. Thus even the bi-Lipschitz part has a continuum-dimensional family detected in the abelianization of the full orientation-preserving area homeomorphism group.

Finally for $`f\in\mathcal H`$ the representative $`(-e^{-u}Q_{e^u})`$ is continuous as a function of $`u`$ and varies continuously in the compact-open topology on each subgroup fixing a **specified** disk, as proved in Section 2. No Hausdorff topology on the quotient by bounded functions is needed.

## Homeomorphism extension

* Translating a momentum level requires translating the primitive too. In the broken generating family the base variables are lifted relative angles, and the fiber momenta are offsets from the moving level. At a fiber critical point only the derivatives of the small-step functions with respect to old momentum remain. The sum is initial minus final lifted angle.
* A common lower disk is fixed in each approximation argument. Compact convergence of homeomorphisms and inverses then controls the real angular displacement near the identity, including the integer choice. No bound on twisting arbitrarily close to an unconstrained origin is assumed.
* The annulus correction preserves exactly the masses of the rectangular cells after the tree transfers. The vector field has vanishing normal component on all grid edges. Its flow transports the corrected density to area and has small displacement even if the smooth approximating densities have no uniform derivative bounds.
* The restriction to orientation-preserving maps is essential. A reflection conjugates a twist to its inverse, so in a group also admitting that reflection one could express a twist as a commutator using its half-angle profile.
* The angle is measured in turns and the area coordinate is proportional to squared Euclidean radius. Differentiation in orthonormal polar frames gives the factor $`4\pi`$ in the shear. For a bounded derivative with respect to log area this yields uniform bounds on the forward and inverse maps irrespective of angle size.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
