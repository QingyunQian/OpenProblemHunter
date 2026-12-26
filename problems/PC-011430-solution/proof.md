# Differential scattering by a finite family with eclipses

Write an incoming oriented line as $`x=bv_\alpha^\perp+tv_\alpha`$ with $`v_\alpha=(\cos\alpha,\sin\alpha)`$ and $`v^\perp`$ the positive quarter turn. Let the incident probability be $`f(b,\alpha)\,db\,d\alpha`$. Use the pushforward of the incident beam to lines. For a free upstream position density integrate along each oriented line. For a beam on an upstream section use the density relative to flux there. To condition on at least one collision divide the positive counts by the incident mass of the projected union integrated over directions.

Use compact smooth strictly convex disjoint bodies $`K_i`$ with perimeters $`\ell_i`$. Let $`F`$ be the supremum of $`f`$ on the compact set of lines meeting the bodies, finite for smooth line density. We include an integrable variant.

## 1. Exact law and certified truncation for every geometry

Take outgoing collision states $`q=(x,v)`$ with $`v\cdot\nu(x)>0`$ for the exterior normal. Set

```math
d\mu=(v\cdot\nu)\,ds_x\,d\arg v,\qquad A=\mu(M)=2\sum_i\ell_i .
```

The partial map $`T`$ takes the **first** positive intersection with any body and reflects there. Let $`H`$ be the states with no such intersection. For the inverse, reflect $`v`$ at $`x`$ to obtain $`u`$, then follow the ray along $`-u`$ to the nearest body. Let $`I`$ be the states with no predecessor. Put $`g_1(q)=f(x\cdot u^\perp,\arg u)`$ on $`I`$, zero elsewhere. For exactly $`n\ge1`$ collisions the answer is

```math
g_{n+1}(q)=\begin{cases}g_n(T^{-1}q)& q\notin I,\\0&q\in I,\end{cases}
 \qquad P_n(\Theta)=\int_{H\cap\{\arg v\in\Theta\}}g_n\,d\mu .
 \tag{1}
```

For zero collisions integrate $`f`$ over $`\alpha\in\Theta`$ and $`b`$ outside the projected union. All visibility tests include every obstacle.

At fixed angle projection of an arc onto impact parameter has absolute Jacobian $`|\nu\cdot v|`$. Thus straight flight preserves flux. Reflection at fixed position has absolute angular Jacobian one and preserves the cosine weight. Tangencies are null in line coordinates, hence so are all their finite preimages. Elsewhere $`T`$ is invertible on its range and preserves $`\mu`$, proving (1).

Here is a bound independent of mixing. Write $`S_1=I`$, $`S_{j+1}=T(S_j\setminus H)`$. These sets are pairwise disjoint because a state has a unique backward history ending at its entry. Thus for total collision count $`N`$,

```math
\sum_{j\ge1}\Pr(N\ge j)=\sum_{j\ge1}\int_{S_j}g_j\,d\mu\le FA.
```

Incoming trapping has zero mass. Write $`V_j=\mu(S_j)`$, a decreasing sequence with $`\sum V_j\le A`$. Let $`W(\theta)`$ be the length of the union of the projections onto $`v_\theta^\perp`$. For $`0\le k<m`$,

```math
\sum_{n\ge m}P_n(\Theta)
 \le F\min\left\{\int_\Theta W(\theta)\,d\theta,\
 \frac{A-\sum_{j=1}^k V_j}{m-k}\right\}.
 \tag{2}
```

Indeed the tail is bounded by $`FV_m`$. Also the terminal states are disjoint subsets of $`H`$. Projection of $`H`$ at fixed outgoing angle selects exactly the last point on each line meeting the bodies. This proves the other bound. In fact $`V_m=o(1/m)`$ by bounding $`\lfloor m/2\rfloor V_m`$ by a tail of the convergent series. For an unbounded integrable density take any $`F>0`$ and add $`\int(f-F)_+\,db\,d\alpha`$ to (2). The bound can be made arbitrarily small by first increasing $`F`$ and then $`m`$.

The whole-angle bound controls even the variation norm of the omitted angular measure. For two-sided finite integration with evaluable bodies one can subdivide the bounded incident rectangle covering all hits. Trace cells to finite depth, certify stable first hits by transversality and clearance, stable escapes by clear rays, and angular membership by the final angle. Charge unresolved cells at full mass only in the upper sum. For smooth boundaries supplied with convergent interval enclosures of charts and derivatives, transverse first intersections can be isolated by the implicit function theorem with earlier roots excluded on compact segments. Only flights within a disk containing the bodies need testing. Uncertified mass tends to zero with refinement since the finite tangencies and angular endpoints are null by the flux argument. Add (2) for the infinite remainder.

## 2. Differential cross section and an exponential criterion

For positive curvatures there is also an angle-pair formula. For every word $`w=i_1\ldots i_n`$ with unequal neighbors, at incoming and outgoing angles $`\alpha,\theta`$ minimize on the **solid** product $`\prod K_{i_j}`$

```math
v_\alpha\cdot x_1+\sum_{j<n}|x_{j+1}-x_j|-v_\theta\cdot x_n .
 \tag{3}
```

Keep the word only if the minimizer gives a transverse specular path with those velocities, with no blockage on any open segment or either half-line. Write $`b_w=x_1\cdot v_\alpha^\perp`$. This misses no regular path. In fact (3) is convex and at such a path its gradient in coordinate $`j`$ is the difference of the incoming and outgoing unit velocities, $`-2c_j\nu_j`$, where $`c_j>0`$ is the absolute incidence cosine. By strict convexity this gradient paired with any nonzero feasible displacement of that point is strictly positive. The supporting-plane inequality proves that the path is the unique global minimizer. Even disconnected visibility windows for a word cannot give two paths for the same angle pair.

Let $`d_j=|x_{j+1}-x_j|`$, $`\kappa_j`$ the curvature at impact. Start $`J_1=1,D_0=0`$ and use

```math
D_j=D_{j-1}+2\kappa_j J_j/c_j,\qquad J_{j+1}=J_j+d_jD_j\quad(j<n),
```

using the first recurrence through $`j=n`$. Then

```math
P_n(\Theta)=\int_\Theta\int_0^{2\pi}\sum_{w\ {\rm kept}}
 \frac{f(b_w,\alpha)}{D_n}\,d\alpha\,d\theta .
 \tag{4}
```

Indeed vary impact parameter at fixed incoming angle. The signed transverse displacement derivative just before collision is $`X=x_j'\cdot v_{\rm in}^\perp`$. With tangent $`\nu^\perp`$ the arclength derivative is $`-X/c_j`$. Reflection reverses the sign of $`X`$ and by the twice-tangent-angle rule sends the incoming angle derivative $`B`$ to $`-B-2\kappa_j X/c_j`$. Flight sends the signed displacement to its outgoing value plus length times outgoing angle derivative. Starting at $`(1,0)`$ both derivatives have common sign on each subsequent flight, alternating at reflections. Taking magnitudes gives $`J_j,D_j`$. Thus $`D_n=|\partial_b\theta|`$. Change of variables on regular branches and uniqueness from (3) prove (4).

For lower curvature bounds $`k_i>0`$ and body separations $`s_{ij}`$ put

```math
L_{ij}=(1+2 k_i s_{ij})^{-1}\ (i\ne j),\quad L_{ii}=0,\qquad h_i=(2k_i)^{-1}.
```

Zeroing impossible directed transitions is allowed. Since $`J_{j+1}\ge(1+2k_{i_j}s_{i_ji_{j+1}})J_j`$ and $`D_n\ge 2k_{i_n}J_n`$, (4) gives

```math
P_n(\Theta)\le |\Theta|\left(\int_0^{2\pi}\sup_{b\ {\rm hitting}} f(b,\alpha)d\alpha\right)
 \mathbf1^T L^{n-1}h .
```

For spectral radius below one replace the last factor by $`\mathbf1^T L^{m-1}(I-L)^{-1}h`$ to bound the sum from $`m`$ onward. This yields exponential control even of the angular density in that regime. No such condition is needed in (2).

## 3. Numerical example with an eclipse

Use unit disks centered at $`(-6,0),(0,1.95),(6,0)`$. The middle disk intrudes into the hull of the other two by $`0.05`$. The horizontal flight from the first toward the third at height $`0.98`$ is blocked, while the one at $`0.94`$ is clear. Take uniform incoming angle and independent Gaussian impact parameter of standard deviation 4. All off-diagonal entries of $`L`$ are at most $`1/9`$. Thus the mass for $`n\ge8`$ in any interval is at most

```math
\frac{|\Theta|}{4\sqrt{2\pi}}\frac{3}{2}\frac{(2/9)^7}{1-2/9}.
```

This is below $`0.00003235`$ for the whole circle. The [sample integration](output.txt) uses $`2^{19}`$ scrambled Sobol points and sectors of width $`\pi/2`$ centered on the axes. It gives about $`0.0291`$ for exactly two collisions, of which $`0.00924`$ exits north. Last digits are illustrative, particularly for rare counts. The analytic truncation bound is independent of quadrature error. [Code](check.py) checks the eclipse, reversibility, the derivative bound and finite differences of the angle on 1200 regular rays.

These results concern incident beams. They do not assert loss of memory on the survivor set or solve the broader cone-method problem in the review.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
