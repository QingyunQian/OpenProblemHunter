# PC-9139 | A unit-window fractal Weyl bound with cusps and funnels

Let $X$ be as in the question. For every fixed $`\gamma,\eta>0`$ we prove

$$
 \#\{\lambda:\ |\Re\lambda-T|\le1,\ \Im\lambda\ge-\gamma\}
 \ll_{X,\gamma,\eta} T^{\delta+\eta}
$$

with multiplicity. Use $s=1/2-i\lambda$. We prove a local determinant bound, so the window does not cost an extra power of $T$.

This develops the thickening method of [Naud, Pohl and Soares](https://arxiv.org/abs/1810.04489). For context see [Pohl's Oberwolfach report](https://user.math.uni-bremen.de/apohl/files/Pohl_extended_abstract_OW2319.pdf) and [Pohl and Wabnitz on cuspidal acceleration](https://arxiv.org/abs/2209.05927). We give the coding and determinant argument here for torsion-free surfaces with a funnel. The two geometric inputs for the counting step are the [Stratmann–Urbański box dimension theorem](https://www.urbanskimath.com/wp-content/uploads/2014/01/35_Urbanski.pdf) and the [Borthwick–Judge–Perry divisor theorem](https://arxiv.org/abs/math/0310364).

## 1. Paired sides with only simple cusp contacts

We describe why the particular choice of generators is available. The finite-type convex core has geodesic boundary (at least one component) and finitely many punctures. It admits disjoint proper cuts to a disk, each cut either joining geodesic boundary to geodesic boundary, or going from one puncture to geodesic boundary, with exactly one end at each puncture.

Indeed fill the punctures temporarily. On a compact orientable genus $g$ surface with $b\ge1$ boundary circles, take the $2g+b-1$ co-cores of a disk-with-bands presentation, avoiding the marked points. The cut disk still has open arcs of original boundary. Join the marked points by disjoint slits to distinct points of these arcs (move the interior marks by a disk homeomorphism first). Undoing the filling gives the required cuts. The boundary-to-boundary cuts are essential and nonparallel already after filling.

Straighten with free boundary endpoints and extend perpendicularly through the funnels. To see disjointness, in the universal cover a boundary-to-boundary lift uses the common perpendicular of its two distinct boundary geodesics, and a cusp lift uses the perpendicular ending at the specified parabolic point. These representatives minimize in their proper classes. They have no bigon or boundary half-bigon by negative curvature, so disjoint classes remain disjoint (one may double across geodesic boundary). Normal rays in a funnel at different basepoints are disjoint with different ideal endpoints, by the normal coordinates of a hyperbolic half-plane. Thus the completed cuts are disjoint full geodesics. The cut surface is simply connected, including the cut funnel strips. Its lift gives a fundamental region bounded by complete geodesic sides. At a cusp a horocycle is cut once, so the two sides there are paired by a primitive parabolic fixing their common endpoint. All other ideal endpoints are distinct. The side pairings freely generate, as also follows by gluing the cuts of the disk back (the dual graph upstairs is a tree).

Label oriented pairings by $j,\bar j$ with $`g_{\bar j}=g_j^{-1}`$. Let $`I_j`$ be the closed ideal interval on the exterior side of side $j$, so $`g_j`$ sends the complement of $`I_{\bar j}`$ into $`I_j`$. The intervals are disjoint except for contact of a parabolic pair at its fixed point. Indeed the bounding geodesics of the lifted region are disjoint and their exterior half-planes are disjoint. Choose infinity in an open gap between the intervals, available in a funnel. All intervals are now bounded in the real chart. For disjoint paired sides the pairing is hyperbolic, by the strict inclusion of its own interval. Put $`K_i=I_i\cap\Lambda`$.

## 2. A contracting coding on varying domains

From state $i$ allow the following maps into state $j$.

* For hyperbolic $j$, use $`g_j`$ whenever $i\ne\bar j$, including $i=j$.
* For parabolic $j$, use all $`g_j^n`$, $n\ge1$, when $i\notin\{j,\bar j\}$.

Each map sends $`K_i`$ into $`K_j`$. For finite powers it sends $`I_i`$ strictly inside $`I_j`$. For a parabolic family the images accumulate at the endpoint $`\xi_j`$ of $`I_j`$ uniformly on a fixed complex neighborhood of $`I_i`$. Indeed the powers have the form

$$
 g_j^n(z)=\xi_j+\frac{z-\xi_j}{1+n c_j(z-\xi_j)}
$$

with real $`c_j\ne0`$, and $`I_i`$ stays away from $`\xi_j`$ and all poles.

There exist slightly enlarged round disks $`D_i`$ about the real intervals (initially disks with diameter $`I_i`$) for which all allowed branches send $`\overline D_i`$ into a common compact subset of the corresponding $`D_j`$. To check this, real Möbius maps take the initial disks to disks on their image diameters, since the poles are outside. For parabolic maps the distance from the input diameter to all poles is bounded below uniformly, and the derivatives are $`O(n^{-2})`$ on a fixed enlargement. Enlarge every radius by the same small $`\epsilon>0`$. For all sufficiently large $n$ the extra image displacement is below $\epsilon/2$ and the target radius has grown by $\epsilon$. The finitely many other inclusions were strict to begin with. Disks in different states are treated as separate copies.

Consequently in their respective Poincaré metrics all branches contract by a common factor $`q<1`$, by Schwarz–Pick applied through smaller concentric target disks. Write $`\Omega_i(h)`$ for the open hyperbolic $`h`$-neighborhood of $`K_i`$ in $`D_i`$. Choose $`r_0>1`$ with $`q r_0<1`$. Every branch maps $`\Omega_i(r_0h)`$ into $`\Omega_j(qr_0h)`$. On the compact neighborhoods in use the metrics are comparable with Euclidean distance. There is thus clearance $\gg h$ in the input domain for all evaluations, and in the enlarged domain around every point of the smaller output tube.

## 3. Determinant identity

Use $`\mathcal H_h=\bigoplus_i A^2(\Omega_i(h))`$ with plane area. Define

$$
 (L_s f)_i(z)=\sum_{i\to j,\ \phi} \phi'(z)^s f_j(\phi z),
$$

with the analytic logarithm real on the real interval. For $`\Re s>1/2`$ this converges absolutely in trace norm for each small fixed $h$. Indeed every branch extends into the larger output tube and is bounded into its Bergman space by the mean-value estimate, with a summable $`O_{h,s}(n^{-2\Re s})`$ for the parabolic family. Restriction across the clearance is trace class by two Hilbert–Schmidt restrictions, each bounded by integrating the squared norm of evaluation.

We check $`\det(1-L_s)=Z_X(s)`$. In the trace of a power only cyclic paths occur. The trace of a cyclic weighted composition is

$$
 \frac{\phi'(z_*)^s}{1-\phi'(z_*)}
 =\frac{e^{-s\ell}}{1-e^{-\ell}},
$$

where $`z_*`$ is its attracting fixed point and $\ell$ the translation length. In fact the composition contracts the state disk, preserves $`K_i`$ in the forward sense and sends the closed tube strictly into the open tube. The fixed point is in $`K_i`$ by iteration. There are finitely many tube components since each contains a ball of comparable radius about a point of $`K_i`$. Only the component containing $`z_*`$ can map into itself, by contraction and strict inclusion. On this component use the decreasing closed spaces of functions vanishing to order $k$ at $`z_*`$. Successive one-dimensional quotients have diagonal entries $`\phi'(z_*)^{s+k}`$, and the intersection is zero. Taking the trace in the adapted orthonormal basis gives the formula.

Cyclically reduced words in the free side generators, with maximal parabolic runs combined cyclically, correspond exactly up to rotation to these paths, except for pure parabolic powers which have no hyperbolic length. Hyperbolic single letters and all their repeats are retained. The group composition reads the paths in reverse written order, a bijective convention. A primitive cyclic path of $m$ steps has $m$ rooted choices even in its $`k`$th repeat. Thus the log determinant gives precisely the primitive-class expansion of the Selberg product with coefficients $1/k$. More formally one can insert a variable $u$ in $`\det(1-uL_s)`$, compare the trace expansion near zero, then set $u=1$ for real $s$ sufficiently large using absolute convergence of the length product. Analytic continuation gives the identity. This argument counts primitive conjugacy classes in the usual oriented group convention.

## 4. Polynomial estimates in an arbitrary fixed strip

Take $h=T^{-1}$, $`|\Im s+T|\le C_0`$ and $`-B\le\Re s\le C_0`$ for fixed $`B,C_0>0`$. We claim a holomorphic continuation on this rectangle, bounded by $T^{C}$ from $`\mathcal H_h`$ to bounded holomorphic functions on the enlarged tubes. Constants can depend on the rectangle and surface.

For all branches the arguments of the derivative, lifted from the positive real derivative, are $`O(h)`$ on the tubes. This follows from the uniform bound on the logarithmic derivative of $\phi'$ there by the explicit formula above. Hyperbolic letters and parabolic powers up to $M=\lceil T^2\rceil$ therefore cost only polynomial size, including the $`O(h^{-1})`$ evaluation norm.

For each remaining parabolic family write $u=1/n$, $`\phi z=\xi_j+u A(z,u)`$ and $`\phi'(z)=u^2 B_1(z,u)`$. Here $`A,B_1`$ are bounded holomorphic near the input interval and $u=0$, $`B_1`$ bounded away from zero with positive real values for real arguments near the interval. Expand

$$
 B_1(z,u)^s f_j(\xi_j+u A(z,u))=\sum_{k=0}^{K-1} c_k(z)u^k+\mathcal R_K .
$$

For $`|u|\le c h`$ with $c$ sufficiently small the function is bounded by $`C T^C\|f\|`$ by interior evaluation, since $`\xi_j\in K_j`$ and the argument of $`B_1`$ is $`O(h)`$. Cauchy's estimates give polynomial bounds for each fixed coefficient and a remainder bounded by $`C_K T^C (n h)^{-K}\|f\|`$ at $u=1/n$, $`n>M`$. Choose $`K>2B+2`$. Summing the remainder times $n^{-2s}$ converges locally uniformly at polynomial cost. The coefficient sums are $`c_k(z)\zeta(2s+k,M+1)`$. Their poles are real and their growth here is polynomial by Euler–Maclaurin with a fixed number of derivatives larger than $2B+3$ (the integrated remainder is bounded by a polynomial in $`|s|`$ times a convergent integral of a power). This proves the claim and the continued trace-class identity by restriction. The same construction in overlapping strips gives the meromorphic continuation from the original half-plane.

## 5. Approximation and counting

Fix $`0<\varepsilon<\eta`$. The upper box dimension of $\Lambda$ is $\delta$ by the geometrically finite box dimension theorem. Hence each smaller tube can be covered by $`O_\varepsilon(T^{\delta+\varepsilon})`$ Euclidean disks of radius $c h$ centered there whose quadruples lie in the larger tube. This follows by covering $`K_i`$ at scale $h$ and subdividing by a fixed factor. Impose vanishing of the first $k$ Taylor coefficients of the output of $`L_s`$ at all centers. These are at most $C k T^{\delta+\varepsilon}$ linear constraints on the input. On their kernel the smaller-domain operator norm is $\le C T^C 2^{-k}$ by Cauchy estimates and bounded total area. The min-max characterization of singular values and $`\log|\det(1-L_s)|\le\sum_j\log(1+s_j(L_s))`$ give

$$
 \log|Z_X(s)|\le C_\varepsilon T^{\delta+\varepsilon}\log^2 T.
$$

Indeed use the polynomial bound up to $k=C'\log T$ blocks of singular values and the geometric tail beyond.

Center Jensen disks at $2-iT$. Here the convergent Euler product bounds $`|\log |Z_X||`$ uniformly. A fixed inner radius captures the desired rectangle $1/2-\gamma\le\Re s\le1$, $`|\Im s+T|\le1`$ and a larger fixed radius still lies in a strip of the kind just treated. The Euler product excludes additional zeros to the right. The divisor theorem identifies these high zeros with resonances including multiplicities, since exceptional topological factors are on the real axis. Jensen's formula and absorption of $\log^2 T$ into $T^{\eta-\varepsilon}$ complete the proof.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [redacted original session record](trace/session_trajectory_redacted.jsonl) and [research summary](trace/log.md).
