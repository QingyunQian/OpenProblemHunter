# A chamber invisible to the conformal kernel but visible to the FK loop metric

The answer is negative for the two topologies in the posted statement: locally uniform convergence of the normalized Riemann maps, and matching loops as curves of the **ambient plane**. Even monotone inner and outer sequences in a fixed bounded box do not suffice. This does not refute continuity for small parallel offsets of a regular domain.

### Geometry

Root at zero and write $\Lambda_r(z)=z+(-r,r)^2$, omitting $z$ at zero. Take $D=\Lambda_1$, $D_h^-=\Lambda_{1-h}$ and, with $z=(4,0)$,
$$
 D_h^+=\Lambda_{1+h}\ \cup\ ((1,4)\times(-h,h))\ \cup\ \Lambda_1(z),
 \qquad 0<h<1/10 .
$$
These are bounded simply connected Jordan polygons, with $\overline D\subset D_h^+$ and $\overline {D_h^-}\subset D$. The outer domains decrease as $h$ decreases, and the inner domains increase. The rooted component of the interior of the decreasing intersection is $D$. In particular no point of the open neck at abscissa 2 lies in that interior. The same kernel holds on every subsequence, while compact subsets of $D$ are eventually in the inner domains. Carathéodory's kernel theorem gives exactly the normalized map convergence required, for both families. The missing component at the level of the kernel still has a fixed Euclidean size.

### A probability bound independent of the opening

Use for instance the regular triangular isoradial graph. The angle at the triangular face center is $2\pi/3$ and the displayed edge weight is one. The argument also applies directly on the square graph (weight two). Use ordinary inner mesh approximations of each fixed polygon, so no approximation artefact is needed.

Use the critical **buffered** box-crossing theorem for doubly periodic isoradial FK graphs, [Duminil-Copin, Li and Manolescu](https://arxiv.org/abs/1711.02338), for $q=4$, on the graph and its dual. The dual weight is $4/v$ when the primal weight is $v$, giving precisely the complementary-angle canonical weight. In a square annulus of fixed ratio, with a positive proportional buffer, an open circuit surrounding the inner square has probability at least a positive constant, uniformly in fine mesh and exterior wiring. Indeed one may take free boundary on the buffer by monotonicity, and glue four bounded-aspect-ratio rectangular crossings in overlapping strips around the square by positive association and planarity. In each corner the long crossings include a transverse pair in the overlap. The strips can be chosen strictly inside the annulus by leaving fixed margins. The same assertion holds for a dual-open circuit in its own buffer by duality and the free lower bound on that graph.

In the extra chamber impose a primal circuit around $\Lambda_{1/8}(z)$ inside $\Lambda_{1/4}(z)$ and a dual-open circuit around $\Lambda_{1/2}(z)$ inside $\Lambda_{3/4}(z)$. Choose disjoint slightly enlarged buffered annuli. Both remain in the chamber for every $h$. Conditioning on the bonds outside one buffer produces a boundary partition by the spatial Markov property. For the dual event one can work directly in the dual graph, conditioning outside its own buffer with the primal circuit already specified there. Hence the probability of the two events together is at least $p=c_1 c_2>0$, with constants independent of $h$ and sufficiently small mesh for each $h$. Applying positive association directly to the opposite-color events would be unjustified.

The primal cluster of the inner circuit cannot cross the dual one. Its exterior medial perimeter includes a closed loop enclosing the inner square up to mesh error. One way to see this is to thicken the connected primal vertices and open bonds by small discs and strips using the FK medial pairing at each bond. The outer boundary component surrounds the thickened circuit, and the dual circuit separates it from the exterior. Thus this is an interior loop even if the loop convention discards boundary-touching components. It has diameter greater than $1/5$ and lies inside $\Lambda_{4/5}(z)$ for all sufficiently fine meshes.

### Separation of laws

All inner-domain curves lie within a vanishing mesh enlargement of $\overline D$. A loop of the preceding size in $\Lambda_{4/5}(z)$ cannot be matched within a fixed small distance to any such curve, under any reparametrization. It also cannot be discarded below the small-loop tolerance. In a spherical metric the same conclusion holds by compactness and positive separation in the fixed box. Denote by $\eta_0>0$ a matching tolerance small enough for both assertions. Under **every** coupling the probability of a curve-family distance at least $\eta_0$ is at least $p$. Equivalently the outer event has probability at least $p$ and its small metric neighbourhood has inner probability zero. Consequently
$$
 \liminf_{h\downarrow0}\liminf_{\delta\downarrow0}
 d_{\rm Prok}(\mathcal L^+_{h,\delta},\mathcal L^-_{h,\delta})
 \ \ge\ \min(p,\eta_0)>0
$$
for the corresponding Prokhorov distance (one can decrease $\eta_0$ to avoid any convention at equality). This needs no identification of subsequential scaling limits.

More generally the same obstruction applies to any subsequence with a fixed-radius ball in the outer approximation separated a fixed distance from the inner one. For bounded nested approximations it is necessary to rule out all such chambers. The proof does not claim that ruling them out is sufficient. It concerns the Carathéodory formulation of PC-7362; the broader motivation in [the full-plane paper](https://arxiv.org/abs/2611.00425) can call for a more restricted family. Uniformly close Jordan parametrizations, or comparing curves **after** mapping each domain to a disk, are different hypotheses or observables.
