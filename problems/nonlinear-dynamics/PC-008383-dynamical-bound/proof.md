# No positive-area fixed set for any finite composition of analytic outer billiards with positive curvature

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Result for PC-8383.** Suppose the compact strictly convex tables have real-analytic boundaries of everywhere positive curvature. Allow arbitrary repetitions and placements, and use the same supporting side for each step. Then the set of fixed starting points has planar measure zero for every finite word of maps. In fact, on every connected component of the admissible domain there is an open subset of nonfixed points.

The proof treats bounded components as well as the component near infinity. This is a partial answer for the smooth category of the question. The continuation argument at the end uses real analyticity.

## Boundary expansion

Reflect the whole configuration if necessary to make the chosen side the left. A table with counterclockwise arclength parametrization $r(s)$ has unit tangent $\tau$, inward normal $n$, and curvature $\kappa>0$. Incident and outgoing exterior points are
$$
X=r(s)-t\tau(s),\qquad Y=r(s)+t\tau(s),\qquad t>0.
$$
The ordered Jacobian determinants with respect to $(s,t)$ are both $-t\kappa$. Thus the outer map is a real-analytic, area-preserving local diffeomorphism throughout the exterior. It extends continuously to the boundary as the identity. Indeed as exterior points approach a boundary point the contact must approach that point by strict convexity.

Write $d$ for the positive exterior distance to the boundary near it. Taylor expansion about $s$ gives
$$
d(X)=\tfrac12\kappa(s)t^2+O(t^3),\qquad
d(Y)=\tfrac12\kappa(s)t^2+O(t^3).
$$
For example $r(s-t)=r(s)-t\tau(s)+\kappa(s)n(s)t^2/2+O(t^3)$, and similarly at $s+t$. In particular, approaching a fixed boundary point $P$ from the exterior,
$$
Y-X=2\sqrt{2d(X)/\kappa(P)}\,\tau(P)+o(\sqrt{d(X)}),
\quad d(Y)=d(X)+O(d(X)^{3/2}).
\tag{1}
$$
The distance comparison is important at subsequent contacts. Mere control of the leading tangential displacement would be insufficient there.

## A boundary arc for the full word

Let $U$ be any nonempty connected component of the starting points admissible for the entire word. Write $U_j$ for the connected component of the first $j$ steps' domain containing $U$. Then
$$
\mathbb R^2=U_0\supseteq U_1\supseteq\cdots\supseteq U_N=U.
$$
There is a last strict inclusion, say at step $i$, as the first step already excludes a table. Consequently $U_i=U$ and $U$ has a relative boundary point in $U_{i-1}$ by connectedness. Near that point the prefix through step $i-1$ is a regular area-preserving diffeomorphism onto its local image. Its value must be on the boundary of table $i$. An interior value would exclude nearby admissible points and a strictly exterior value would give a neighborhood in one component of the first $i$ steps' domain. Pulling back a small boundary arc of table $i$ therefore gives a regular analytic arc $C$ with a whole adjacent open side in $U$, after shrinking the neighborhood. This last assertion uses that the local exterior side is connected and meets $U$.

Trace the arc and its adjacent side forward, extending each map continuously at its boundary. At each subsequent step the current arc cannot enter the interior of that step's table since the adjacent points are admissible. Either it has a subarc in the exterior, on which the step is regular, or lies on the boundary, on which the step is the identity. In the first case restrict to the strictly exterior subarc. Finite repetition leaves a nonempty regular arc whose itinerary has only these two kinds of steps, with at least one boundary step. No global finiteness of domain components is required.

## Accumulated displacement

Orient $C$ by a parametrization $c(s)$ so the adjacent admissible side lies on the right. Give each image arc the transported parametrization, and write $P_j$ for the position of a fixed interior base point on it after $j$ steps and $v_j$ for its nonzero tangent in that parametrization. In particular $v_0=c'(s)$. At a regular step with derivative $J$ we have $v_j=Jv_{j-1}$. At a boundary step $v_j=v_{j-1}$.

Take an initial point at distance $h>0$ along the unit normal on the right, and write $X_j(h)$ for its successive images. Let $\delta_j(h)$ be its signed distance to the corresponding local arc, positive on the right. I claim inductively
$$
\delta_j(h)=c_j h+o(h),\quad c_j>0,\qquad
X_j(h)=P_j+b_j\sqrt h\, v_j+o(\sqrt h),
\tag{2}
$$
where $b_j$ starts at zero, is unchanged at regular steps and strictly increases at every boundary step.

Initially $c_0=1$. For a regular step the ordinary Taylor expansion transports the tangential coefficient unchanged. In normal coordinates of the two arcs, the signed distance after mapping is the old signed distance times a smooth factor. At the base point this factor equals $|v_{j-1}|/|v_j|>0$, by taking determinants of the tangent and normal under $J$ and using $\det J=1$. This proves the normal assertion too, even when the incident point has slid tangentially by order $\sqrt h$.

At a boundary step the incoming arc agrees locally with the boundary of the current table. Its right side is necessarily the exterior because (2) gives positive incoming signed distance and the points are admissible. Thus $v_{j-1}=|v_{j-1}|\tau(P_{j-1})$. By (1) the new $c_j$ is unchanged, and
$$
b_j=b_{j-1}+\frac{2}{|v_{j-1}|}\sqrt{\frac{2c_{j-1}}{\kappa(P_{j-1})}}.
$$
This proves (2) and gives $b_N>0$.

If the composition were the identity on $U$, continuity along this approach would imply $P_N=P_0$. But (2) then gives a nonzero term of order $\sqrt h$ in the output, whereas the input differs from $P_0$ by only $h$. This is impossible.

Finally the fixed set in $U$ is the common zero set of the two analytic coordinate differences. At least one is nontrivial, so its zero set has area zero. The open domain has at most countably many connected components. This proves the result.

## Scope

The boundary argument showing that no whole admissibility component can be fixed works for smooth strictly positive curvature. For smooth tables a nontrivial smooth difference may vanish on a set of positive measure inside a component. The last analytic step cannot then be used. Zero curvature can also produce singularities away from the boundary. Those possibilities remain open in this argument.
