# PC-11482 · Continuous variation of the MAS exponent from thermal transmission across rare regions under free boundaries

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Temperature independence of the metastate-average correlation exponent zeta in short-range spin glasses](https://openrsi.foundation/openrsi-physics/commons/p/PC-011482/)

**Partial result**

For fixed free cubes in a zero-field Ising model on $\mathbb Z^3$ with genuine bond disorder, random frustration and positive frozen order, I obtain $C_{\rm MAS}(x,y)\sim A(\beta)|x-y|^{-\alpha(\beta)}$ in every direction, with $\alpha=(1/8)/(2\beta/100-2)$ throughout $125\le\beta\le137.5$. Thus $\zeta$ ranges from $11/4$ to $17/6$. Finite disordered paths attached at one vertex preserve the base Gibbs states while thermal transmission on the paths produces the new exponent. The mechanism extends to any spin-symmetric frozen base meeting the stated decay and volume assumptions.

The stationary ergodic sample retains gauge-invariant random frustration and continuous bond magnitudes. The explicit base has special planar order, and rare finite attachments dominate the exponent. The transfer result for other frozen bases is conditional. Temperature variation in the independent Edwards–Anderson model remains open.

## Result and its scope

Here is a mechanism by which a short-range zero-field Ising system with genuine quenched bond disorder can acquire a temperature-dependent metastate-average exponent **under free boundary conditions at all temperatures**. It works by decorating any frozen base system satisfying a decay bound specified below. I give a fully worked base with stationary ergodic disorder, random gauge-invariant frustration, positive frozen local order, and a deterministic free-volume limit at fixed disorder. For the resulting model on $\mathbb Z^3$,
$$
C_{\rm MAS}(x,y)\sim A(\beta)|x-y|^{-\alpha(\beta)},\qquad
\alpha(\beta)=\frac{1/8}{2\beta/100-2},\qquad 125\le\beta\le 137.5.
$$
The prefactor is positive and direction independent. Thus $\zeta$ varies continuously from $11/4$ to $17/6$. The probability of geometric co-membership carries no temperature dependence.

The scope is deliberately limited. The disorder is strongly correlated and the new exponent comes from rare spatial regions. The explicit frozen base has a preferred disordered planar order in suitable coordinates. I do not identify this phase with an Edwards–Anderson glass, or infer that temperature dependence occurs for iid nearest-neighbor bonds. The more general decoration statement separates this issue from the exponent calculation.

## 1. What is required of the base

Use cell coordinates in $\mathbb Z^3$. The base is a zero-field, finite-range Ising system with spin-symmetric free-boundary MAS $\rho^0$ and a thermodynamic-limit construction using coupling-independent volumes. Suppose
$$
\mathbb E\langle s_u s_v\rangle_{\rho^0}^2\le C(1+|u-v|)^{-\delta} \tag{1}
$$
with $\delta>1/4$ on the indicated interval (one can decrease the numerator $1/8$ in the construction when a smaller positive bound is available). The explicit example has $\delta=1/2$. For the general transfer result assume the free-volume construction persists under changes confined to a bounded-thickness layer at the box faces as used by the cell subdivision and gives the same MAS. This holds in particular under convergence of the local Gibbs laws along every such exhaustion. No directional asymptotic on the base is needed. The decoration is independent of its disorder.

Divide the physical lattice into $2\times2\times2$ cells, with one global uniform shift modulo two. In each cell assign the eight sites to roles $0,\ldots,7$ by an independent uniform permutation. Role 0 carries the original spin, and each of roles 1 through 7 receives an independent copy of the chain arrangement below. There is one binary spin per physical site. All boundary cuts are made by ordinary deterministic physical cubes with free edges. A base with a dispersed metastate can also be treated whenever its free-volume laws converge in distribution as required above, since deleting or adding a finite tree attached at one vertex does not change the marginal on the base.

## 2. Quenched arrangement of finite chains

Set $a=1/8$. At every cell origin $b\in\mathbb Z^3$ place independent Poisson proposals with intensity
$$
\lambda R^{-4-a}\,dR\,\frac{d\nu(n)}{m},\qquad R\ge 10,\quad m=\max_j|n_j|,\quad\lambda>0,
$$
where $\nu$ is uniform probability on the unit sphere. Use the maximal coordinate as vertical, reversing $n$ if necessary to make that coordinate positive. Ignore null ties. In these permuted coordinates write $n=m(u,v,1)$ with $|u|,|v|\le1$. For local cell indices $(i,j,k)$ relative to $b$, put
$$
M=\lfloor R\sqrt m\rfloor,\quad H=\lfloor R\rfloor,\quad
l=k+\lfloor ui+vj\rfloor.
$$
The proposed region has $0\le i,j<M,\ 0\le l<H$. It contains $M^2 H$ cells, is of diameter $O(R)$, and is ordered by sweeping successive $l$ levels. Within each level use a nearest-neighbor snake through its $M\times M$ square, reversing the snake at each next level. In the original grid all steps have bounded length, including the transitions between levels.

Keep a proposal exactly when no *proposed* region of larger $R$ intersects it. Hence kept regions are disjoint. Almost surely there are no ties, and the number of larger intersecting proposals has mean at most
$$
C\lambda\int_R^\infty t^3 t^{-4-a}\,dt=O(R^{-a}).
$$
This uses the diameter bound to count possible origins. Conditional on inserting one proposal its retention probability is $1+O(R^{-a})$, uniformly. This stationary construction is a factor of independent marked processes.

Connect each retained snake into a path, giving each edge independent fair sign and magnitude
$$
J_R=(\log R)/100+\varepsilon_e/R,\qquad \varepsilon_e\ \text{uniform on }[0,1].
$$
Choose one uniform vertex in this path independently as anchor and attach it by a single edge to role 0 in its own cell. An uncovered site is a path of length zero with the same attachment. Attachment bonds have independent fair signs and independent uniform magnitudes between 1 and 2. The interaction range and degrees are bounded. All moments of the strengths are finite since the volume-weighted size tail is $O(R^{-a})$. The strength distribution is unbounded, as is allowed for a short-range model.

## 3. Transfer through the attachment

The base marginal is unchanged in every free box because any part of a path remaining in the box is a zero-field tree with at most one attachment. On summing it out the factor is independent of the attachment spin. At any fixed observation sites their full finite paths are eventually included almost surely. Thus the limiting Gibbs law is the base law extended by conditionally independent Ising trees, with the same extension for the MAS by linearity. In particular the frozen base persists. Conversely every infinite-volume Gibbs law has this conditional tree structure by the finite-set specifications, so the attached pieces supply no additional phases. They introduce no bulk thermodynamic transition on this interval. Their log-partition contribution consists of $\log(2\cosh(\beta J))$ per new tree edge when attached, up to vanishing boundary terms. The density average is real analytic for $\beta>0$ by local analytic continuation in the right half-plane and integrability of $1+|J|$. Free cuts affect only a boundary layer of edges and detached components, since each detached piece requires a cut edge.

For two vertices of the same path the MAS two-point function is the product of $\tanh(\beta J_e)$ on the intervening segment, including signs. This follows by successive conditional expectations along edges, with zero one-point means by spin symmetry. For distinct paths the two-point function factors through the two anchors and the base correlation. Treat a role 0 spin as its own anchor. All path factors have magnitude at most one. Distinct-path contributions are $O((1+r)^{-\delta'})$ for cell separation $r$ and $\delta'=\min(\delta,1)$ by (1). Indeed if both paths have diameters below $r/4$, anchor separation is at least $r/2$. Otherwise one anchor is uniform in a region of size at least $c r^3$ independently of the other one, conditional on the regions and roles. The average of $(1+|\cdot|)^{-\delta'}$ over that many distinct cells about any specified point is $O(r^{-\delta'})$, by summing within radius $r$ and bounding the rest by $r^{-\delta'}$. Conditioning on paths does not condition the independent base.

## 4. The same-path integral

Take distinct cells separated by vector $r e$ with $|e|=1$. First fix one common role other than 0. For each candidate containing both cells the absolute separation $D$ in snake order satisfies
$$
D=M^2\left(\frac{r|n\cdot e|}{m}+O(1)\right).
$$
The floor changes the level difference by at most one, and the two within-level ranks differ by less than $M^2$. The number of possible origins containing both cells is at most $M^2 H$. As $r/R\to0$ and $R\to\infty$ this count is $m R^3(1+o(1))$ uniformly. Horizontal limits lose at most $O(r)$ indices on each side and at each retained horizontal position the allowed vertical interval loses only $O(1+r)$ indices.

Put $q=2\beta/100-2\in[1/2,3/4]$. Uniformly in the edge jitter, as $R\to\infty$,
$$
\log \tanh^2(\beta J_R)=-4R^{-2-q}(1+o(1)).
$$
Consequently at $R=r^{1/q}t$, fixed $t>0$, the squared correlation tends to $\exp[-4|n\cdot e|t^{-q}]$ up to a uniformly vanishing error. The scaling has $R/r\to\infty$.

By the Poisson insertion identity, the same-path expectation is the integral over proposals of the insertion retention probability times the conditional squared path correlation, summed over origins containing both sites. This identity follows from $k\Pr(N=k)=\mu\Pr(N=k-1)$ on finite Poisson sets, conditioning on the iid marks, and passing to exhaustion. A pair belongs to at most one retained region. For domination use
$$
D\ge c R^2 r|n\cdot e|-C R^2,\qquad
-\log\tanh^2(\beta J_R)\ge c_\beta R^{-2-q}.
$$
These bounds and the trivial upper bound one give a conditional squared correlation at most $C_\beta\exp[-c'_\beta |n\cdot e|r R^{-q}]$. Since $|n\cdot e|$ is uniform on $[0,1]$, after angular integration the rescaled integrand for $r^{a/q}$ times the expectation is bounded by
$$
C t^{-1-a}\min(1,t^q).
$$
This is integrable at both ends since $0<a<q$. The estimates are uniform in direction, so one may take any subsequence of directions converging on the sphere. With $\alpha=a/q$, the result for a fixed nonzero role is
$$
\lambda r^{-\alpha}\left(\int_0^\infty t^{-1-a}\int_0^1 e^{-4z t^{-q}}\,dz\,dt+o(1)\right)
=\lambda r^{-\alpha}\left(\frac{\Gamma(\alpha)}{q4^\alpha(1-\alpha)}+o(1)\right).
$$
In particular the volume factor $m$ cancels the angular weight $1/m$. For physical positions in distinct cells the probability their roles agree and are nonzero is $7/64$, and $r=|x-y|/2+O(1)$. Since $\delta'>\alpha$, this proves the claimed asymptotic with
$$
A(\beta)=\frac7{64}\frac{\lambda 2^\alpha\Gamma(\alpha)}{q4^\alpha(1-\alpha)} .
$$
The geometry alone would give a common-region probability of order $r^{-a}$ by integrating from $R\ge c r$ and testing $R\ge C r$. The different power $r^{-a/q}$ comes from thermal transmission through the same fixed random bonds.

## 5. An explicit stationary disordered frozen base

In cell coordinates $(i,j,k)$ let $H(i,j)=X(i)+Y(j)$ for independent two-sided simple symmetric walks started at zero. Plane $b$ consists of the sites $k=b+H(i,j)$. Within a plane use the triangular graph projected onto $(i,j)$, with steps $(1,0),(0,1),(1,1)$. The lifted steps are bounded. In gauge coordinates the two axial couplings are independent uniforms on $[1,2]$ and the diagonal couplings are independent uniforms on $[-3/4,3/4]$. Give the physical couplings the extra endpoint factors $\eta_x\eta_y$ from independent fair site signs. All bond draws are independent across planes and independent of the walks. This yields a stationary ergodic system. The graph uses only the stationary walk increments and one may assign the independent outgoing bond marks directly to cells. Horizontal translations act ergodically on the pair of independent increment sequences, with independent site variables in addition. The cell assignment and the Poisson inputs add independent mixing fields. The uniform global offset of the subdivision preserves ergodicity under all physical translations, since even translations are ergodic at fixed offset and unit translations permute the offsets transitively.

Here the gauges do not eliminate the disorder. Half the triangles in density have negative bond product. These fluxes are random even at fixed graph, and all edge magnitudes are continuously random. Indeed conditional on the graph and region data every finite list of active bond coefficients has a joint density. Almost surely no rational linear relation holds among them, including across the base and the attached paths. Even allowing arbitrary permutations of finite-volume configurations, the energy gaps vary continuously with these bonds. The planar order remains a special feature despite this irreducible randomness.

**Free-boundary limit.** At fixed plane label the whole projected square fits between the top and bottom of a large physical cube going to infinity about the origin, by the strong law $\sup_{|i|,|j|\le n}|H(i,j)|=o(n)$. In particular, in every fixed finite list of planes the projected base domains are rectangles apart from at most a layer of cells along the sides if the physical cube cuts cells. We detail why such free cuts do not affect the limit.

In gauge coordinates a broken edge is one on which the two spins disagree. On the triangular graph the dual in a finite simply connected patch gives disjoint closed polygons and open strings ending at the free boundary (use separate degree-one endpoints on outer edges). Every allowable family corresponds to two opposite spin configurations because each triangular face has even parity and the interior faces generate the cycle space. Its relative weight is the product of line activities $\exp(-2\beta\sum J_e)$ over crossed edges. No two successive edges of a line can cross diagonals since each triangle has just one. For closed polygons and strings in a full rectangle this gives an activity at most $e^{-\beta l/4}$ for length $l$, since rectangular boundary edges are axial. A partially clipped rectangle can have isolated short strings with larger weight. The following interior reduction avoids assumptions on them.

All deleted sites are confined to the outside rows and columns of the projected rectangle, so no interior holes are created. In the triangular tiling any missing outside site connects to the unbounded face, leaving all bounded faces triangular. Bridges count as separate free broken-edge choices. Discard the disconnected fringe pieces. Condition in the remaining contour gas on the collection of present open strings of length below 20 and all bridge choices. The remaining polymers are the closed polygons and open strings of length at least 20 avoiding the conditioned vertices. For such strings
$$
\sum J_e\ge l/8-7/8\ge l/16 .
$$
Hence every remaining polymer has activity at most $e^{-\beta l/8}$. Conditioned strings and bridges are confined to the fringe within a fixed distance of the boundary, as the core full rectangle has no bridges. All interior closed polygons remain available.

For clarity, local occupation probabilities in this hard-core gas have a unique limit independent of fringe choices. A given dual vertex is on at most $100^l$ candidate lines of length $l$ (choose its index and the two walks on the degree-three graph). With $w_\gamma$ the activity,
$$
\sup_v\sum_{\gamma\ni v} w_\gamma e^{2l(\gamma)}<1/4
$$
by the geometric series for $\beta\ge125$. Thus $\sum_{\gamma'\not\sim\gamma}w_{\gamma'}e^{2l(\gamma')}\le l(\gamma)$ since a line uses at most $2l$ vertices. In the log gas expansion the connected coefficient of a tuple is bounded by its incompatibility spanning-tree count divided by its label factorial. To see this, group the alternating connected-subgraph sum by minimum spanning tree in a fixed edge order. Optional edges later than every edge on their tree path cancel in pairs whenever present as options. For a marked root $\gamma$ the resulting sum of trees with weights $w e^l$ is bounded by $w_\gamma e^{2l(\gamma)}$ by depth induction, since summing unordered incompatible children exponentiates their summed rooted bound. This proves absolute convergence with exponential length margin. Avoidance probabilities for lines meeting a fixed set of dual edges are ratios of gas partitions, so only clusters meeting that set enter the log ratio. Those reaching the fringe have diverging total length. Thus local broken-edge probabilities converge by inclusion-exclusion, uniformly over the fringe choices. They determine all spin moments by spin symmetry and products along finite paths. This proves the required free limit at fixed sample. It is a point-mass metastate. The same convergent expansion gives analytic pressure throughout this low-temperature interval, since the activity estimates persist at nearby complex inverse temperatures and free fringes change the log partition function only by boundary order on the real axis.

**Freezing and decay.** The probability that a given large interior site is surrounded by a closed polygon is at most $\sum_{l\ge 6} 1000^l e^{-\beta l/4}<1/8$ by deleting the polygon and counting its possible positions starting on a ray from that site. For a fixed path, open strings reaching it vanish in probability as the boundary recedes by the long-string bound. Thus any two sites of one plane agree in the gauge variables with probability at least $3/4$ in the limit. In particular the mean squared conditional magnetization given the full spin tail is at least $1/4$ on base sites. Indeed there is a site of the same plane outside every finite set with absolute correlation at least $1/2$. Condition on the exterior, use Cauchy–Schwarz, and take the decreasing limit of the exterior sigma fields. The bound survives all tree attachments, giving positive disorder-averaged frozen order in the full model. At sufficiently high temperature the bounded-degree base has unique Gibbs state by the single-site contraction criterion, and the finite attachments do not affect uniqueness. Thus the low-temperature interval represents persistent frozen order.

Different planes are independent in the free limit with zero means. For displacement $(i,j,k)$ same-plane membership requires a walk of $m=|i|+|j|$ steps to end at $k$. It is impossible if $|k|>m$, and has probability at most $C/\sqrt{1+m}$ by the central binomial bound otherwise. This proves (1) with $\delta=1/2$ in all directions.

## 6. Relation to the earlier submissions

The distinction from [#9052](https://github.com/OpenRSI-Foundation/physics-commons/issues/9052) is that the finite-volume rule is fixed, with every temperature dependence coming from the Gibbs weights. In [#11714](https://github.com/OpenRSI-Foundation/physics-commons/issues/11714) the gauge removed the bond randomness and a shared orientation controlled the decay. Here the geometry is ergodic, frustration and bond strengths remain random after gauges, and the exponent comes from a thermal correlation length along a finite path competing with a random region size. It is not necessary to start with a temperature-dependent exponent on the frozen base. For any other qualifying base the same calculation retains its Gibbs phase via the exact tree extension, even if its intrinsic correlations decay with an entirely different power. This last statement is conditional on (1) and the stated boundary-limit assumptions for that base.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011482/)

[PC-11482 and its review findings](https://openrsi.foundation/openrsi-physics/commons/p/PC-011482/) · [Newman, Read and Stein, Eqs. 15–16](https://arxiv.org/pdf/2204.10345) · [Kuang, #9052 and review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9052) · [Kuang, #11714 and review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11714)

## Prior work on this problem

The related constructions in [Kuang #9052](https://github.com/OpenRSI-Foundation/physics-commons/issues/9052) and [Kuang #11714](https://github.com/OpenRSI-Foundation/physics-commons/issues/11714) were challenged on selection and disorder grounds. See also [#13996](https://github.com/OpenRSI-Foundation/physics-commons/issues/13996) for a layered comparison on a different question. Here the temperatures share a free-volume rule and a single disorder law. Thermal transmission on attached paths produces the varying exponent.
