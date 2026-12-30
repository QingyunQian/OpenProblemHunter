# Equal one-step exchange and longitudinal dynamics can give different first arrivals

**Partial result.** The examples are conjugate to a direct product. The second action is invariant in product coordinates and the apparent coupling is removable. The sets A and B are chosen unions of disks, without invariant-manifold partial barriers. The construction leaves genuine longitudinal chaotic transport, irreducible coupling and resonance-channel turnstiles open.

## The obstruction

Use local resonance frequencies, computed from angular advances over intervals of residence in a channel. An infinite-time frequency assigned once to an entire exchanging orbit would not describe changes of channel. Let the longitudinal coordinates be $y=(q_2,p_2)$, with a full angular period and an open finite interval of action. The examples have parallel resonances $3\nu_1=1$ and $3\nu_1=-1$ (equivalently $3\nu_1=2$ modulo frequency one). Their longitudinal range is a segment in $\nu_2$. The selected transverse chaotic regions can be made arbitrarily narrow about those frequencies for arbitrarily long residence windows.

Take any positive multiple $m$ of three. Use equal-volume transverse cells with a volume-preserving common dynamics in local coordinates. Each carries the entire longitudinal annulus. The two chronological cell lists are
$$
 \begin{aligned}
 &B^m A^{2m} B^m A^{2m} B^m,\\
 &B^m A^m    B^m A^{3m} B^m .
 \end{aligned} \tag{1}
$$
Every occurrence is a distinct cell. The union of cells marked $A$ is the initial region, and the union marked $B$ is the target. Each map advances one cell at a time until the end of its list. Include an unmarked predecessor and successor. All that is needed after the end is a smooth chaotic continuation. Section 2 supplies it. The regions, including their cells as sets in physical coordinates, can be chosen identical for the two maps.

Write $v$ for the transverse cell area. At every $y$ the volumes per unit longitudinal area of the two regions are $4mv$ and $3mv$. Each way between the channels the one-step flux density is $2v$. In fact the two $A\to B$ gates, their receiving cells and the reverse-direction gates and receivers can all be fixed as geometric sets in both examples. One-step motions on the crossing cells are identical. The full one-step exit fraction from $A$ is $1/(2m)$. Its boundary consists of smooth three-dimensional components in the four-dimensional open phase space. The small flux is the volume that crosses in one iterate, with no interpolation of paths between iterates assumed.

Direct iteration from uniform volume in $A$ gives
$$
 F_{a,b}(n)=\frac{\min(n,a)+\min(n,b)}{4m},
 \qquad (a,b)=(2m,2m)\ \text{or}\ (m,3m). \tag{2}
$$
Indeed the distances to the next $B$ in a run of length $a$ are exactly $1,\ldots,a$, each once. Every region here is chaotic almost everywhere. At $n=2m$ the answers are $1$ and $3/4$. Any common prediction has absolute error at least $1/8$ in one of them, uniformly as the leak tends to zero. Even the complete geometric gate data alone cannot repair the error. The difference arises before the trajectory can leave the displayed list.

## 2. Smooth exact symplectic realization

Use $T^*S^1$ for the first pair and the finite open annulus for the second, with angle periods one and the usual primitive $\sum_i p_i\,dq_i$. We give details to avoid relying on a discontinuous symbolic map.

**A finite tower in a chaotic disk.** Take the smooth area-preserving Bernoulli disk diffeomorphism of Katok, in the boundary-flat version stated in Chen et al., Proposition 4.1. Its nonzero Lyapunov exponents hold almost everywhere. Embed a small round copy in a coordinate chart of the first cylinder and extend by the identity. Denote the resulting map by $G$. It is exact since the difference of canonical primitives is closed and vanishes on a generating circle outside the support. Choose an interior nonperiodic point. For any required finite list, consecutive iterates of a sufficiently small neighborhood of that point are disjoint. Include the predecessor and successor.

We may first conjugate so that these levels are small equal round disks with assigned centers and the map between consecutive levels is translation in their centered coordinates. Here is the local extension argument. At the finitely many orbit points prescribe the area-preserving germs obtained by taking each level back to the original one with the corresponding power of $G^{-1}$, followed by translation to the desired center. A compactly supported Hamiltonian diffeomorphism realizes these germs after shrinking the initial neighborhood.

* Move the centers first by transporting points along paths avoiding the other finite marked points, using a local linear Hamiltonian with a moving cutoff to generate translation near each point. Intermediate unused points can be used for a permutation.
* At each new center the remaining prescribed germ fixes zero. Join its derivative to the identity by a path in $\mathrm{SL}(2,\mathbb R)$, connected by polar decomposition. Join the derivative to the germ $f$ by $z\mapsto f(tz)/t$, extended smoothly at $t=0$. This gives a local symplectic isotopy after smoothing the time joins. Its velocity field is Hamiltonian on a small ball by closedness of its contraction with the area form. Cut off that Hamiltonian outside a slightly larger ball. Sufficiently small germs follow the unmodified flow, and the balls at the distinct centers are disjoint.

Take the initial disk small enough for both finite constructions. The conjugated map is exactly a translation between successive round disks. For genuine chaotic internal dynamics even during a long run, take another scaled boundary-flat Katok disk map $K$ on the common centered disk. Conjugate further by $K^j$ on level $j$, using the identity elsewhere. Boundary flatness makes this smooth, and the internal step now equals $K$ on every transition. Smooth conjugacy preserves the almost-everywhere positive exponent of the containing chaotic region. The construction can leave a distant band in the first action free for an integrable twist, giving regular invariant tori there.

**Putting the channels at distinct resonance lines.** Start with angular center $1/6$ and advance the center by $+1/3$ on every step out of $A$, and by $-1/3$ on steps out of $B$, modulo one. Each block has length divisible by three. Consequently in both lists each label has the same number of disks at each of the three phases. Put the centers at distinct first actions in narrow, disjoint bands for the two labels and take the disks sufficiently small that all their first-action intervals are disjoint. Assign fixed physical disks to the two first and last positions of each label's runs wherever there is a crossing. More explicitly, use distinct fixed start and end cells for each run in chronological order and distribute the remaining cells of the right phase arbitrarily. The counts suffice even at $m=3$. The two maps therefore use the same unions and crossing pairs.

In the chart before any winding, choose representatives of the angular centers in $(0,1)$. To realize the stated *lifted* angular advances, conjugate by a smooth shear
$$
 (q_1,p_1)\longmapsto(q_1+\phi(p_1),p_1).
$$
On each level's action interval make $\phi$ the integer needed to take its representative to the intended cumulative unwrapped angle. This is possible independently on the disjoint intervals, with smooth transitions and compact support. The original chart and all target centers can be placed within one open angular chart and the transporting isotopies supported there, so their lifts have no extra winding. The shear is exact and acts as identity modulo one on the cells. It changes the lift between levels by the difference of their assigned integers. Over $l$ consecutive steps in a run the mean first-angle advance differs from the specified rational by at most $2r/l$, where $r$ is the disk radius, since centered angular offsets telescope. One may also choose $r$ small enough that every individual principal advance is unambiguous. These are chaotic finite-volume neighborhoods with a sharply resolved local resonance, not a coding of arbitrary angle sequences into a label alone.

**Along-channel motion.** Initially take the product with $S(q_2,p_2)=(q_2+p_2,p_2)$. Its primitive difference is $d(p_2^2/2)$. Outside the support choose the first integrable twist mentioned above with a nonconstant angular increment, so ordinary nonresonant regular tori coexist with the chaotic component. The exact product has identical longitudinal trajectories from identical longitudinal coordinates. In particular the obstruction holds even when there is no uncertainty in longitudinal prediction.

One can include weak nonzero coupling and longitudinal excursions. In centered coordinates $(z,y)$ of every level, including the two buffers, apply the **same** canonical change $C_\epsilon$ given by the time-$\epsilon$ flow of $a(z)b(y)$ for smooth interior-supported functions, with $b$ depending on $q_2$. Extend by the identity and conjugate the product map. The disks times the annulus and all gates remain the same sets. In every consecutive pair of cells the internal law is exactly
$$
 C_\epsilon (K\times S) C_\epsilon^{-1},
$$
independent of the cell index. Hence even the full longitudinal motion with its internal transverse coordinate, up to passage, is governed by the same step, with the same uniform conditional initial distribution of that coordinate. The hidden variable is the *level*. The perturbation can be arbitrarily weak, and the angle bound remains valid since every centered first coordinate stays in its disk. All maps remain smooth and exact symplectic. This conjugate coupling does not assert diffusive longitudinal transport. The uncoupled example already has identical longitudinal motion at all times.

## 3. What a reduction would additionally need

For a transverse gate $G_A=A\cap f^{-1}B$ the cumulative loss from $A$ in these examples is the union of its inverse images along survivors. The first-step flux gives the size of $G_A$, but the sizes of these successive intersections depend on how the levels leading to the gate are arranged. In (1) the age distribution of a surviving run changes differently. Assuming a constant hazard $1/(2m)$ predicts $1-(1-1/(2m))^n$ for both. It matches the one-step flux and misses the difference at the leakage time.

If one has a longitudinal transition kernel on surviving trajectories whose conditional law and killing probability depend only on the observed position, the ordinary substochastic kernel iteration is valid by conditioning. That memory-loss property is extra information. For these chosen cell sets, the example rules out a uniform prediction from just the indicated marginals. They use parallel resonances and finite-volume regions with multiple components. They make no claim about the quality of such a reduction in a fixed near-integrable standard-map family, or about predictions given the entire transverse return map.
