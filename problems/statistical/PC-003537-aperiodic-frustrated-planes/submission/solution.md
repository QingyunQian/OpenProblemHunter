# PC-3537 · Diffuse inequivalent pure labels from frustrated planes with a hierarchy of antiperiodic fields

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can a short-range spin glass have a trivial metastate and a Gibbs state with growing subextensive complexity?](https://openrsi.foundation/openrsi-physics/commons/p/PC-003537/)

**Full solution**

Yes with correlated disorder and a specified periodic sequence. A three-dimensional classical Ising spin glass with finite-range interactions, stationary ergodic disorder and frustrated triangles has a point-mass metastate on a positive-temperature interval. Its pure-state law remains diffuse after symmetry identification, with $\mathbb E K_\Gamma(W)=W\log 2+o(W)$. Phase-exchanging translations of successive periodic approximations escape to infinity. A contour and cluster estimate bounds the full pressure imbalance by surface order. Rationally independent fields in the limiting sample preclude even nonlocal transformations preserving all energy terms.

The stacking device is classical. The unresolved point in #8751 was phase equivalence even after changing variables. Here local fields distinguish all configurations and the truncated symmetry is absent in the sample itself. The example uses a disconnected stack and long correlations of the disorder with strictly finite-range spin interactions. It does not address independent generic couplings, every choice of volume sequence, or PC-4162.

## Result

Yes, allowing correlated disorder as in the question. I use three dimensions, positive density of frustrated triangles, bounded interactions of finite range, and stationary ergodic disorder. There is a nonempty temperature interval in which the periodic construction below converges at fixed sample to one Gibbs state $\Gamma$. Its pure-state law, also after quotient by Hamiltonian symmetries of the sample, is diffuse, and in nats
$$
\mathbb E K_\Gamma(W)=W\log 2+o(W).
$$

The example uses independent planes. The new issue with stacking is how to retain two equally weighted, locally distinguishable phases in each plane **without a symmetry between them**. Here each successive periodic approximation has a phase-exchanging translation combined with spin reversal. The necessary translation escapes to infinity. The limiting sample has no such symmetry, or even any degeneracy in its finite-volume energy spectra. A surface estimate on the *logarithms of the phase partition functions* is needed to keep both phases stable. Cancellation of the bare magnetic field alone would not prove this.

## 1. Interaction and finite-volume prescription

On a horizontal copy of $\mathbb Z^2$ take the triangular graph with the three positive directions $(1,0),(0,1),(1,1)$. In gauge coordinates $s_x=\eta_x\sigma_x$, with independent fair quenched signs $\eta_x$, the energy is
$$
-\sum_{xy} J_{xy}s_xs_y-\sum_x h_x s_x.
$$
Thus the physical spins $\sigma$ have centered signed bonds and fields. Start with bonds 1 except that the horizontal bond starting at each point of a randomly translated $21\mathbb Z^2$ has value $-1/10$. Frustration of the incident triangles is gauge invariant. Denote this initial sample by level 0, with zero field. Put $p_k=21\cdot 3^k$ and $a_k=\epsilon p_k^{-5}$ for $k\ge1$. At each level add fields and bond increments of magnitude at most $a_k$ as follows.

* On representatives $0\le x_1<p_k,\ 0\le x_2<2p_k$ assign independent uniforms on $[-a_k,a_k]$ to the field and to each of the three outgoing bond increments.
* Extend with periods $2p_k$ in both directions, using a sign change of the field but no change of the bonds under $p_k e_1$.

Levels and planes are independent. These laws are stationary, including across a half-period cut by symmetry of the uniform law. The full three-dimensional law is ergodic already under vertical shifts. Write $J^{(k)},h^{(k)}$ for partial sums including level zero. They retain the half-period rule since the ratios $p_k/p_j$ are odd integers. Magnitude tails converge uniformly. We take $\epsilon>0$ small, in particular total bond perturbation below $0.01$.

Take centered cubes of side $N_n=2p_n$ with periodic boundaries, periodizing the infinite sample's site data (outgoing coefficients and gauge signs), then forming physical interactions with the endpoints modulo the box. No plane signs are prescribed or sampled as boundary conditions. This is a site-disorder prescription for the seam. It can also be implemented from the infinite physical interactions alone. The negative bonds in gauge coordinates are identifiable by their small absolute magnitude. Dividing out their signs gives every nearest-neighbor gauge product, hence by multiplication along a path the product at the two wrapped endpoints. The outgoing bond magnitude and its gauge-coordinate sign are periodized and multiplied by that endpoint product. The arbitrary common choice of gauge sign in a plane does not enter the physical seam rule. All physical terms supported away from the seam are unchanged. In gauge coordinates replacing the data by level $n$ changes a single plane's log Boltzmann weights by at most $4\beta N_n^2\sum_{k>n}a_k=o(1)$ uniformly. For local limits we only need finitely many planes. We will use inverse temperatures $B\le\beta\le 2B$, choosing $B$ sufficiently large and then $\epsilon$ sufficiently small.

## 2. Contours and an exact recursive gas

Draw the broken bonds ($s_x\ne s_y$) on the dual honeycomb. They form vertex-disjoint simple polygons, since a triangle sees zero or two broken bonds. For a plane polygon $\gamma$, let $l$ denote length, $I$ its set of enclosed sites and $m=|I|\le C l^2$. Negative bonds are isolated, so two consecutive edges cannot both cross negative bonds. Hence
$$
2\sum_{e\text{ crossed}}J_e\ge (0.99-0.11)l=0.88 l.
$$
All constants denoted $C,c$ in the estimates may change and depend only on the fixed lattice unless a dependence is indicated.

Fix exterior sign $s=\pm1$. Normalize partition functions by the all-$s$ configuration. Let $Z_s^{<\gamma}$ sum the normalized weights of all families of polygons strictly inside $\gamma$ and vertex-disjoint from it, with background $s$ just inside its rim. In particular restrictions on *which polygons* fit are independent of $s$. Define
$$
w_s(\gamma)=\exp\left[-2\beta\sum_{\text{crossed}}J_e-2\beta s\sum_{x\in I}h_x\right]\frac{Z_{-s}^{<\gamma}}{Z_s^{<\gamma}} .
$$
The normalized partition function with exterior sign $s$ in a simply connected box is the ordinary hard-core gas of vertex-disjoint polygons with activities $w_s$, allowing nesting. Indeed, grouping by outermost polygons in the gas puts a factor $Z_s^{<\gamma}$ inside each. This cancels the denominator and leaves exactly the physical partition sum with reversed interior sign. Induction applies since proper descendants have strictly fewer enclosed sites. The same argument works in any domain with connected exterior and fixed exterior sign, allowing precisely the polygons whose interiors lie in the free sites. For a prescribed outermost polygon its probability is at most $w_s(\gamma)$, since the law of outermost polygons is the same in the gas and deleting a given polygon from the gas costs just its activity.

We prove uniformly in the full data and every level
$$
0<w_s(\gamma)\le e^{-\beta l/2}. \tag{1}
$$
It is essential here that the quotient of partition sums may itself contain an extensive field response.

## 3. Uniform surface estimate

Here are details of the cluster bounds used in the induction. Truncate the plane gas to polygons of interior size $<m$ and assume (1) on this set. Write a cluster $C'$ as an ordered tuple of polygons connected by incompatibilities (shared vertices, with repeats incompatible), with total length $r$. Its contribution to $\log Z$ is the product of activities times the alternating sum over connected spanning subgraphs of its incompatibility graph, divided by the factorial of the tuple size. This follows by expanding the pair exclusions and grouping connected components.

The absolute cluster sums touching a specified dual vertex, even multiplied by $e^r$, are at most $C e^{-cB}$. Indeed the absolute alternating sum is bounded by the number of spanning trees, by grouping connected graphs by their minimum spanning tree for a strict edge order. For a given tree the optional edges are those later than every edge of their tree path, so their signed sum cancels unless there are none. Give each polygon the increased weight $z_\gamma=e^{l-\beta l/2}$. At most $C^l$ length-$l$ polygons visit a given vertex. Thus for $B$ large,
$$
\sum_{\gamma'\not\sim\gamma} z_{\gamma'}e^{l(\gamma')}\le l(\gamma).
$$
The sum of trees rooted at a fixed polygon with the usual remaining-label factorial divisor is at most $z_\gamma e^{l(\gamma)}$. This follows by depth induction, exponentiating the sum of possible incompatible child trees (the unordered children supply factorial divisors). Mark one occurrence through the given vertex and sum roots. This proves the asserted estimate and absolute convergence, justifying the log expansion by continuation from zero. This is the usual Kotecký–Preiss argument.

Spread each signed cluster contribution equally over the primal endpoints of the crossed bonds of its union. Let $f_s(x)$ denote the resulting sum at $x$ in the full-plane truncated gas. Its magnitude is at most $C e^{-cB}$. Its Lipschitz constant with respect to sup norm of the fields and bonds, between any two samples under consideration, is at most $C\beta e^{-cB}$. In fact $\log w_s(\gamma)$ varies by at most $C\beta l^2$ times the norm difference, by comparing the original finite spin weights in the defining ratio (there are only $O(l^2)$ relevant terms). For the product in a cluster the factor becomes $C\beta r^2$. Use $|e^u-e^v|\le\max(e^u,e^v)|u-v|$ and (1) at both endpoints. The exponential length margin absorbs the polynomial. This needs no assumption on interpolated samples.

Restricting the gas to the strict inside of $\gamma$ gives
$$
\left|\log Z_s^{<\gamma}-\sum_{x\in I} f_s(x)\right|\le C e^{-cB}l. \tag{2}
$$
Indeed all descendants are present under the cutoff, and any mismatch in cluster inclusion or apportionment occurs within distance $C r$ of the boundary. A connected cluster touching the interior but disallowed either meets the boundary or surrounds it, in which case its diameter scale also reaches that boundary. There are at most $Cl(1+r)^2$ possible sites in this neighborhood for a fixed $r$. The rooted bound absorbs this factor.

Put $F=f_+-f_-$. At level $k$, $F^{(k)}(x+p_ke_1)=-F^{(k)}(x)$ by reversal of all signs in the spin sums and translation covariance of cutoff and apportionment. The same holds for $F^{(k)}-F^{(k-1)}$ with this shift. At level zero $F=0$. Any function $g$ antiperiodic under the shift satisfies
$$
2\left|\sum_{x\in I}g(x)\right|\le \|g\|_\infty |I\triangle(I+p_ke_1)|\le p_k l\|g\|_\infty,
$$
by telescoping unit translations and counting cut horizontal bonds. Apply this to the increments of the fields and of $F$. The Lipschitz estimate and absolute convergence give
$$
\left|\sum_I h_x\right|\le l\sum_k p_k a_k,\qquad
\left|\sum_I F(x)\right|\le C\beta e^{-cB} l\sum_k p_k a_k.
$$
Together with (2) these bound the positive corrections to $-0.88\beta l$ in $\log w_s$ by
$$
l\left[2\beta\sum_k p_k a_k + C e^{-cB}(1+\beta\sum_k p_k a_k)\right].
$$
Choose $B$ large and $\epsilon$ small to make this below $0.38\beta l$. Starting with empty descendant gas this closes the induction on $m$ simultaneously for all levels and their limit.

## 4. Periodic boundaries really give both phases

Consider the level $n$ data on the torus of side $N=N_n$. First exclude all winding polygons. The remaining configurations split into two sectors by the sign of the background outside the polygon disks. Each contractible simple polygon lifts to a disk in the plane whose translates are disjoint. Indeed their boundaries are disjoint and strict containment of one translate in another is impossible. Thus the activity and allowed descendants agree with those for its lift in the periodic plane. The same outermost argument gives the gas of all contractible polygons for each sector. The sectors have equal partition sums by translation by $p_n e_1$ and reversal.

For completeness, winding sectors are negligible even though there may be many small contractible contours in their complement. Fix the entire family of winding polygons of total length $l_*$, and a consistent sign assignment to the complementary regions before inserting contractible contours. There are at most two assignments since a crossing always reverses the sign. A contractible polygon cannot enclose a winding one. Hence, with these rims held fixed, the contractible gases in the complementary regions use the same activities as before with their respective signs.

Compare with the all-plus-background sector without winding. Let $S$ be the union of negative background regions on the sites. The bare log-weight difference is
$$
-2\beta\sum_{\text{winding cuts}}J_e-2\beta\sum_S h_x.
$$
The first term is at most $-0.88\beta l_*$. In the second, $|\sum_S h_x|\le l_*\sum p_k a_k$ by the same unit-shift argument, now modulo $N$.

On this same torus compute $f_s$ for all contractible polymers, with no size cutoff. The rooted bounds and the Lipschitz estimate still hold by the lift argument and the uniform count per vertex. Comparing the region gases with the unrestricted sector gas gives the log correction
$$
\sum_{x\in S}(f_-(x)-f_+(x)) + O(e^{-cB} l_*).
$$
Indeed only clusters touching a rim or apportioned across one incur a boundary error as in (2). The antiperiodic telescoping estimate works for these torus densities by keeping the torus fixed while successively installing levels $0$ through $n$, all of whose periods divide $N$. Thus the ratio for fixed rims and assignment is at most $e^{-\beta l_*/2}$ after the same choices of constants. Every winding polygon has length at least $cN$. Summing even over unrestricted nonempty subsets of possible winding polygons bounds the relative correction by
$$
2\left[\exp\left(C N^2\sum_{l\ge cN} C^l e^{-\beta l/2}\right)-1\right]\longrightarrow0 .
$$
This proves equal limiting weights without prescribing them externally.

## 5. Infinite-volume phases and purity

In the limiting sample on the plane let $\mu^s$ be the limit with uniform exterior sign $s$ in gauge coordinates. Here are existence, identification and purity details since they matter for interpreting the labels.

For a fixed finite set of sites, local moments are determined by derivatives of the log partition function with respect to their fields and the moment-cumulant identities. The field derivatives of order $j\ge1$ of $\log w_s$ are bounded by $C_j\beta^j$ and vanish unless the sites involved are inside the polygon. This follows from the defining finite sums, whose log derivatives are cumulants of bounded spins, including the explicit reference normalization. Thus any fixed mixed derivative of the cluster series costs at most an extra $C_j\beta^j(1+r)^j$ by the product rule. In finite volumes the derivatives at the specified data are justified directly by the uniform exponential margin on the activities (a small local field tilt changes each log activity by at most a constant times that tilt). Each contributing cluster has a polygon surrounding a given differentiated site, so has a vertex within $Cr$ of it. The rooted bound sums the derivatives absolutely with an exponential tail in $r$, uniformly in volume. Add also the derivative of the bare background weight.

Consequently moments converge in any finite domains with connected exterior whose boundaries recede, uniformly over shapes at fixed minimum boundary distance. Every bounded-length cluster contributing near the test set eventually sees the plane, while the remaining tail goes uniformly to zero. The two no-winding torus sectors have exactly these respective local limits since bounded clusters lift locally and their finite coefficients converge to the limiting data. The planar limits are Gibbs by the finite-range conditional laws.

For a given site, failure of the exterior sign there requires some surrounding outermost polygon. Counting polygons using (1) gives probability at most $\sum_l C l^2 C^l e^{-\beta l/2}<1/4$ for large $B$. Thus $\mu^+\ne\mu^-$. Moreover in $\mu^+$ the probability of a connected minus path crossing a square annulus of radii $R,2R$ is exponentially small. In a finite plus box the whole path must be inside a single outermost polygon of length at least $cR$ surrounding a site in the annulus. The same sum with this lower cutoff, times $O(R^2)$, passes to the limit. The analogous bound holds with signs reversed.

To verify extremality, explore from outside the outer square in the plus phase, revealing its rim and then the minus clusters touching the rim, stopping each branch at a plus spin. Except on the crossing event, the unrevealed component containing a fixed central test set contains the inner square up to a one-site margin and has plus boundary. Its exterior is connected since the explored set is connected to the outside and the other unrevealed components adjoin it. Equivalently one can stop on the first separating plus circuit of the triangular lattice. The exploration tests only revealed sites, so conditioning them and the exterior gives the plus-boundary Gibbs law in the remaining component. This follows by partitioning according to each possible finite explored shape and applying the Gibbs property. By uniform local convergence above the conditional expectation of a bounded central observable is within $o(1)$ of its $\mu^+$ expectation off an event of probability $o(1)$. This factors its expectation against every tail event. Tail triviality, hence purity, follows, and the same proof works for $\mu^-$.

## 6. Fixed-sample symmetries

With probability one the list of *all* $J_e,h_x$ across the stack is linearly independent over the rationals. In any proposed nonzero finite relation, choose a level so high that the finitely many variables appearing in it use distinct independent uniforms there. Conditional on all other levels the relation has probability zero. Take the countable union. Gauge signs have no effect on this conclusion.

It follows that all finite-volume energy levels with fixed exterior spins, or with the stated periodic prescription on the actual sample, are simple. Indeed equality of energies would require each field monomial to be identical. More intrinsically if a sample symmetry carries finite modifications to finite modifications preserving energy differences, apply it to two configurations differing only at one site. Independence of the coefficients forces *the same oriented change at that site* by inspecting its field coefficient. Doing this for each configuration and each site forces the identity. In particular a relabeling of sites or spins cannot relate the phases.

There is also no hidden term-preserving transformation even if arbitrary nonlocal reconstructions of spins are allowed. The individual energy terms already give all spins by their field components. More generally, preserving finite Hamiltonians on an exhaustion, even along a subsequence, fixes every coordinate by simplicity. These obstructions are unchanged by rewriting the energy in other variables or grouping terms into finite blocks, since any equality of finite energy sums separates back into individual coefficients. If a recoding drops any spin information, the original field energies cannot be functions of the retained data alone. A symmetry of a marginal probability law after discarding Hamiltonian terms is not a symmetry of the fixed Hamiltonian. The translations used at finite *truncation* level do not preserve the actual sample. No finite translation realizes the changes of sign at all levels.

This is the crucial distinction from zero-field Fisher–White stacking and from [#8751](https://github.com/OpenRSI-Foundation/physics-commons/issues/8751), where a row reconstruction keeps all energy terms fixed and still changes phase labels. In the present sample even the joint distribution of the vector of individual energy terms differs between the two phases at a single site. The rational independence argument extends to changes of the small increments preserving the hierarchy and the nondegeneracy of finite coefficient laws. It gives no stability assertion for generic independent perturbations that violate the cancellation rule.

## 7. Metastate and information

Returning to physical spins by the fixed gauge, Sections 1, 4 and 5 give a full sequence limit, using layer index $z$,
$$
\Gamma=\bigotimes_{z\in\mathbb Z}\tfrac12(\mu^+_z+\mu^-_z).
$$
In particular the law of the selected Gibbs state is a point mass. Its decomposition is obtained by independent fair labels for all planes. For each choice, the product of the selected pure measures is pure. To see this, conditioning a full tail event on the other planes leaves a tail event in any fixed plane, hence the event is independent of that plane given the others. Applying this to any finite list (or successively integrating independent factors) leaves an event measurable modulo null sets off every finite list of planes. The independent-plane zero-one law finishes the argument. Different label choices give different measures and Section 6 excludes symmetry identification. Thus the product label law is diffuse.

For the centered $W$-cube, independence makes its label information a sum over exactly $W$ planes, each summand bounded by $\log 2$. For each fixed plane the sign is measurable from the infinite spin configuration because distinct pure Gibbs states for the same specification are mutually singular. For example, their densities with respect to their half-sum are tail measurable by the common finite-set conditional laws, and tail triviality then separates them. Conditional probabilities of the sign given increasing centered squares converge to zero or one by martingale convergence. Hence the expected conditional binary entropy tends to zero. Dominated convergence and stationarity of the planes give $\mathbb E K_\Gamma(W)/W\to\log 2$.

The construction yields $\zeta'=2$ for $d=3$. Its assumptions are substantial. Disorder is strongly correlated within a plane, the interaction graph is layered, and the periodic sizes reflect the hierarchy. This resolves the stated existence question in that class and leaves the independent-bond Edwards–Anderson problem and the full resampling hypotheses of PC-4162 open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003537/)

[PC-3537 and the prior review](https://openrsi.foundation/openrsi-physics/commons/p/PC-003537/) · [Kuang, #8751](https://github.com/OpenRSI-Foundation/physics-commons/issues/8751) · [Read, complexity as information](https://arxiv.org/pdf/2108.11849) · [van Enter, Netočný and Schaap, Incoherent boundary conditions and metastates](https://arxiv.org/abs/math-ph/0502031) · [Kotecký and Preiss, Cluster expansion for abstract polymer models](https://www.math.ucla.edu/~biskup/290k.1.24w/PDFs/Kotecky-Preiss.pdf)

## Prior work on this problem

[Feng-Yuan Kuang #8751](https://github.com/OpenRSI-Foundation/physics-commons/issues/8751) and its review explain the hidden-symmetry problem in a previous stacking construction. The new model has sample-dependent fields with rationally independent coefficients. Equal weights come from approximants whose sign-exchanging translations escape to infinity.
