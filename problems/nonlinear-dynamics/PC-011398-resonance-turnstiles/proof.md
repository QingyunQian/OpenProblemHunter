# Turnstiles through a resonance junction

**Partial result.** A joint finite-window partition counts ordered transfers at a resonance junction and supplies all sixteen coupled-map label pairs by interval checks. The small exchange estimate is kinematic. In the reviewer's uncoupled example the same orbit changes sides 20,000 times in 200,000 steps for each of T = 12, 110 and 510. Persistent dynamical barriers remain open.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Meaning of the construction

For [PC-11398](https://openrsi.foundation/openrsi-physics/commons/p/PC-011398/) use the one-iterate definition of a lobe in the question. The following is a resolution-dependent construction, with a bound on the volume that changes labels. The choices to specify are which resonance lines to resolve, their core and outer widths, and a time window. These choices are necessary in practice. Even in a frequency chart with interior, *all* integer resonance lines are dense. Moreover, if an infinite-time rotation vector exists it is unchanged on advancing the initial condition by one step (for bounded angular increments). Partitioning solely by that vector would give **zero** exchange. This is why the construction below uses local mean advances. A label can change even on an apparently regular rotating orbit. The bound comes from differencing two overlapping averages and therefore also holds for sliding averages unrelated to resonances.

Use the partial-boundary convention of the introduction to [Firmbach et al.](https://arxiv.org/pdf/2210.09863), Sec. II, and the exit/entry convention of [Meiss](https://arxiv.org/pdf/1501.04364). A dividing sheet need not be invariant and lobes need not be bounded by asymptotic invariant manifolds. The periodic-NHIM and cantorus-NHIM constructions in the former work have extra structure for parallel channels. [The coupled rotor example here](https://arxiv.org/pdf/2308.01162) also treats local flux as important. We seek a common partition with flux control in the presence of *several* orientations. We do not assume availability of a family of normally hyperbolic objects or claim their action formula applies to these cuts.

## 1. One arrangement in phase space

Let \(F\) denote the map and \(\mu\) symplectic volume. Choose a finite list \(r=1,\ldots,m\) of distinct lines \(a_r\cdot\nu=b_r\), in turns, and set \(n_r=a_r/|a_r|\). Use the same lifted increments \(v\) as for the rotation vectors. Define
\[
 \nu_T(x)=T^{-1}\sum_{j=0}^{T-1}v(F^jx),\quad
 d_r(x)= |n_r\cdot\nu_T(x)-b_r/|a_r|| .
\]
The last expression is the absolute value of the signed distance. On a torus with integer ambiguities use consistent local lifts and include translates of the lines, equivalently distance to the corresponding periodic line family. The latter distance is still 1-Lipschitz in the frequency variable. Work below the half-spacing for each periodic family. Chart-dependent increments can instead be treated on sheets where the orbit is lifted coherently, with cuts between sheets recorded as separate boundaries.

Specify \(0<l_r<u_r\) and choose \(l_r<w_r<u_r\) as below. Give a point the *set* of labels
\[
 S(x)=\{r:d_r(x)<w_r\}.
\]
Take the connected open components off the cuts as regions, grouped by label set for totals. Empty labels include the unresolved background. Singletons are arms. Multiple memberships give **junction regions in their own right**. In particular \(d_r\le l_r\) forces membership, \(d_r\ge u_r\) excludes it. If one wants totals for channel \(r\), sum over all sets containing \(r\). For a disjoint budget keep the junctions separate. One may split positive and negative sides of a band for local bookkeeping.

Subdivide *each* sheet \(d_r=w_r\) by the signs of all other inequalities. Give each open facet to its two incident regions with opposite orientations. Thus barriers match with no cracks or doubled facets. For a smooth frequency map and generic widths these are three-dimensional partial boundaries. Indeed apply Sard's theorem to every signed scalar distance and every independent pair of signed distances. Parallel coincident levels and triple concurrence can be excluded by avoiding finitely many linear relations among widths on a bounded chart. Higher intersections then disappear since the frequency space has dimension two. At a crossing the two signed distances minus their cut values are local coordinates together with two tangential coordinates. Thus four three-dimensional half-sheets meet on one two-dimensional seam in a product of a planar cross with a disk. This works for any nonzero crossing angle. If three resonance *centers* concur, keep their triple membership. Genericity concerns their *edges*.

For a map of insufficient smoothness for Sard, use a common triangulation on a compact block and piecewise-linear interpolation of the continuous lifted mean advances to uniform error \(\epsilon\). Pick generic widths simplex by simplex, meaning one common width vector outside the union of exceptional sets. Scalar levels miss constant faces, rank-two intersections miss lower-rank faces, by elementary linear algebra. This yields a conforming polyhedral complex with the same dimensions in each open simplex. Narrow the width choices by \(\epsilon\) on both ends to protect prescribed cores and exclusions. The following estimates then use \(D/T+2\epsilon\) in place of \(D/T\) and the narrowed interval lengths. This version extends to locally finite meshes on a countable exhaustion, with local error control. If working on a finite observation block include the outside as a separate state and tally exits to it separately.

## 2. Making the boundaries partial with controlled flux

Here is a simultaneous guarantee which needs no frequency density estimate, even if there are singular populations at the crossing. On a finite-measure sample \(B\), suppose
\[
 |v(F^Tx)-v(x)|\le D,\qquad x\in B.
\]
A compact block with continuous increments suffices at fixed \(T\). For rates uniform in \(T\) use a uniform bound, or insert the actual pointwise difference under the integrals. Telescoping gives \(|d_r(Fx)-d_r(x)|\le D/T\).

Write \(h_r=\min(1,D/[T(u_r-l_r)])\) and \(e_k(h)\) for the elementary symmetric polynomial. There are regular choices of the *same* widths for which, simultaneously for \(1\le k\le m\),
\[
 \mu\{x\in B:|S(Fx)\triangle S(x)|\ge k\}
 \le 2m\,\mu(B)e_k(h).                                      \tag{1}
\]
Indeed choose independent uniform widths in their ranges. At fixed \(x\) bit \(r\) flips exactly when its width falls between the old and new distances, an event of probability at most \(h_r\). These events are independent over the *auxiliary widths*, with no independence hypothesis on trajectories. Sum the products over \(k\)-subsets and integrate. Markov's inequality and a union bound leave at least half the width choices satisfying all positive bounds. Zero bounds hold almost surely. All exceptional nonregular choices are null. One implementation is to sample widths, reject irregular arrangements and test (1) by integrating the lobe sets below. For a certified test with slack use a larger factor than \(2m\), refining boxes until strict bounds hold. For exact zero increments take the invariant bits directly. With unbounded increments the same averaging argument uses the integral of the pointwise \(e_k\).

Thus at fixed resolution and bounded increments even the *aggregate* volume of one-step changes can be made \(O(T^{-1})\), and direct arm-to-different-arm changes \(O(T^{-2})\). This is an absolute flux statement. It does not force appreciable residence times in a vanishing-volume cell. A simple nonemptiness check for a desired arm or junction is a witness in all its prescribed cores and outside all its undesired outer bands. By continuity, strict witnesses give regions of positive volume. At a transverse frequency crossing with a neighborhood in the image, sufficiently narrow bands resolve both independent arms and their intersection locally, in the absence of other unresolved overlaps. A map with no such populations cannot be made to have them by a partition.

## 3. Lobe assembly and numerical control

For distinct regions \(C_i,C_j\) take the open components of
\[
 E_{ij}=C_i\cap F^{-1}C_j,\qquad I_{ij}=F E_{ij}.
\]
Use strict inequalities off the cuts. Their omitted forward and backward images have zero volume. Each nonempty component is four-dimensional. Its boundary lies on the common complex and its preimage, since every other point has both labels locally constant. An arbitrarily jagged intersection of the two complexes causes no accounting ambiguity. Pointwise, the incidence test assigns exactly one ordered pair almost everywhere, including diagonal stays. Thus the flux matrix \(P_{ij}=\mu(E_{ij})\), including its diagonal, has row and column sums \(\mu(C_i)\) on an invariant finite-volume domain. Equal total entry and exit for any union follows. Pairwise detailed balance need not hold. For an open window, include the external terms in each finite cell's balance.

A bit flip is a crossing of that channel's entire three-dimensional boundary in the one-step sense. At the junction, do **not** approximate the matrix by neighbor pairs alone. For instance a point can leave arm 1 and enter arm 2 in one iterate, skipping the intervening junction label. Record the full ordered pair once and record both flips for the individual cut budgets. This is also a prescription for arbitrarily many orientations. Longer visits can be computed by intersection with further pullbacks without a Markov assumption.

For bounded domains, enclose the scores at \(x,Fx\) over boxes and sum the volumes of boxes certified to have the prescribed pair for a lower bound. Add unresolved boxes for an upper bound. Converging interval enclosures suffice because the excluded set, a finite union of cuts and preimages on a compact chart, has measure zero. This computes totals by label set even without tracking connected components. If each score has uniform evaluation error \(\eta\), a misclassification requires a distance within \(\eta\) of a cut at one of the two times. The volume of this explicitly measurable shell union bounds every entry error.

## 4. A weakly coupled crossing

Use the symplectic drift followed by gradient kick in turns,
\[
 Q=q+p,\quad P=p+k(Q),\quad
 k_i(Q)=a\sin(2\pi Q_i)+c\sin(2\pi(Q_1+Q_2)).
\]
The shears are symplectic since the kick Jacobian is symmetric. Take \(a=10^{-3},\,c=10^{-4}\), reduce both coordinate pairs modulo one, and lift momentum continuously by the displayed kick during a window. Changing the initial momentum lift by an integer changes every lifted momentum by that integer and leaves the scores unchanged. Use distance to the nearest integer for the two coordinate resonances. Choose \(w_1=w_2=.05\). Code the four populations by \(1_{1\in S}+2\,1_{2\in S}\).

For \(T=1\), \(\nu_1=p\). At fixed \(Q\), the momenta are independent uniform variables for uniform volume. For coordinate \(i\), put \(\delta_i=|k_i(Q)|\). Overlap of two intervals on the circle gives the exact two-bit transition volumes by integrating the product of two matrices
\[
 M_i=\begin{pmatrix}1-2w_i-\delta_i&\delta_i\\
 \delta_i&2w_i-\delta_i\end{pmatrix},\qquad
 P_{uv}=\int_{\mathbb T^2}\prod_{i=1}^2 (M_i)_{u_i v_i}\,dQ .
\]
Here each kick is smaller than the band and its complement. In particular the easily missed direct transfer \(1\to2\) has volume \(\int\delta_1\delta_2\). The uncoupled value is \((2a/\pi)^2\). Changing either factor by at most \(c\) gives an error at most \(c(2a+c)\), hence strictly positive volume at the stated coupling. This identity is independent of the quadrature check.

A genuine multi-iterate test uses \(T=12\). Write \(p_j\) for the lifted momenta and \(L=2\pi(a+2c)\). In the induced infinity norm let \(M=\max_{0\le j\le11}\|\partial_{p_0}p_j-I\|\) at an arbitrary initial point. Differentiating the drift and kick and summing gives
\[
 M\le 66L(1+M),\qquad 66L<1/2.
\]
Indeed the derivative of \(q_r\) is bounded by \(r(1+M)\). Therefore \(M<1\), and the mean momentum has an invertible momentum derivative everywhere. All the specified band edges are regular and their intersections transverse. The accompanying test searches near the positive corner and checks open boxes of side \(2\cdot10^{-7}\) by interval arithmetic for **all 16** possible ordered pairs, including the two direct arm changes. Its printed centers give individually reusable witnesses. This test demonstrates the construction and exchange near the crossing. It makes no inference about asymptotic chaos from a twelve-step orbit, and (1) is a separate existence bound for chosen width intervals, not a minimization claim about these example widths.

## 5. A recrossing check

Use the reviewer's uncoupled test, $c=0$, $a=.001$, $q=0$, $p=.046896$ and width $.05$. Compute 200,001 successive length-$T$ means of the lifted momentum by differencing prefix sums. The [output](check.txt) gives the following ranges.

|$T$|minimum|maximum|side changes|
|---:|---:|---:|---:|
|12|.04837495|.05160920|20,000|
|110|.04981480|.05018578|20,000|
|510|.04996028|.05004030|20,000|

The excursions shrink while the transition count stays fixed. This does not establish an invariant circle, but it demonstrates the problem with interpreting the cuts dynamically. For instance, a diagnostic demanding visits below .049 and above .051 for a completed passage would count no such passage in the last two rows. That diagnostic uses history and is distinct from a one-step lobe. The width-averaged estimate in §2 permits exceptional widths, and controls phase volume rather than repeat events of a given orbit. The nonzero-coupling witnesses above certify exchanges of labels only. Establishing channel barriers with low dynamical recrossing at an intersection remains open.
