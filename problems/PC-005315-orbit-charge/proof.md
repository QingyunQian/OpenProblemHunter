# A test for loss of topological charge from a continuum orbit

This is the conditional obstruction alternative. There is a distinction between loss in a particular topology and loss under the **actual probability measure**. The criterion below tests the latter from joint regulator data. No assertion that small bubbles have positive limiting probability in physical QCD is required or made.

## Orbit variables and regulator

On the four-torus take a countable family of piecewise linear rational-coordinate loops including concatenations at common basepoints, and record normalized complex fundamental Wilson traces. Use the closure of smooth orbit records in the product of closed unit disks. This is a compact metric rough-orbit completion. Equivalence here means equality of all recorded traces. Other bounded gauge observables can be appended if part of the continuum specification. In particular this choice does **not** append an integer or an entire smoothing trajectory by fiat.

On smooth connections this identifies the ordinary gauge orbit, including bundle: continuous variation and piecewise smooth approximation recover the traces of all piecewise smooth loops. For any finite list based at a common point all word traces agree. The generated matrix star algebras are trace-isomorphic by mapping words to words (zero relations are detected by the trace of their adjoint times themselves). Equal trace multiplicities give a unitary intertwiner, adjustable to determinant one. Compactness gives a simultaneous intertwiner for every based loop. Parallel transport extends it to a smooth bundle isomorphism. Thus smooth charge is unambiguous. For measurability one may use the countable smooth bundle types, with separable Fréchet spaces of smooth connections. Their images for distinct charges are disjoint analytic subsets. Borel separation of disjoint analytic sets gives a Borel labeling on the smooth images (separate each charge from the union of the others, then disjointify).

Use a smooth bundle regulator at resolution $a$ with $Q_a=-(8\pi^2)^{-1}\int\mathrm{tr}(F_a\wedge F_a)$ in an anti-Hermitian convention fixing the orientation of unit charge, and orbit record $X_a$. A lattice implementation can use a specified smooth interpolation where defined. The criterion needs joint convergence, not just susceptibility. Assume convergence of every finite cylinder law with $Q_a$, and uniform integrability of the absolute powers whose moments are claimed. Compactness and charge tightness give a unique joint limit $(X,Z)$ by cylinder determination. Integer support and the specified moment limits follow. If only moment data are available, determinacy must be established separately.

## Exact criterion

Assume at least second-moment uniform integrability. Enumerate a countable dense family of real cylinder polynomials $f_i$ with rational coefficients, including constants, and set
$$D=\lim_{m\to\infty}\lim_{a\to0}\min_{i\le m}\mathbb E[(Q_a-f_i(X_a))^2].$$
The order matters. For fixed $m$ joint convergence and uniform integrability give the corresponding finite minimum in the limit. Stone–Weierstrass and $L^2$ projection give
$$D=\mathbb E\,\mathrm{Var}(Z|X)=\tfrac12\mathbb E[(Z-Z')^2],$$
where $Z'$ is conditionally iid given $X$. Thus $D=0$ is necessary and sufficient for a measurable orbit charge reproducing the full joint limit. Take a Borel conditional mean and round to the nearest integer. Modify on null sets by the smooth labeling above if the limit is supported on nonsmooth records, or require conditional agreement on its smooth part. Indeed the smooth records on which the candidate disagrees are analytic, hence universally measurable. If null, cover them by a Borel null set and use the Borel smooth labeling on that cover. This preserves the limiting laws. A positive $D$ obstructs **any** such extension, even one not continuous anywhere.

## A specified obstruction with nontrivial moment limits

Suppose the regulator has two subensembles of limiting weights $p,1-p$, giving the same limiting rough-orbit law and charges $q_0,q_1$ respectively. Then $D=p(1-p)(q_1-q_0)^2$. More generally a common submeasure of the two charge slices of mass $\eta$ forces squared prediction error at least $\eta(q_1-q_0)^2/2$, by minimizing two squared deviations pointwise. This can rule out orbit measurability even if all charge moments converge correctly.

Here is a geometric realization of the obstruction hypotheses. In one chart choose a continuous nonsmooth Abelian connection $A=T f(x)dx_2$ supported there, $T$ a fixed nonzero diagonal traceless anti-Hermitian matrix and $f$ a smooth compactly supported cutoff times $|x_1|^{3/4}$, with cutoff one near the origin. Take smooth approximations converging uniformly and in first-order Sobolev norm $W^{1,2}$. The limiting record is not that of a smooth connection: square Wilson loops from the origin in the 12 plane have a trace deficit of order $r^{7/2}$ rather than $O(r^4)$ for a smooth connection. Rational squares suffice. The approximants have zero charge.

Choose a point outside the chart and off all the countably many loop images. In a shrinking ball about it insert a clutching map $S^3\to SU(2)\subset SU(3)$ of degree one, leaving the exterior connection unchanged. In the inner trivialization take the pure-gauge matching form $g^{-1}dg$ near the boundary multiplied by a radial cutoff vanishing near the center. This is smooth on the new bundle with charge shifted by one by the clutching formula. Under rescaling curvature grows as inverse radius squared but its integrated squared norm stays bounded in four dimensions. Each fixed recorded loop eventually misses the ball. Both sequences therefore converge to the same rough record. Mixing them with fixed probabilities realizes the positive obstruction and convergent moments at every order. Independent sign choices or additional disjoint balls allow other integer distributions.

This example is a regulator **scenario**, not a construction of the QCD functional measure. For a proposed QCD continuum law one must test the mixed charge-orbit correlations or provide an orbit-measurable smoothing with vanishing residual. Marginal charge moments or a discontinuous small-instanton sequence alone cannot answer the probability question.

## Quantitative recovery and why the order of limits matters

Joint convergence with the orbit record and the required uniform integrability are hypotheses, not known here for the QCD measure. Under those hypotheses let $R$ be the minimum probability of misclassifying $Z$ using $X$. Choose a posterior mode with a fixed enumeration to break ties. For a posterior $(p_k)$ the disagreement probability of two conditional draws satisfies
$$
 1-\max_k p_k\le 1-\sum_k p_k^2\le 2(1-\max_k p_k).
$$
Distinct integer values differ by at least one, so $R\le2D$. If all charges lie in an interval of length $H>0$, the reverse estimate $D/H^2\le R$ follows as well. Both constants are sharp: two adjacent equally probable charges attain the first bound and a vanishingly rare second charge at separation $H$ approaches equality in the second. For unbounded charges clip both draws to $[-K,K]$. The triangle inequality for their $L^2$ difference gives
$$
 \sqrt D \le 2K\sqrt R + \sqrt{\mathbb E (|Z|-K)_+^2}.
$$
Indeed the clipped disagreement probability is at most $2R$ and half the mean squared difference of two conditional draws of the discarded tails is their mean conditional variance. This isolates the additional tail input needed for a quantitative lower bound.

In the two-sequence obstruction, the smooth record distinguishes the two connections at each fixed regulator because it determines the smooth orbit. A bounded continuous cylinder can separate two distinct records, hence the best fixed-regulator squared error is zero. Taking the limit of these unconstrained minima gives zero, whereas the prescribed order gives $p(1-p)$ for unit charge separation. This is a concrete failure of exchanging the limits. The mixture is deliberately constructed and is not the regulated SU(3) path measure. The continuum QCD question remains open.
