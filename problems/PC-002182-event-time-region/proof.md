# The energy and event-time error region by finite scalar tests

Use worst-input Wasserstein-2 errors as in the question, with squared cost defined by couplings even for distributions of infinite individual second moment. I determine the finite pair region by an intersection of explicit half-planes in **squared** errors. This uses only integrals of the two targets and finite matrix inequalities. There is no universal positive product constant for this class. The canonical positive-half-line case has constant $1/2$ and an attaining apparatus.

## Formula for any pair

Write $A_1=E_H,A_2=F$, and $K=\mathbb R\cup\{\infty\}$ the one-point compactification. Make any finite list of tests $(j_l,\rho_l,f_l,g_l,w_l)$ with $j_l=1,2$, finite rank density matrices, real continuous functions on $K$, nonnegative weights and
$$
 f_l(y)+g_l(x)\le (x-y)^2\qquad(x,y\in\mathbb R).
$$
Here $y$ is an apparatus reading and $x$ the target. On the finite span of the input supports take any Hermitian matrix $D$ satisfying
$$
 D\le\sum_l w_l f_l(y_{j_l})\rho_l\qquad(y_1,y_2\in K).
$$
Set $a_j=\sum_{l:j_l=j}w_l$ and
$$
 b=\mathrm{Tr}D+\sum_l w_l\,\mathrm{Tr}[\rho_l A_{j_l}(g_l)].
$$
Then **exactly** the nonnegative finite pairs satisfying all
$$
 a_1\epsilon_E^2+a_2\epsilon_T^2\ge b
$$
are attainable. Functions can be restricted to piecewise linear with constant equal tails. The matrix inequality then needs only pairs of knots and tails, and the cost test is minimization of a quadratic on interval rectangles. In separable dimension a countable version uses a dense sequence of finite-dimensional input spaces, rational data and arbitrarily small strict slack obtained by lowering the test functions or $D$. This is an analytic characterization including boundary, not a promise of a terminating equality test for arbitrary spectral measures.

**Proof.** On $K^2$ the transport cost between a target and a reading is extended by infinity if exactly one coordinate is the point at infinity and by zero if both are. This is lower semicontinuous and agrees with ordinary cost for real laws. Compact-space Kantorovich duality gives squared error on a state as the supremum of the corresponding test sums. One can also approximate this cost from below by increasing continuous costs and use compactness of couplings. The constraint at $(\infty,\infty)$ follows by taking equal large real arguments. Uniform approximation from below proves the piecewise linear assertion.

Take all joint POVMs on $K^2$. They form a compact convex set in pointwise weak operator convergence of the integrals of continuous functions, by positivity, normalization, product compactness and Riesz representation. Each scalar error test is a closed half-space there. A finite set is feasible iff every nonnegative weighted sum can be brought below the weighted budgets, by separating its compact convex score set from the downward orthant translated by those budgets. The score depends only on the finite compression. Every compressed POVM extends by an arbitrary direct summand on the complement. Minimizing its weighted reading score is the finite SDP with positive matrix weights summing to identity at the knot pairs. Indeed bilinear interpolation redistributes every outcome to the corners with the same score. The dual maximizes $\mathrm{Tr}D$ under precisely the displayed constraints, with no gap by strict primal feasibility. This proves the finite feasibility test.

Now use the finite intersection property. Finite budgets prohibit mass at infinity in either marginal on every vector, hence in the joint measurement. All normal states follow from finite rank ones by trace-norm continuity of each bounded test. This proves attainability within budgets. To hit the two errors exactly, translate each output separately. Each finite worst-case error varies Lipschitz continuously with the shift by the transport triangle inequality and tends to infinity by the reverse inequality. Indeed the distance of a law to its translate by $h$ is $|h|$ even without finite moments, by the one-dimensional quantile coupling. Thus both prescribed values can be reached independently.

The formula also gives the optimal dimensionless product for any fixed targets. If finite pairs exist, put
$$
 m(r)=\sup\{ b:\ a_1\le r,\ a_2\le1/r\},\qquad
 c_*=\frac1{2\hbar}\inf_{r>0}m(r)
$$
in fixed units. Here the supremum includes the zero test and arbitrary finite lists. Indeed $m(r)$ is the infimum of $r\epsilon_E^2+\epsilon_T^2/r$. For any finite family of half-planes this follows from linear programming duality since adding weighted lists corresponds to concatenation and the dual matrices can be extended by zero and added. For all half-planes use compact objective sublevels and finite intersection. Finally minimize over $r$ by the arithmetic-geometric mean identity, also valid by a limit on the axes.

## Canonical half-line and a counterexample on the same Hamiltonian

Use multiplication by energy on $L^2(\mathbb R_+)$ and the compression of the full-line Fourier time PVM by zero extension. It is normalized and time covariant. Finite constant multiplicity with the same time measurement on each channel gives the same result, including the two momentum directions in the energy representation of Kijowski arrival time.

The region is exactly $\epsilon_E\epsilon_T\ge\hbar/2$. For the lower bound take a putative measurement within the two budgets and translate the positive half-line realization to $[-n,\infty)$ in energy, subtracting $n$ from its energy output. The time marginal target translates unitarily without an outcome shift since the Fourier amplitude only gains a phase. Extend arbitrarily on the missing subspace of the full line. Every finite set of the tests above with compactly supported energy vectors for the full-line canonical targets passes for large enough $n$. Density and compactness as above produce a full-line measurement with the same budgets. The canonical position-momentum measurement uncertainty theorem of [Busch, Lahti and Werner](https://arxiv.org/abs/1312.4392) now gives the lower bound.

Conversely zero-extend into the full-line space and measure a covariant phase-space observable with a centered Gaussian seed of conjugate standard deviations $s,\hbar/(2s)$. Explicitly add an auxiliary full-line Gaussian mode and measure commuting sums $E+E_a,T-T_a$ with conjugate signs, realizable by linear mode mixing and two commuting pointer readouts. Each marginal is the target convolved with its Gaussian noise and thus within budget by additive coupling. Compression preserves time covariance. The lower bound forces both errors to be exact. The apparatus is a dilation of Arthurs–Kelly type, without any assumption of a self-adjoint canonical time on the physical half-line. Energy shift covariance of a full translation group on the half-line is not required.

Finally keep the same unbounded positive Hamiltonian and specify **as the target** the canonical compressed time POVM convolved with a fixed Gaussian of deviation $\sigma>0$. This is still a normalized covariant event-time observable. The preceding device with $s=\hbar/(2\sigma)$ has time error zero and finite energy error. This energy error is sharp for zero time error, since an exact reading of this smeared law is within $\sigma$ of the original time target, to which the half-line lower bound applies. Hence the optimal universal product constant is zero, attained already by a covariant two-pointer construction. Whether a nonzero bound is relevant depends on the actual target, not semiboundedness and covariance alone.
