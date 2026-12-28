# PC-15663 · Proof checks

* **Volume power.** For the constant potential one on a compact orbit the limiting value is $`1/V^3`$, since the four equilibrium densities are integrated over one variable. On a finite cover the original integral scales by degree. Only its vanishing enters the criterion, and the intrinsic kernel always uses the full leaf.
* **Noncompact leaves.** A nonzero drift obstruction there would invalidate sufficiency. Infinite volume gives no stationary term in the heat bound. Even one-dimensional effective escape gives three powers of inverse square root time. Two such powers would only give a harmonic majorant for the proposed transfer series.
* **Thin regions and long necks.** The injectivity bound follows from ambient systole in the uniformizing scale. No bound on diameter in terms of genus and no spectral gap independent of genus enters. The compact mixing block is allowed to grow quadratically in leaf volume.
* **Symmetry.** Each trailing integration gives $`p_{n+1}`$ by reversibility. The choice $`P=Q^2`$ is used separately for positivity of the spectrum. Pointwise kernel positivity alone would not justify the dissipation step.
* **Differentiation.** Only the linear combination corresponding to the single logarithm is differentiated before integration in the group. No commutation of distinct frame fields and no differentiability across leaves is assumed.
* **Scope.** All closed periods are recovered through (2) in the proof. No assertion about density of periodic invariant measures, or a scalar Hölder Livšic theorem on one copy, is used.

## Original-space characterization

* **Drift and order.** Putting the diagonal on the left multiplies the first horocycle parameter by $`e^{-S_n}`$. The negative drift makes this interval long. Small gaps on other leaves cause no problem because only finitely many compact leaves are being solved together for any (L) instance.
* **Closed compact leaves.** Countability follows from finite generation and uniqueness for the oriented ideal boundary. Compact orbits may accumulate on noncompact ones. We select only a finite union of the former and a compact subset on the latter before making any continuous extensions.
* **Escape and extension.** An upper triangular orbit need only project onto the base, since the marker removes a whole circle of frames. The extra zero prescription on $`KW`$ prevents extending the compact-leaf solution from spoiling the equation on $`K`$. The killed-walk solution vanishes identically on the selected compact leaves.
* **Quantifiers.** A point mass on one closed leaf and a radius covering it recover the full obstruction, even for statistical convergence. Convergence at individual frames without the supremum over orbit balls would not give this implication. The separation argument averages bounded losses and makes no integrability claim for the sequence of transfers.
* **Regularity.** On Hölder data the compact primitive converges by the power rate and the drift. For continuous data approximate compact primitives suffice for (S). A walk with full-dimensional steps gives the additional exact (L) variant.

## Uniform approximation and coefficient estimates

* The [current proof](uniform.md) uses no killed walk. For the older equation (L), the killed walk on noncompact leaves works for **every continuous function**, including 1, when the probability ignores compact leaves. That construction alone imposes no obstruction there.
* In the new result the two derivatives are taken on a single marked frame. Bounds on the transfers are in the fixed full-support law (8). Its round summand detects the constant function even though all compact leaves together have zero measure. The remaining summands ensure full support and use a noninvariant law. The weak equation (4) is asserted for the invariant round law.
* The test condition on boundaries makes no reference to surface subgroups. It allows a converging sequence of noncompact analytic frames with an entire ball about each frame, as used in the converse. The uniform sup norm is outside the infimum over a single pair for the whole set.
* In the variable metric argument the reference and actual bundles share a transverse measure. Averaging uses normalized Haar on **bounded** fiber pieces and finitely many charts. Equation (7) controls oscillation on all those pieces. No equivariant isometry of the two uniformizations is assumed.
* The spectral gap is used on the mean-zero round component only. On the other summands of (8), the primitive in (9) has linear growth in the final horocycle coordinate. The Gaussian law makes every finite moment available. Neither a uniform compact-surface gap nor invariant Gaussian coordinates are needed.
* The dual measure for simultaneous approximation may be singular. Quasi-invariance in (15) isolates an invariant singular part. Only the unclassified remainder of that part can affect the global sup error, and its entire mass lies off the compact test. This proves the sharp global residual bound while allowing the other errors to tend to zero.
* The constant-curvature upper triangular conclusion uses a separate invariant-measure argument. It has a stronger regularity requirement on the tested boundaries and makes no upper triangular transfer norm assertion.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
