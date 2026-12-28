# PC-13459 · Checks on the missing mass

1. **Grid position.** The estimate comes from integrating a density bounded by $`C/|x|`$ in three real normal coordinates over a tube of radius $`O(r)`$. Moving the grid does not change this bound. It holds regardless of whether a face meets the singular set.
2. **Plaque dimension.** The plaques are complex surfaces in a threefold. They may intersect one another, as allowed for woven currents. Embedding in one extra complex coordinate gives a codimension-two example. No claim is made about pairwise compatible laminar plaques.
3. **Subordinate current.** Positivity of $`T-R`$ is essential. It forces the contraction of each contributing conormal with the real radial vector to vanish. The argument classifies every possible subordinate web, independently of the web chosen to establish quadratic approximation.
4. **Products and signs.** Signed generating measures are used only for linear identities of currents with continuous potentials. The web measures themselves must be positive. Their masses have a uniform gap by weak compactness. A nonattained supremum equal to the full mass would still give a positive representation in the limit and is ruled out.
5. **Location of the obstruction.** For smooth factors there would be no example of this form. The two test potentials here are Lipschitz and have all mixed mass at the vertex in the three real coordinates. A single factor has no such top mass. The same normalization is used before and after averaging imaginary coordinates, so no transverse-density or orientation factor is lost.

## Checks for [the sharp exponent](threshold.md)

* The local correction at a direction away from the two poles uses a rotation fixing the pole, available already in real dimension three. At a pole the positive bump and negative annulus have cancelling first moments. Only a single direction and its antipode need a neighborhood of agreement.
* The fraction in the new proof is a maximum over positive even measures, with ordinary angular mass as the objective. The corresponding global subcurrent is used in the shrinking tube, so that the same optimum is attained on each mesh, including the singular locus.
* A positive frequency in the grid assumption is used in the Fatou estimate. The grid is chosen against the trace of the full product before taking the residual measure. The latter is dominated by the former. No frequency condition is used in the obstruction against other local webs.
* The positive endpoint result subtracts the affine tangent at one point in each selected cube. The error then needs to be small on that entire cube. This is why the proof stratifies differentiability points by a common starting mesh.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
