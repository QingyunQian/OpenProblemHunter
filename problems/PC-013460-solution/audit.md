# Checks for the transverse mass argument

* **Geometry.** All estimates are on compact subboxes with room in the graph disk. Bounds in the transverse direction are continuity and compactness bounds. In particular no derivative in the parameter of a holomorphic motion is taken.
* **Omitted values.** Two moving points give a harmonic logarithm with derivative controlled by its depth. For the variance we need the logarithm of the ratio of two separations. This ratio also omits 1 because the two other plaques are disjoint. The estimate depends only on the *difference* of the depths.
* **Atomlessness.** If the central plaque had mass, the left side of (4) could have a positive floor. Diffuseness removes that obstruction and allows every sufficiently small positive cutoff mass.
* **Two different bounds.** Differentiation on a fixed compact subbox at fixed $`t`$ may use a positive lower bound on $`R`$. Estimate (6), which passes to the limit, cancels $`R`$ in the double integral. It is uniform even for very large gaps in the transverse distance distribution.
* **No pointwise subtraction of infinities.** The untrimmed differences are first distributions. Near matched graphs they are represented by the bounded logarithm of a holomorphic unit. Far graphs are treated separately. The interpolation compares finite minima and loses at most the chosen mass times the bound on the logarithm.
* **Coordinate invariance.** No metric cutoff is transported between charts. The common near family has the same unnormalized measure by holonomy invariance. The coordinate on a leaf can change, since the integrated leafwise $`dd^c`$ is intrinsic.
* **Global test.** The smooth form representing the current class is constructed directly from its potential differences. In the last integration by parts, each cutoff is supported strictly inside its chart. The individual trimmed functions may diverge as $`t`$ goes to zero, but only their corrected differences multiply fixed measures after summing over the partition.
* **Scope.** A singularity of the lamination on the support would invalidate the finite flow-box argument. A current that is laminar only on an exhaustion need not satisfy the hypothesis here.

## Checks for [smooth representatives](forms.md)

* For the squared-distance logarithm the second derivative in the cutoff variable is twice the integral of $`p(1-p)`$. This doubles both terms of the variance. A zero of a graph defining function at the evaluation point affects at most one label.
* The ambient estimate on the minimum uses $`e^{2c}\le Ct`$. A lower bound by a positive multiple of $`t`$ is used only away from the support. There the term $`-(t/2)\log t`$ is common to all charts, including the extra sets.
* The overlap estimate is uniform on compact ambient sets. Its derivative estimate uses only plaque disks. A radius of order $`1/(1+|\log t|)`$ balances the function and Laplacian bounds in the interior gradient estimate.
* The smoothing length in the maximum is $`t`$. The Hessian costs $`O(1/t)`$ and sees only gradient differences. Penalties vanish on a covering family of cores and remove every candidate before it leaves its chart.
* The vanishing cup product in de Rham cohomology requires closedness. The numerical pairing for a $`dd^c`$-closed current uses smooth potentials and bidimension $`(1,1)`$. The proportionality and power estimates require a Kähler metric.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
