# Verification of the continuation argument

### Direction of stable disconnectedness

There is a wording problem in the arXiv version of Bedford–Smillie VI at the start of Corollary 7.4. The implication used here is the one in its **proof**. Unstable connectedness gives positive maximal-entropy exponent $`\log d`$ by Theorem 7.3. This forces $`|\operatorname{Jac}|\le1`$, as also follows by using that the positive exponent of the inverse is at least $`\log d`$ and taking the sum of the original exponents. Applied to the inverse, whose Jacobian has modulus greater than one, this gives stable disconnectedness of the original. The slice characterization and this application are stated in Dujardin–Lyubich, Section 4.2.

### Compactness is only required at finite intrinsic radius

The stable parameter stays away from the boundary of $`D`$ because a point on the unstable manifold cannot escape backwards. The entire stable embedding on a slightly larger compact parameter set has a finite cover by local graph neighborhoods. It need not be a proper curve globally. Its truncated portion has no other sheets in sufficiently small such patches, by compactness and injectivity. Smooth cutoffs right on the singular locus are used only where backward escape separates the patch from the unstable curve. This justifies pulling back the lower Levi bound in (5) even if unbounded parts of the full stable manifold return to the same neighborhoods.

### The stopping surface

At positive derivative, $`d\lambda/dw`$ exists on a neighborhood of every stopped point. For any fixed constraints in (2) the set on the logarithm covering with $`|w|\le r`$ is compact after imposing the closed parameter and height constraints. One can stop on smaller compact interior exhaustions first. The bounded martingale and submartingale identities pass to the exit by bounded convergence. No boundary regularity of a global inverse domain is needed. The cutoff estimate (3) concerns the displacement of the parameter, so it applies even to lifts of paths of infinite total variation. Probabilities on an exit circle give lower bounds on actual planar angular measure, without counting a point several times when several sheets reach it.

### The two height thresholds

For $`B=H-1`$ the harmonic estimate gives $`M\ge H-1+1/(1-\beta/2)`$. For $`B=H/2`$ it gives $`M\ge (H/2)(1+1/(1-\beta/2))`$. The additive step is needed for the linear factor in (1). Starting only with the second threshold could leave a higher power of $`\log|u|`$, which would not preclude finite-length escape. The constants in the derivative estimates can be chosen on compactly nested balls. The centers need not lie on one branch since the compactness and stopping estimates hold at every incidence point.

### Area contradiction

The coarse bound on height uses the submean inequality at the saddle coordinate $`0`$, separated from the chosen compact piece. It does not use a lower bound for the angle of intersection. The later areas are measured in the unstable plane at one limiting parameter. They involve different times but a common dynamical system. For a block of linearly many steps, each hit is tracked for a time much longer than the entire range of visit indices. The fixed waiting time allows the stable window to be disjoint from the subsequent orbit near the saddle. This argument requires no premise about the area or interior of a slice of $`J^+`$.

### Scope

A single continuing saddle and a single stable window suffice. The inclination argument produces density after including iterates. Proposition 3.14 in Dujardin–Lyubich requires density at just one parameter and containment in the two-sided bounded sets throughout. The final extension across the analytic exceptional set uses fixed-point counts separately at each iterate. It never presupposes a common bound on periods.

### Checks on the localized theorem

* The barrier term has Laplacian proportional to $`|d\lambda/dw|^2-e^{-2B}\le0`$. Its sign on the closed region is nonnegative, and on the parameter boundary it is at least one. The Green function is subtracted only when a disk containing its pole is omitted.
* The choice of saddles uses a common return iterate. Before a hit use the expanding direction of the source, afterwards the contracting direction of the destination. The bounded window avoids the destination, including in the equal-saddle case.
* After deleting nontransverse points the bounded incidence sets need not be compact in general. The absence of limits of transverse hits at a tangency is exactly the hypothesis used to recover compactness. No transversality is needed at intersections outside the window.
* The union of discriminant and resultant zero sets is taken only over finitely many local patches for a **fixed** bound on the unstable coordinate. The removability argument is then repeated for each bound. It does not claim removability of a countable union of hypersurfaces.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
