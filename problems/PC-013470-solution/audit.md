# Checks on the degree argument

### Order of the choices

The integer $`D`$ uses the local multiplicities of the distinct critical points of $`f`$ once each. Choose the block size $`m`$ next. All compactness, chart and trap tolerances are then allowed to depend on this fixed block. No estimate uniform in $`m`$ is used for the sizes of the charts. Near misses of critical points cause no gap in the argument, since (2) is a uniform finite-scale statement for the single fixed rational map $`R`$ on a compact set.

### Both applications of the shooting lemma

* For projected diameters the centers form a pseudo-orbit and $`H`$ is fixed. Increase $`n_0`$ to dominate the whole sequence $`D H B^j`$ by $`Q^{n_0}Q^j/2`$ with arbitrarily large additive slack. One fixed subdisk of the graph lies in the open image. Its radius may be arbitrarily small and is held fixed as $`N`$ increases.
* For realization the centers are an exact orbit and $`H=2A^n`$. The initial graph covers the first disk because its available radius is a fixed multiple of $`\exp(-A^n)`$. This time $`Q^n/2`$ must dominate $`2D A^n`$ with slack, which holds for all large $`n`$.
* Even if the iterate has large algebraic degree on the surface, the root count only sees the one-variable multiplicities inside the prescribed itinerary. Intermediate variables cannot leave the disks in the homotopy while the full closed itinerary holds. A root of the unrestricted equation without the prescribed itinerary plays no role.
* The degree lower bound on the modulus in (5) uses the number of zeros on just one component. The ratio to which the maximum principle is applied is the normalized polynomial product divided by the proper map. Reversing this ratio would give the wrong inequality.

### Dynamical conclusions

For a periodic critical orbit the transverse and tangential return multipliers are zero. Those cycles may be omitted when bounding the tangential degree because their traps absorb nearby surface orbits. Parabolic multipliers, irrational rotation domains and Julia critical points have not been omitted.

A single point of an image of the proposed wandering component suffices. If such a point enters any periodic component, connectedness and forward Fatou invariance rule out wandering. A point converging to a repelling cycle of the line is treated by expansion in an ambient cone and openness, without assuming that a normal family cannot have limits on the Julia set.

The proof is for transverse order at least two everywhere on an invariant line. For merely geometric contraction the comparison with $`D^N`$ does not follow.

## Checks on [periodic components](curves.md)

* Only the shooting charts must be holomorphic. The retraction that sets the centers can be smooth. The additional coordinate error of order $`h`$ is dominated in both applications, and the test circle for the lower bound can be off center.
* A positive iterate with zero normal differential suffices. Taking that iterate leaves both the basin and the Fatou set unchanged. The final correspondence uses the action of the original map.
* A holomorphic limit on a periodic rotation component is nonconstant because it restricts to the identity on the rotation domain. Its openness transfers equicontinuity even at critical points of the limit.
* In the parabolic argument a shear kills the upper right derivative block. Failure of the normal inequality at every late time then makes the derivative errors summable. The resulting lower bound applies to derivatives started at a late point in the open periodic component.
* Uniqueness applies to periodic components. Additional preperiodic components in the same slice are not excluded by this argument.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
