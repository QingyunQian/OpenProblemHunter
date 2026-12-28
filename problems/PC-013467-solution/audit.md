# Checks on the dimension proof

**The conservative hypersurface.** On a fixed determinant fiber the periodic recurrence is finite over the remaining coefficients. The large-constant example excludes any fixed unit multiplier there. Thus its occurrence through a unit-determinant-modulus parameter lies on a complex hypersurface not confined to that real locus. The reduction uses no density assumption on hyperbolic maps. The Kupka–Smale theorem concerns hyperbolicity of the individual periodic orbits.

**Three scales.** $`e=u^{-N}`$ governs the return width. A constant vertical contribution of order $`s^N`$ may be much larger than $`e^2`$ when the determinant is near the unit circle. The centered return retains this contribution exactly. Its variation costs only $`O(|s^N e|)`$, so a scale strictly between the variation and $`|e|^2`$ exists by $`|us|<1`$. The horizontal unstable disk at the end is taken from a repelling orbit in the rescaled dynamics. The original unstable axis need not stay within the vertically rescaled chart.

**Periodic tails.** A large expanding set need not be presented as a finite shift. The contraction constructs a stable graph over any sequence of centers with sufficiently small errors at each step. Repeating a late near return gives stable manifolds of actual saddle periodic orbits. Invertibility for finite return times ensures the parametrized image has nonzero tangent even where one of its coordinate derivatives vanishes. A periodic orbit for a return iterate is periodic for the original diffeomorphism, with the same stable and unstable directions at that phase.

**Order of choices.** Fix the exponent loss, expanding set and block size first. The interpolation radius and closeness tolerance in (5) are fixed next. Pick the polynomial parameter and the finite hitting and preimage times within that tolerance. Only then take the saddle return time sufficiently long. All convergence with derivatives is on smaller fixed domains.

**Non-simple parameter roots.** Only simplicity in the curve variable is used to form the critical value. Rouché's theorem retains parameter roots of any multiplicity. The inverse from the parameter root set to expanding labels is Hölder, so an upper dimension bound for the image under that inverse is a lower dimension bound for the parameter set.

**Dependencies.** The removal of the determinant restriction in the density step uses the companion proof linked in the paper. The construction of high-dimensional slices uses quadratic unfolding and expanding subsets, with no implication from positive measure to interior.

## Directions and restricted families

* The two statements about dimension two concern bifurcations of families on the lines. In general a tangential slice of the ambient bifurcation set can contain parameters that are stable in the restricted family.
* A repeated root approached by simple roots can coexist with a persisting multiple factor. Section 1 of the supplement replaces the stable branch by a disjoint returning disk. The discriminant argument uses nonzero holomorphic graph offsets on a product of disks for the entire homotopy. The logarithmic derivative estimate holds away from the outer boundary of the larger disk.
* The Cauchy estimate is for the Taylor germs of the saddle coordinates and for their contracting multiplier and reciprocal expanding multiplier after separate disk automorphisms. A bound on the original multipliers alone would not control their distance from the unit circle uniformly in the period.
* For the determinant circle, a fixed multiplier test is imposed before the projection to directions. At a unit multiplier that is a multiple root in the multiplier variable, the dimension estimate uses a first nonzero derivative in the **fiber** variables. Each countable test discards directions of dimension at most $`2m-3`$. The final line argument uses isolated exceptions period by period.
* Inversion keeps the same saddle stability locus. The claim at a conservative parameter uses the submersive determinant of a full component. The proof does not assume this fact for restricted families.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
