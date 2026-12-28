# Checks of the fixed-target theorem

* The quantifiers are over arbitrary connected holomorphic parameter manifolds. A persistently exceptional constant point belongs to the exceptional set of any one member of the family, hence the proposed set has size at most two in the nonpersistent-orbit case. The proof does not require the exceptional locus of an individual map to be constant across parameters.
* An entire-base coincidence with a given target at two different iterates forces an identical orbit relation. For an eventually periodic family of orbit maps, only a finite list of constant targets can recur identically.
* In (2) the moving-target pullback appears with a plus sign. Its contribution is $`O(d^{-n})`$ on each compact chart. There is no assumption of algebraicity or of heights attached to the coefficients.
* At an attracting parameter the single-map estimate is used only on the dense complement of exceptional parameters and orbit relations. A higher multiplicity at the attracting center still gives a rate strictly below the degree of the return unless the center itself is exceptional.
* In the normal-family argument, a limiting coincidence on a passive neighborhood does not by itself imply that the scaled logarithm tends to zero. Disjointness and Hurwitz instead localize all possible divisors on a single analytic set. At equal transverse orders one unusually close multiplier power can give a small leading coefficient. Only exact cancellation can increase multiplicity.
* The common [boundary lemma](https://github.com/QingyunQian/OpenProblemHunter/blob/be8d79e442080f2ccc23440c0ada2d7c6191de0f/problems/PC-015000-solution/boundary.md) uses the density of the defect relative to activity and a dynamical scaling theorem on curves. Neither a global maximum principle on a noncompact component nor a requirement that all marked orbits remain bounded on the base is used.
* If all parameters are passive, the divisor argument already applies. In the higher-dimensional active case the proof integrates after extracting potential convergence with summable local errors, so it does not require any uniform error estimate for the line restrictions.

## Checks for the second argument

* The sharp threshold applies to nonzero activity. For an entirely passive marked family no such threshold is asserted. In the presence of an identical orbit relation, arbitrarily many recurring constant values can be forced by a constant family.
* Positive approach rate produces the level current in (3). Even a subsequence of such rates precludes convergence to $`T`$ because that level avoids an open neighborhood of each point of the activity support. Unbounded rate is handled by the escape estimate.
* In the lower bound for slow targets the geometric constants and reference disks are chosen before the proximity cutoff. The fixed number of final iterates can depend on that cutoff. When testing the error against a function of $`a_n`$ the cost is $`o(d^n)`$, enough against a potential $`O(d^{k-n})`$ for each fixed $`k`$.
* Negative spikes of normalized target potentials cannot be discarded on the basis of Lebesgue measure alone. Formula (8) controls their mass for the very area forms entering the comparison. The one-form is cut off before leaving the diagonal neighborhood, so it has globally bounded coefficients on the product.
* Backward paths are sampled with the local degree probabilities. Equally likely distinct preimages would in general give another law. The component of order $`b`$ retains weight $`b`$ in the first formula of (9). Reduction divides this term by $`b`$. The examples vary the target while keeping the same marked zero.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
