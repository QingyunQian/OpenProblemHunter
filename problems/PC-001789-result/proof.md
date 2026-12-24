# Broken reflection invisible in the mean but detectable in odd higher moments

Relativistic examples without broken Lorentz symmetry and without an unbroken transformation acting as the broken reflection on the observable.

Bounded-region polynomials in the massless scalar have identical means across the full shift family of vacua, but a third moment with definite nonzero sign in each nonzero vacuum. This last fact rules out even an accidental vacuum-preserving implementation of the sign change.

## Vacua

Take the real free massless scalar in 3+1 dimensions with the field itself in the observable algebra. Composition of its ordinary vacuum with the constant shift automorphism gives ground states $`\omega_v`$ of mean field $`v`$. The shift respects the equation and commutator and commutes with Poincaré transformations. Thus the original positive-energy implementers also work in the shifted realization. In particular boosts are unbroken. Spatial averages of a fixed unit-integral smooth equal-time test profile dilated to radius $`R`$ have variance proportional to $`R^{-2}`$ by the covariance below. Their bounded exponentials tend strongly to $`e^{itv}I`$ in each sector, first on the vacuum and then on a dense set of Weyl excitations by the vanishing symplectic pairing with fixed compact initial data. Thus different means distinguish disjoint sectors. Reflection $`\phi\mapsto-\phi`$ is spontaneously broken for $`v\ne0`$.

## Local construction

In one fixed ball use real smooth compact test functions. Equal-time fields commute and have Gaussian joint law with covariance inner product

```math
(f,g)=\int\frac{d^3k}{(2\pi)^3\,2|k|}\overline{\hat f(k)}\hat g(k).
```

Choose two zero-integral profiles of unit norm orthogonal in this inner product. They can be made by Gram-Schmidt on any two independent zero-integral real profiles in the ball. Denote the fields by $`B,C`$. Take a unit-integral profile orthogonalized against both and call its field $`D`$. The integral stays one. Thus $`B,C,D-v`$ are independent centered Gaussians with the first two standard. Set

```math
X=D+bB+cC,\qquad O_k=X B^k C,\qquad k=1,3,5,\ldots,\quad bc\ne0.
```

These are spectral observables of commuting fields localized in a bounded causal development, with all moments finite. No subtraction of a state-dependent expectation enters the definition. The same three fixed profiles work throughout the vacuum manifold.

## Mean and asymmetry

Each $`O_k`$ changes sign under reflection. Its mean vanishes for every $`v`$ by Gaussian factorization. Specifically $`v`$ multiplies $`E B^k C=0`$ and each linear fluctuation term gives odd total Gaussian degree. But

```math
\omega_v(O_k^3)=6vbc\,E B^{3k+1}\, E C^4=18vbc\,(3k)!!.
```

Only the cross term with one $`B`$, one $`C`$ and one $`D`$ survives. In particular the first two examples have factors 54 and 17010 multiplying $`vbc`$. No unbroken symmetry can act on this observable as the broken reflection does, since it would reverse a nonzero real third moment. This obstruction also holds for an antiunitary or a combination with a spacetime translation. The different third moments imply different spectral probability laws and hence a difference even in some bounded spectral projector.

The cancellation uses the orthogonality of low Gaussian moments while keeping a contraction path at higher order. For $`k=1`$, perturbing the zero-integral profiles so that $`(B,C)`$ becomes nonzero gives mean $`v(B,C)`$, demonstrating why the property is special. One can add a fixed scalar background to obtain a nonzero invariant mean, with the same obstruction applied to the centered observable.

## Context and sources

The framid question of Kourkoulou, Nicolis and Sun (2101.11620) motivates the test. The example here uses Gaussian contraction structure and tests for a hidden symmetry on the observable by its spectral distribution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1789) · [arXiv 2101.11620](https://arxiv.org/abs/2101.11620)
