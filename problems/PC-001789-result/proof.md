# Broken reflection invisible in the mean but detectable in odd higher moments

Relativistic existence examples without broken Lorentz symmetry, in which a broken reflection leaves the expectation value invariant while changing odd higher moments (partial result).

Bounded-region polynomials $`O_k`$ in a 3+1D free massless scalar have identical vanishing means across the full shift family of vacua $`\omega_v`$, but a third moment with definite nonzero sign in every nonzero vacuum. This third moment rules out any unbroken symmetry mapping $`O_k`$ strictly to $`-O_k`$, even though the shifted reflection $`\phi \mapsto 2v-\phi`$ is an unbroken symmetry of $`\omega_v`$ that sends $`O_k \mapsto -O_k + 2v B^k C`$. This answers the existence question for designed free-scalar observables; characterizing general structural features shared across broader interacting or Lorentz-breaking theories remains open.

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

## Mean, shifted reflection, and asymmetry

Each $`O_k`$ changes sign under the spontaneously broken reflection $`\phi\mapsto -\phi`$. Note, however, that the **shifted reflection** $`\phi \mapsto 2v - \phi`$ (reflection combined with a constant shift) is an **unbroken** symmetry of the vacuum $`\omega_v`$. Because $`B`$ and $`C`$ have zero integral while $`D`$ has unit integral, this unbroken transformation acts as $`B\mapsto -B`$, $`C\mapsto -C`$, $`D\mapsto 2v - D`$, hence $`X\mapsto 2v - X`$. For odd $`k`$, $`(-B)^k(-C) = B^k C`$, so the unbroken shifted reflection maps

```math
O_k \longmapsto -O_k + 2v\,B^k C.
```

Taking expectation values in the invariant state $`\omega_v`$ yields $`\omega_v(O_k) = -\omega_v(O_k) + 2v\,\mathbb{E}[B^k C]`$, and hence

```math
\omega_v(O_k) = v\,\mathbb{E}[B^k C] = v\,k!!\,\operatorname{Cov}(B,C) = v\,k!!\,(B,C)
```

(using Wick's theorem / Stein's lemma with unit variance $`(B,B)=1`$). Thus exact mean invariance $`\omega_v(O_k)=0`$ across all $`v\in\mathbb{R}`$ is **equivalent** to the imposed covariance-orthogonality condition $`(B,C)=0`$ on the smearing profiles (as also confirmed by perturbing $`(B,C)`$ away from zero for $`k=1`$, which produces mean $`v(B,C)`$).

By contrast, the inhomogeneous remainder $`2v B^k C`$ under shifted reflection does not vanish inside higher moments:

```math
\omega_v(O_k^3)=6vbc\,E B^{3k+1}\, E C^4=18vbc\,(3k)!!.
```

Only the cross term with one $`B`$, one $`C`$ and one $`D`$ survives. In particular the first two examples have factors 54 and 17010 multiplying $`vbc`$. What this nonzero real third moment proves is specifically that **no unbroken symmetry**—unitary, antiunitary, or combined with a spacetime translation—can map $`O_k`$ **strictly to $`-O_k`$** (since any such transformation would reverse the sign of $`\omega_v(O_k^3)`$ while preserving $`\omega_v`$). The unbroken shifted reflection $`\phi\mapsto 2v-\phi`$ avoids this obstruction only because it shifts $`O_k`$ by the nonzero operator $`2v B^k C`$. The differing third moments imply different spectral probability laws and hence a difference even in some bounded spectral projector.

Even given the imposed condition $`(B,C)=0`$, the example remains nontrivial in two concrete respects: (i) one fixed, state-independent local observable $`O_k`$ (with no $`v`$-dependent subtraction) has identically invariant mean across the entire continuous manifold of vacua $`v\in\mathbb{R}`$ without Lorentz breaking, and (ii) the covariance orthogonality cancels the first moment of the inhomogeneous term $`2v B^k C`$ while preserving nonvanishing higher-order Wick contractions between $`X=D+bB+cC`$ and $`B^k C`$, so the spectral law of $`O_k`$ genuinely reflects the broken reflection symmetry and cannot be explained by any unbroken symmetry implementing $`O_k \mapsto -O_k`$. One can add a fixed scalar background to obtain a nonzero invariant mean, with the same obstruction applied to the centered observable. Determining which structural features are shared by all quantum examples of invariant expectations under broken symmetries remains open.

## Context and sources

The framid question of Kourkoulou, Nicolis and Sun (2101.11620) motivates the test. The example here uses Gaussian contraction structure and tests for a hidden symmetry on the observable by its spectral distribution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1789) · [arXiv 2101.11620](https://arxiv.org/abs/2101.11620)
