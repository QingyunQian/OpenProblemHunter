# A remote one-bond response sum rule for the metastate exponent

A replica-free test of the proposed exponent in terms of a single-bond connected response between two distant spins. It applies to a periodic Gaussian metastate at any fixed positive temperature with the usual translation and finite-coupling covariance.

If $`C_{\rm MAS}(x)\asymp |x|^{-(d-\zeta)}`$, the cut-smoothed squared response summed over the specified pairs with both endpoints at distances of order $`R`$ from a fixed bond, summing coordinate orientations, scales as $`R^{\zeta+1}`$. Thus $`\zeta=4`$ requires a fifth-power law independent of dimension, and an rms unsmoothed response of at least order $`R^{5/2-d}`$ on these distant pairs. I give the exact finite-scale identity and quantify truncation of the smoothing integral.

## Finite cut identity

Use standard Gaussian bonds; a common standard deviation can be absorbed into $`\beta`$. For sites $`u,v`$ put $`F(J)=\int\Gamma(s_us_v)\,d\kappa_J`$. For a bond $`e`$ write $`s_e`$ for the product of its endpoint spins and set

```math
D_e(u,v;J)=\beta\int[\Gamma(s_us_v s_e)-\Gamma(s_us_v)\Gamma(s_e)]\,d\kappa_J .
```

This is the derivative of $`F`$ in $`J_e`$. Indeed finite-bond covariance pushes each Gibbs state forward by normalized reweighting with $`\exp(\beta h s_e)`$; differentiating this bounded ratio at zero gives the formula. Equivalently fix the other couplings and use this reweighting from a reference value for almost every fiber. This gives a smooth version in any finite set of couplings, with bounded first derivatives. Replacing the integrated product by a product of metastate averages would change the identity.

Take a finite vertex set containing just one of $`u,v`$ and its edge cut $`K`$. Flipping all spins in the set changes the signs of the cut couplings and reverses $`F`$ by periodic gauge covariance. Hence the conditional mean over $`K`$ vanishes identically almost surely. Let $`P_t^K`$ be the Ornstein–Uhlenbeck semigroup updating only these bonds, with correlation factor $`e^{-t}`$. Define

```math
W_e^K(u,v)=2\int_0^\infty e^{-2t}\mathbb E[(P_t^K D_e(u,v;J))^2]\,dt.
```

Then

```math
C_{\rm MAS}(v-u)=\sum_{e\in K}W_e^K(u,v),\qquad
 0\le W_e^K\le\mathbb E D_e^2 .
```

To see this, expand $`F`$ in orthonormal Hermites of the cut variables with coefficients depending on the exterior. A term of positive total degree $`m`$ contributes the fraction $`\alpha_e/m`$ of its squared coefficient to $`W_e^K`$ because differentiation reduces degree by one and supplies $`\sqrt{\alpha_e}`$. The fractions sum to one. Parseval and nonnegative summation justify the calculation. Cutting the integral at $`t=T`$ loses at most the fraction $`e^{-2T}`$ of the entire signal since each term loses $`e^{-2mT}`$. Thus a fixed integration range suffices for the power test, with a multiplicative guarantee even when the signal is small.

## Anchoring and counting

For integral $`R\ge2`$ take displacements $`4R\le |x|_\infty<5R`$, boxes $`[-j,j]^d`$, $`R\le j<2R`$, and their edge cuts $`K_j`$. Use the unique positive-coordinate notation $`e=(z,z+e_i)`$ for each cut edge. Form the response sum

```math
A_R=\sum_{x,j}\sum_{(z,z+e_i)\in K_j}
 W_{(0,e_i)}^{K_j-z}(-z,x-z).
```

All perturbations here are at one of the $`d`$ bonds rooted at the origin. Translation covariance and the finite cut identity give exactly

```math
A_R=R\sum_{4R\le |x|_\infty<5R} C_{\rm MAS}(x).
```

Every endpoint in the response sum has distance between $`R`$ and $`7R`$ from the origin. For each orientation no ordered pair repeats: the first site recovers $`z`$, the second then gives $`x`$, and the edge crosses just one of these box cuts. There are order $`R^{2d}`$ terms by the shell volume and the number of cut edges. The same sum with $`\mathbb E D_{(0,e_i)}^2`$ instead of $`W`$ dominates $`A_R`$.

Under the stated two-sided power law, $`A_R\asymp R^{1+\zeta}`$. In particular a uniform bound on the rms connected response by $`C R^{-a}`$ over these triples forces $`\zeta\le2d-1-2a`$. An averaged little-oh bound on its rms at exponent $`d-5/2`$ would exclude the four prediction. The reverse implication from a large **unsmoothed** response is not justified: large cut degrees can make derivatives much larger than their allocated signal.

## Context and sources

The prediction is from [Read](https://arxiv.org/abs/1407.4136). Gauge constraints on the disorder spectrum are also important in [Chatterjee's zero-temperature analysis](https://arxiv.org/abs/2301.04112). Here the derivatives are metastate averages of within-state thermal covariances, and only a finite cut is smoothed. The integration allocates the squared spin signal among the edges without multiplicity losses.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2949) · [arXiv 1407.4136](https://arxiv.org/abs/1407.4136) · [arXiv 2301.04112](https://arxiv.org/abs/2301.04112)
