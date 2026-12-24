# A gapped flux doublet with exponential and superexponential splitting at the same power

Construct a common finite-range one-dimensional Hamiltonian with a protected doublet and different splitting laws for two translated symmetric operators.

For every fixed $`0<\alpha<1`$ and small fixed positive coupling the two log splittings are $`-\Theta(L)`$ and $`-(1-\alpha)L\log L+O(L)`$ on the same rings. The gap above the pair is at least 1/2.

## A local ring

Use $`L\ge5`$, periodic distance, link Pauli matrices $`X_i,Z_i`$ on bond $`(i,i+1)`$, and at each site a classical bit projector $`c_i`$ and a hard-core three-state register empty, d, m. Write $`n_i^d,n_i^m`$ for the two occupation projections, $`n_i`$ for their sum and $`a_i=|0\rangle\langle m|`$. Set

```math
G_i=(-1)^{n_i+c_i}X_{i-1}X_i,\qquad W=\prod_i Z_i.
```

Use the fixed local Hamiltonian

```math
H_0=20(1-c_0+\sum_{i\ne0}c_i)+10\sum_i (1-G_i)/2
+\sum_i[5n_i^m+(5-11c_i)n_i^d]
-t\sum_i(a_{i+1}^\dagger Z_i a_i+\mathrm{h.c.}),\qquad t=1/2.
```

It commutes with the bits, total number, Gauss operators and W. The hopping is bounded below by minus the mobile number, by the two-site square inequality. Each wrong bit costs 20 and can gain at most 6 from an extra negative d site. Even with one such error the energy is positive. At correct bits only $`d_0`$ has negative energy. Any Gauss defect costs at least ten. With all Gauss signs positive the number is odd by multiplying constraints. Three or more particles therefore cost at least $`-6+8=2`$. The one-particle state at $`d_0`$ gives energy $`-6`$ in either flux. The two uniform electric configurations are exchanged by W, so the two W eigenstates are cats indistinguishable on proper link subsets. W forbids sector mixing.

## The two choices

Let $`Q_i`$ equal $`n_i^m`$ at $`c_i=0`$ and the positive rank-one matrix $`(|d\rangle+|m\rangle)(\langle d|+\langle m|)`$ at $`c_i=1`$. Take respectively

```math
O_i=Q_i+c_{i-1}I,\qquad O_i'=Q_i+I.
```

These are translates, bounded and commute across sites and with all the listed symmetries. Use exactly the pair perturbation in the question. For the second choice subtract the uniform identity energy $`\lambda\sum_{i<j}d(i,j)^{-\alpha}`$. Both remaining perturbations are positive operators on the full space.

In the correct one-particle sector all products $`Q_iQ_j`$ with distinct indices vanish. The first perturbation becomes $`\sum b_j Q_j`$ with $`b_1=0`$ and $`b_j=\lambda d(1,j)^{-\alpha}`$ otherwise. The second gives $`b_j=B_L=\lambda\sum_{i\ne0}d(0,i)^{-\alpha}=\Theta(L^{1-\alpha})`$. The normalized difference of d and m at site zero in either flux is a trial vector of energy $`-1/2`$, annihilated by the perturbations. All other unperturbed eigenvalues outside the original doublet are nonnegative by the preceding bounds. Min-max thus keeps the pair isolated and locates each sector minimum in $`[-6,-1/2]`$.

## Signed hopping and exact splitting

In the one-particle Gauss sector at each position the electric signs are determined up to simultaneous reversal. Taking the W combination leaves one vector per species and position. The link Z in each hop flips the required electric sign. Choosing bases by successive transport makes every hopping $`-t`$ except the closing link, which is $`-wt`$ since the product of transports is W of eigenvalue $`w=\pm1`$. Other d sites are inert and positive.

Delete the mobile origin and let $`D(E)`$ be the path matrix on $`1,\ldots,L-1`$ with diagonals $`5+b_j-E`$ and off-diagonals $`-t`$. Write $`R=D^{-1}`$, $`l=L-1`$, $`b=b_0`$,

```math
S_w=t^2(R_{11}+R_{ll}+2wR_{1l}),\qquad
F_w(E)=-6+b-E-\frac{b^2}{5+b-E-S_w}.
```

Eliminating the path and then the mobile origin gives $`F_w(E_w)=0`$. The path has lower bound 4 on our interval. Thus $`0\le S_w\le2t^2/4`$ and $`0\le S'_w\le2t^2/16`$. Both denominators are comparable to $`1+b`$ and $`1\le-F'_w\le3`$. Subtract the two functions at $`E_-`$ and apply the mean value theorem. For fixed $`\lambda>0`$ this gives

```math
|E_+-E_-|\asymp \frac{b^2}{(1+b)^2}R_{1l}(E_-),\qquad R_{1l}=\frac{t^{l-1}}{\det D}.
```

The corner cofactor is triangular. In particular there are no exceptional cancellations. In the first case all eigenvalues of D lie between 4 and $`12+\lambda`$, proving exponential upper and lower bounds. In the second they lie between $`B_L+4`$ and $`B_L+12`$. Taking logarithms proves the two asserted laws. The distance exponent and coupling never vary with L.

## Context and sources

Granet and Levin (2512.02809) motivate comparing operator choices. Here a local gauge ring reduces the two sectors to signed cyclic Jacobi matrices and a path cofactor determines the full splitting without finite-order perturbation theory.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3775) · [arXiv 2512.02809](https://arxiv.org/abs/2512.02809)
