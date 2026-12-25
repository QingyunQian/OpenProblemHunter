# Shift lower bounds at the conjectured powers below two and above five halves by a relative propagator

Conjecture 1.2 holds as stated for $`1<\alpha<2`$ and $`\alpha>5/2`$. I get near-linear estimates in the intervening closed interval.

The required time is at least of order $`L^{\alpha-1}`$ below two, $`L/(\log L)^{3/2}`$ at two, $`L/(\log L)^{5/2-\alpha}`$ for $`2<\alpha<5/2`$, $`L/\log\log L`$ at five halves, and $`L`$ above five halves. These hold for arbitrary time dependence. The argument controls the spatial radius of the cut correction itself.

## Norms and statement

Write $`\|\cdot\|_p`$ for normalized Schatten norms on the ring, $`\|\cdot\|_\infty`$ for operator norm. Fix $`N=4L`$. I prove that $`\|U-U_{\rm sh}\|_\infty<1/8`$ requires

```math
T\ \ge\ c_{\alpha,K} L
\left[1+\sum_{s=1,2,4,\ldots\le 2L}
s^{2-\alpha}\sqrt{\min(s,1+\log(2L/s))}\right]^{-1}.
```

In fact Frobenius closeness suffices. The five regimes in the summary follow by dyadic summation. Write $`R=1+\log(2L)`$. Below two, sum downwards from the largest scale, giving $`O(L^{2-\alpha})`$ because the square root costs only the square root of one plus the scale index. At two use $`O(R)`$ scales of size at most $`O(\sqrt R)`$. Above two split at $`s=R`$. The small-scale sum is bounded by the dyadic sum of $`s^{5/2-\alpha}`$, the large one by $`O_\alpha(R^{5/2-\alpha})`$. At equality the small sum is $`O(1+\log R)`$. The additive constant convention for small rings follows by reducing constants.

Remove scalar and one-site parts from each pair by normalized partial traces, retaining them separately in the Hamiltonian. The remaining pair terms have zero partial traces and norm at most $`4K d^{-\alpha}`$ at distance $`d`$. One-site terms will never change the support radius. Assign each pair to one shortest arc, breaking ties once and for all.

## The relative unitary has a source at just one cut

Fix a bond cut, delete the pair terms whose arcs cross it, and call the resulting Hamiltonian $`H_0`$. The argument also allows some pairs already absent. Let $`B=H-H_0`$. With $`V(u)=U_H(T,T-u)`$, $`V_0(u)=U_{H_0}(T,T-u)`$ define $`W=V_0^\dagger V`$. Differentiation gives

```math
\partial_u W=i[H_0(T-u),W]-i W B(T-u),\qquad W(0)=I.
```

This is an equation for the entire correction. At all times $`\|W\|_\infty=\|W\|_2=1`$. Bounded measurable time dependence suffices, using the equation almost everywhere.

Assign sites radius $`1,2,\ldots,2L`$ outwards from either side of the cut. Radius is one-Lipschitz for ring distance. Let $`P_j`$ be normalized partial trace onto the radius-$`j`$ ball with identity restored outside, including $`P_0`$ onto scalars. These are nested orthogonal projections in operator space and operator-norm contractions. Define

```math
M(W)=\sum_{j=0}^{2L-1}\|(1-P_j)W\|_2^2.
```

This is the mean maximal occupied radius in the squared Pauli coefficients. We estimate its derivative using the real part of the normalized Hilbert–Schmidt inner product.

## Source estimate

Group distances $`s\le d<2s`$ dyadically. At most $`C s^2`$ pairs of a scale cross the original cut. Each lies entirely within radius $`2s`$. Distinct traceless pair terms are Hilbert–Schmidt orthogonal, so $`\|B_s\|_2\le C K s^{1-\alpha}`$. For $`j\ge2s`$ right multiplication by $`B_s`$ commutes with $`P_j`$ and has zero contribution to the derivative, by skew-adjointness after multiplication by $`-i`$. At smaller $`j`$ the contribution per radius is bounded by $`2\|WB_s\|_2=2\|B_s\|_2`$ in absolute value. Thus this scale costs $`O(Ks^{2-\alpha})`$.

## Estimate for moving the support

In the commutator part only pairs straddling the radius-$`j`$ ball contribute to its flux. Pairs inside preserve both subspaces. Exterior generators commute with every interior operator. Write $`G_{js}`$ for the sum of straddling pairs in $`H_0`$ at scale $`s`$. The contribution at this radius and scale is bounded by

```math
2|\langle Y_j,[G_{js},X_j]\rangle|,\qquad
X_j=(P_j-P_{j-2s})W,\quad Y_j=(P_{j+2s}-P_j)W .
```

Clip indices to the allowed endpoints. Indeed the inner site has radius strictly greater than $`j-2s`$, so the removed inner part commutes, and the outer site has radius at most $`j+2s`$. Terms within the same projection subspace vanish from the real flux by skew-adjointness. Writing $`x_j=\|X_j\|_2`$, $`y_j=\|Y_j\|_2`$, orthogonality of successive differences gives

```math
\sum_j x_j^2,\ \sum_j y_j^2\le 2s,\qquad \|X_j\|_\infty\le2 .
```


Expand on the outer sites as $`G_{js}=\sum_{v,a} B_{va}\otimes\sigma_v^a`$, with $`a`$ running through the three nonidentity Pauli labels. There are $`O(s)`$ possible outer sites. Each $`B_{va}`$ is a sum on at most $`C s`$ distinct inner sites of traceless one-site Hermitian terms of norm at most $`CKs^{-\alpha}`$. Under normalized trace their spectra sum like independent centered bounded variables because the sites are disjoint. Hence for $`p\ge2`$,

```math
\|B_{va}\|_{2p}\le CKs^{1/2-\alpha}\sqrt{\min(p,s)} .
```

For example the moment generating function is a product of coshes, bounded by $`\exp(C K^2 s^{1-2\alpha} t^2)`$ at argument $`t`$. Integrating the resulting Gaussian tail and also taking the triangle bound proves the estimate.

Crucially $`X_j`$ is identity outside. Exact trace orthogonality on the outer sites, Hölder on the inside, and interpolation give

```math
\|G_{js}X_j\|_2^2
=\sum_{v,a}\|B_{va}X_j\|_2^2
\le C K^2s^{2-2\alpha}\min(p,s)
\,2^{2/p}x_j^{2-2/p}.
```

The reversed product obeys the same bound. Cauchy–Schwarz and concavity give

```math
\sum_j y_j x_j^{1-1/p}
\le (2s)^{1/2}(2s)^{(1-1/p)/2}(2L)^{1/(2p)}.
```

Choose $`p=\max(2,1+\log(2L/s))`$. The last scale ratio is bounded. The entire derivative cost at scale $`s`$ is at most $`CK s^{2-\alpha}\sqrt{\min(s,1+\log(2L/s))}`$, absorbing source and absolute constants. Thus $`M(W(T))\le CKT`$ times the bracket in the theorem, with no extra integration.

## From correction radius to a rank obstruction

The squared Frobenius tail outside radius $`L`$ is at most $`M/L`$. The contraction $`P_LW`$ is within this tail norm of a unitary on the ball. Indeed its polar unitary, extended on any kernel, has squared distance at most $`1-\|P_LW\|_2^2`$ since $`(1-s)^2\le1-s^2`$ for each singular value in the unit interval. Hence $`W`$ is within $`2\sqrt{M/L}`$ of a ball unitary.

Label four consecutive lengths $`L`$ by $`A,B,C,D`$. First cut between $`D,A`$, then in the remaining Hamiltonian between $`B,C`$. The exact relative factors multiply on the right of the twice-cut evolution. The latter factorizes on $`AB`$ and $`CD`$ since every inter-half shortest arc crossed a deleted cut. The two approximate corrections act on disjoint $`DA`$ and $`BC`$. Thus at times below a sufficiently small constant times the displayed lower bound, $`U`$ is within $`1/2`$ in normalized Frobenius norm of a circuit

```math
(V_{AB}\otimes V_{CD})(W_{DA}\otimes W_{BC}).
```


Vectorize with normalized Bell pairs. Keep output $`AB`$ and reference input $`DA`$ on one side of a bipartition. Each circuit layer acts within the two sides, moving the input layer to the references by transpose. Its vector therefore has flat Schmidt spectrum of rank $`2^{2L}`$ as for identity. For the right shift the image of $`DA`$ overlaps $`AB`$ on $`L+1`$ sites, so there are $`2L-2`$ crossing Bell pairs and the rank is $`2^{2L-2}`$. The absolute overlap is at most $`1/2`$ by projecting the flat state onto the smaller Schmidt support. Their Frobenius distance is at least one. The triangle inequality gives the claimed obstruction with room to spare.

## Context and sources

I use the circuit obstruction strategy of Yin, Lucas and Stephen, and the Frobenius position method of Chen and Lucas. The new estimate evolves the relative unitary from the final cut backwards, avoiding a second time integral. Partial trace over the outer endpoint leaves only a linear Pauli moment bound on the inner endpoint.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6176) · [arXiv 2402.07990](https://arxiv.org/abs/2402.07990) · [arXiv 2105.09960](https://arxiv.org/abs/2105.09960) · [arXiv 2611.18829](https://arxiv.org/abs/2611.18829)
