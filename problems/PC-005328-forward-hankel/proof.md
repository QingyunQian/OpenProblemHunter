# A forward Hankel moment restatement and finite high-spin cutoff for both pole products

**Claim:** **Partial result.** By the identity $m_\ell = \sum_j c_j [j(j+1)]^\ell$ proved below, the forward Hankel inequalities at each pole $h$ are an equivalent moment-problem restatement of the nonnegativity of all Legendre coefficients $c_j \ge 0$ (the definition of unitarity in PC-5328) rather than an explicit characterization in terms of the pole locations themselves, and for infinite spectra they do not give a finite or effective test. The concrete new contributions here are: (1) a finite high-spin cutoff $J$ yielding a terminating decision algorithm for finite spectra with rational pole locations (Section "A finite high-spin cutoff"), and (2) the explicit symmetric-amplitude counterexample $(1,5,6)$ violating unitarity at a finite size-five determinant. Explicit pole-location conditions for general and infinite spectra remain open.

**Sign convention.** Write $h=\mu_k$, $x=1+2t/h$. I normalize each physical residue by its positive forward value, so $R(1)=1$. For the displayed ordered amplitude the coefficient of $1/(h-s)$ is positive forward. The complex-analysis coefficient of $1/(s-h)$ is **negative** forward, even for the single pole of Eq. (10) of [the source](https://arxiv.org/html/2607.27300v1). If literal complex residues are required to have nonnegative coefficients, there are no nonempty ordered spectra. For the symmetric amplitude the coefficient of $1/(s-h)$ is positive forward. Thus both the literal version and the forward-positive convention suggested by the spacing question are covered.

## Pole-only inequalities

For each $h$ form one of the following generating functions in $y=x-1$, with $z=hy/2$ and products over all other locations $b$:
$$
 R_A=\frac{1+y/2}{1-y/2}
 \prod_{b\ne h}\frac{1-z/(b-h)}{1-z/b},
$$
$$
 R_B=\frac{1}{(1-y/2)(1+y/4)}
 \prod_{b\ne h}
 \frac{(1-z/(b-h))(1+z/b)}{(1-z/b)(1+z/(b+h))}.
$$
Start $v_i^{(0)}=[y^i]R$ and iterate
$$
 v_i^{(l+1)}=i(i+1)v_i^{(l)}+2(i+1)^2v_{i+1}^{(l)},\qquad m_l=v_0^{(l)} .
$$
The necessary and sufficient conditions, separately for each amplitude, are
$$
 \boxed{\quad [m_{i+j}]_{0\le i,j<n}\succeq0\qquad
 \text{for every pole }h\text{ and each }n\ge1 .\quad}
$$
Only the first $2n-1$ series coefficients are used at size $n$. For finite spectra these are rational functions solely of the locations. All principal minors, not just leading minors, may be used. For infinite spectra one takes the limits of the specified jets at the fixed pole. Neither a shifted Hankel test nor a separate support constraint is needed.

**Derivation.** Isolating the factor at $s=h$ cancels the apparent forward singularity. The ordered complex residue is $-R_A$ and the symmetric one is $R_B/h^2$ by direct substitution $u=-h-t$. At a fixed pole both normalized functions are analytic in a neighborhood of the physical segment. For the infinite products this also follows by a small $s$-contour around $h$ on compact subsegments away from $t=0$ and (for $B$) $u=0$. To include the endpoints, on the contour avoid the other channel poles, first using a small circle in $t$ around the endpoint, then use convergence on that circle and the maximum principle for the finite normalized residues which have no singularities inside it. The circles can be chosen with the $s$ radius smaller than the $t$ radius at the backward endpoint. Poles in the other channels have a positive distance from the angular segment after cancellation of the massless factors. This proves jet convergence as well.

Write the Legendre expansion $R=\sum_j c_j P_j(x)$. Analyticity gives exponential decay of $c_j$: truncate the Laurent series of $R((w+w^{-1})/2)$ on an annulus about the unit circle to get uniformly exponentially accurate degree-$l$ polynomials, then use orthogonality and $|P_j|\le1$ on the segment. Thus derivatives of any fixed order can be taken termwise by polynomial derivative bounds. The displayed recursion is precisely the action of $\mathcal L=(x^2-1)\partial_x^2+2x\partial_x$. Since $\mathcal L P_j=j(j+1)P_j$ and $P_j(1)=1$,
$$
 m_l=\sum_j c_j\lambda_j^l,\qquad\lambda_j=j(j+1).
$$
Positive coefficients therefore imply the inequalities.

For the converse, polynomials are dense in the real $L^2$ space of $\sum_j|c_j|\delta_{\lambda_j}$. Indeed if $u_j$ is orthogonal to all polynomials, put mass $u_j|c_j|/2$ at each of $\pm\sqrt{\lambda_j}$, combining the two masses at zero. This signed measure has an exponential moment by Cauchy–Schwarz and exponential decay in $j$. Its even moments vanish by orthogonality, its odd ones by symmetry. Its Fourier transform is analytic on a strip and all derivatives vanish at zero. Uniqueness of Fourier transforms gives the zero measure, proving density. The Hankel tests say $\sum_j c_j q(\lambda_j)^2\ge0$ for every real polynomial $q$. Approximate an individual atom indicator in the stated $L^2$ space, using Cauchy–Schwarz to pass to the squares in $L^1$. Each $c_j$ must be nonnegative. In particular any failed spectrum has a finite witness at some pole.

## A finite high-spin cutoff

For finite spectra partial-fraction the ordered normalized function as a polynomial plus $\sum_l a_l/(z_l-x)$ with $1<z_1<\cdots<z_p$ and nonzero coefficients, cancelling removable poles. For $B$, an even function, use the pairs $a_l[(z_l-x)^{-1}+(z_l+x)^{-1}]$. The formulas for $R$ show that all remaining poles are simple. If there are no poles just test the polynomial. Otherwise above its degree the coefficient signs for $A$, and the even coefficient signs for $B$, are the signs of $\sum a_l H_j(z_l)$ with
$$
 H_j(z)=\tfrac12\int_{-1}^1\frac{P_j(x)}{z-x}\,dx
 =2^{-j-1}\int_{-1}^1\frac{(1-x^2)^j}{(z-x)^{j+1}}dx>0 .
$$
This is Rodrigues' formula integrated by parts. Odd coefficients of $B$ vanish. Because $(z_1-x)/(z_l-x)\le(z_1+1)/(z_l+1)$, the first coefficient $a_1$ fixes every relevant sign from any $J$ above the polynomial degree satisfying
$$
 \sum_{l>1}|a_l|((z_1+1)/(z_l+1))^{J+1}<|a_1|.
$$
One always finds such $J$. Hence reject immediately for negative $a_1$, otherwise only finitely many low spins remain. For rational data those comparisons terminate even at equality. Polynomial division and integration give a rational plus a rational linear combination of logarithms of positive rationals. Clear denominators and combine the logarithms into $\log q$. Equality with a rational is possible only for $q=1$ and the rational zero by transcendence of $e$ (raise to an integer power). Otherwise elementary interval refinement decides the sign.

## Small witness

The symmetric spectrum $(1,5,6)$ has all spacings at least one. At $h=5$ the size-five principal determinant is
$$
 -\frac{210698753613730307796787398099216309680319131143}
 {635603431212363775732957584}.
$$
This certificate requires only the first nine forward coefficients. The accompanying integer and rational checks reproduce the determinant and test the one-pole and telescoping normalizations.

## Scope and open part

Submitted as a **partial result**: as established above, $m_l = \sum_j c_j [j(j+1)]^l$ makes the forward Hankel positivity condition an equivalent moment-problem restatement of $c_j \ge 0$ (the definition of unitarity) rather than an explicit criterion in the pole locations, and for infinite spectra it does not supply a finite or effective decision procedure. The new contributions are the finite high-spin cutoff $J$ with a terminating exact decision algorithm for finite spectra at rational pole locations, and the explicit symmetric-amplitude counterexample $(1,5,6)$. Finding explicit pole-location conditions for general and infinite spectra remains open.
