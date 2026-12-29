# A compact spherical crossing bootstrap and a Casimir sum rule for de Sitter four-point functions

## Scope

Use radial directions $n$ on the future unit $S^d$, with probability area measure and $D=d+1$. Take an identical Hermitian late-time scalar of real weight $0<\delta<d/2$ in the invariant state. Use the full four-point distribution, including disconnected terms. The hypotheses used here are

1. smeared products of two fields on the vacuum have finite norm with continuous distributional pairings,
2. the full four-point function has permutation symmetry and scalar conformal covariance **as a distribution**,
3. the Hilbert representation and partial-wave positivity in the question apply to these products.

This is a bootstrap for the crossing-positive data of such observables, including interacting theories. It imposes no weak-coupling or large-$N$ approximation. It is sufficient that a symmetry-preserving equal-time limit with these properties exists. The bounds on spectral weights refer to specified projections of that measure, avoiding dependence on conventions for three-point tensor normalization. Locality or existence of a bulk QFT for every bootstrap-feasible tuple is not claimed.

## A crossing functional with explicit numbers

Write $x=\phi(1)$, $y_i=\phi(n_i)$ and $Y=\sum_i y_i^2$. Moments are shorthand for distributional pairings against independent test slots, never pointwise products at a coincident argument. Put $a=d-\delta$, $m=\langle x^4\rangle>0$ and $p=\langle x^2\rangle$. A boost in direction $i$ acts, up to common sign, by the infinitesimal derivation
$$B_i\phi(f)=\phi(a n_i f-\nabla n_i\cdot\nabla f).$$
This follows by integration by parts using $\Delta n_i=-d n_i$. In particular $B_i x=a y_i$ and $\sum_i B_i y_i=-\delta x$. The invariant state annihilates the boost variation of $x^3 y_i$, summed over $i$. Permutation symmetry identifies the three placements and the direct and crossed pairings,
$$
 3a\langle x^2Y\rangle=\delta m,\qquad
 \langle x^2Y\rangle=\sum_i\|x y_i|0\rangle\|^2 . \tag{1}
$$
These are genuinely four-slot relations. Covariance of a positive kernel on *ordered* pairs alone does not give the re-pairing equality.

Let $v=x^2|0\rangle$. It is a compact-rotation singlet. On this subspace the scalar Casimir in the positive convention acts as $C=-\sum_i B_i^2$, since rotation generators vanish on the input. Equivalently on any spherical principal-series component of weight $d/2+i\nu$ the scalar action on a constant test function gives $c=d^2/4+\nu^2$ by the same calculation. Spherical complementary components have $c=\Delta(d-\Delta)$ and the trivial representation has zero. On the singlet the quadratic form is a sum of squared boost norms. No negative contribution from a nonspherical spinning sector is being dropped. The singlet projection vanishes there. For example in the compact induced model the $K=SO(d+1)$-fixed vectors correspond to $SO(d)$-fixed vectors in the inducing spin by evaluation at a point.

Take $\mu$ to be the scalar Casimir measure in $v$, divided by $m$. It is a probability measure including any atoms. By differentiating the smooth test functions and using (1),
$$
 \int c\,d\mu=\frac1m\sum_i\|B_i v\|^2
 =\frac{4a^2}{m}\langle x^2Y\rangle
 =\frac{4\delta(d-\delta)}3=:b . \tag{2}
$$
Indeed $Cv=2a\delta v-2a^2Y|0\rangle$. This gives a convention-independent spectral sum rule. In a partial-wave convention with pair intertwiner $T_{\Delta,J}$ the normalized weight is $m^{-1}\rho_J \|T_{\Delta,J}(1\otimes1)\|^2$, with multiplicities contracted if present.

Consequences are exact positive linear functionals on the continuous spectrum.

* The principal-series fraction at $|\nu|\ge U$ is at most $b/(d^2/4+U^2)$.
* Assume the only invariant component of this pair is the vacuum. Nonvacuum weight below a positive $g$ is at least $1-p^2/m-b/g$. In particular if the scalar spectrum coupling to this pair has gap $g>b$ above the vacuum, then
$$\frac{m}{p^2}\le\frac g{g-b}.$$
For extra invariant sectors use their total weight in place of $p^2/m$. The proof uses $c\ge g$ on the remaining part. There is no gap hypothesis in the first bound.
* At $d=3,\ \delta=1/4$, $b=11/12$. The tail at $|\nu|\ge3$ is at most $11/135$. With no nonvacuum spherical weight below $9/4$, the kurtosis is at most $27/16$. Conversely kurtosis three requires at least $7/27$ of the total pair norm in light nonvacuum weight under the same unique-vacuum convention. This last conclusion assumes the kurtosis, not the gap.

There is also an elementary semidefinite certificate. Write $z=\langle x^2Y\rangle$, $t=\langle Y^2\rangle$, $r=\delta/(3a)$, $S=\left(\begin{smallmatrix}m&z\\z&t\end{smallmatrix}\right)\succeq0$. Then
$$m+2z+t-(1+r)^2m=(-r,1)S(-r,1)^T+2(1+r)(3az-\delta m)/(3a).$$
Thus at $d=3,\delta=1/4$ the monopole fraction $m/\langle(x^2+Y)^2\rangle$ is bounded by $(33/34)^2$. This test uses an unconditional, directly smeared four-point normalization.

## A convergent higher-dimensional SDP

Here are precise normalization and convergence statements, including how to avoid a spectral grid. Use a real orthonormal spherical harmonic basis $e_i$ of degrees $\ell_i$, including the constant. Set $X_i=\phi(e_i)$. Choose an integer $s$ and weights $w_i=(1+\ell_i)^{-s}$. Use a positive scale
$$\mathcal N_s=\sum_{ij}w_iw_j\langle X_i X_j X_i X_j\rangle .$$
For every continuous four-point distribution some sufficiently large $s$ works. Indeed on a compact manifold it has finite distribution order, harmonic derivatives have polynomial sup norms by Sobolev embedding and the number of harmonics per degree grows polynomially. Positivity makes the summands nonnegative. One may run a family indexed by $s$ or supply a finite-order bound. Numerical ratios for $\mathcal N_s$ require the indicated finite normalization. Equations (1)–(2) are independent of $s$.

At level $L$:

1. Use real symmetric four-index variables $M_{ijkl}$ for all four degrees at most $L$, symmetric under **all** permutations. Impose $[M_{ijkl}]_{ij,kl}\succeq0$ and $\sum_{i,j\le L}^{\rm degrees} w_iw_j M_{ijij}\le1$. The upper bound defines a ball, avoiding an unjustified equality at finite truncation.
2. For each tuple whose degrees are all at most $L-1$, impose the rotation and boost Ward equations. In each of four slots replace the harmonic by its infinitesimal transform and set the sum to zero. Degree rises by at most one, as follows directly from the tangential derivative and multiplication by $n_i$. The entries for rational $\delta$ can be generated in polynomial bases by integrating monomials on the sphere, using vanishing odd powers and $\langle n_1^{2k_1}\cdots n_D^{2k_D}\rangle=\prod_i(1/2)_{k_i}/(D/2)_{\sum_i k_i}$. Gram orthonormalization uses algebraic numbers. These are finite SDPs. Additional specified continuous constraints on finitely many moments may be imposed at every sufficiently large level.
3. Maximize any finite harmonic four-point linear combination. A certified finite dual identity gives a rigorous upper bound. Floating-point optimal values alone are not certificates. The identity following (2) illustrates an exact certificate using just selected modes. For a positive optimum on the unrestricted ball, homogeneity identifies the limit with the sharp ratio to $\mathcal N_s$ in this data cone. Use the negative functional for lower bounds, keeping the ball convention.

**Convergence proof.** Restrictions of higher feasible arrays are feasible below. Each entry lies in the compact interval
$$ |M_{ijkl}|\le (w_iw_jw_kw_l)^{-1/2} $$
by the $2\times2$ minors and the normalization. A diagonal subsequence of level maximizers therefore gives an infinite array satisfying all equations, finite minors and the full bound by monotone summation. Its polynomial growth defines a distribution by the rapidly decreasing harmonic coefficients of smooth tests. Symmetry, positivity and Ward equations extend by density and continuity. The infinitesimal equations integrate to the connected group by differentiating the pairing along each one-parameter orbit of smooth tests. Conversely every such array restricts feasibly. Thus the decreasing optima converge to the supremum on the infinite crossing-positive ball. Smooth objectives follow by adding the explicit tail majorant $\sum_{\max\ell>L}|f_{ijkl}|(w_iw_jw_kw_l)^{-1/2}$ and then sending $L$ to infinity. These are necessary four-point conditions for physical theories. No claim of a completion to all higher correlators is needed.

## Why this keeps the full spectrum

For a smooth pair test $f$, complete the test space modulo zero norm in the Gram form $M(\overline f,f)$. Invariance gives a strongly continuous unitary diagonal conformal action. The test-to-vector map is continuous by the distribution bound, so smooth tests are smooth vectors. Under the unitary direct-integral decomposition of $SO_0(d+1,1)$ the diagonal matrix element is the integral of squared norms. For any tests $f,g$ the **total absolute integral** of their cross term is at most $\sqrt{M(\bar f,f)M(\bar g,g)}$ by Cauchy–Schwarz across all parameters, spins and atoms. Smooth general four-slot tests have absolutely convergent sums of separated harmonic pairings by the same entry majorant. It follows that re-pairing, integrated projections and the finite derivative tests above are legitimate. Derivatives act on smooth tests before applying the estimate. No pointwise interchange at the singular cross-ratio loci is used.

For explicit tail control on finite tests, the maximal compact rotation types in a pair of degrees $\ell,\ell'$ lie in their tensor product. Any principal spin contributing must occur on restriction of one of these compact types to $SO(d)$ by the induced representation construction. In particular symmetric-traceless spin is at most $\ell+\ell'$. For this finite set, the principal Casimir is $c=d^2/4+\nu^2-J(J+d-2)$ in the sign of (2). For any positive integer $k$, integrating $|c|^{2k}$ against the squared-norm measure gives exactly $\|C^k f\|_M^2$, with $C$ acting in the two test slots jointly. Thus above a cutoff where $d^2/4+U^2-\max J(J+d-2)>0$ divide that finite moment by this lower bound to power $2k$ for a tail bound. This uses positivity also for any other sectors in the squared moment. Smooth tests reduce to finite ones with the stated harmonic tail. The hierarchy itself keeps all these positive contributions implicitly.

## Contact terms and diagnostic checks

No unsigned finite part of a divergent block integral is used. The input must have a positive covariant distributional extension including contacts. If the scaling degree transverse to every partial collision stratum, treated successively from smaller clusters, is less than its codimension, the extension preserving that degree is unique there. A difference supported on the stratum would have at least the scaling degree of a transverse delta. Otherwise keep all contact ambiguities that respect the stated positivity, Ward constraints, crossing and normalization. In this implementation they are included in the variables for the **total** distribution. Optimizing over that larger cone is conservative, and every spectral assertion concerns its actual positive Hilbert measure. An anomalous Ward identity, noncommuting contact prescription or a field without such boundary products falls outside this version. The construction never assumes that an arbitrary contact subtraction preserves positivity.

The verifier checks the exact dual identity, the gap functional and two dimensions. The rotational example saturating the finite monopole/dipole certificate is only a truncated feasibility test. No existence of an interacting saturating theory is inferred.
