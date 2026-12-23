# PC-5733 | Full-color two-loop MHV amplitudes as convergent scalar series

An analytic answer can be given without a nonplanar polylogarithm alphabet. Below is one such formula at every $n\ge6$. It is a sum over labeled graphs, Wick matchings, polyhedral cones and nonnegative integers. It has no unevaluated loop or parameter integrals. It gives the regulated amplitude, including constants invisible to symbols. The number of terms and convergence near a physical cut can be unfavorable.

[1911.09106](https://arxiv.org/abs/1911.09106) and [2112.06934](https://arxiv.org/abs/2112.06934) give the four-dimensional integrand context. [2612.28027](https://arxiv.org/pdf/2612.28027) gives the full-color six-gluon hard-function symbols. We use a different starting representation to specify the continuation of **numerators** as well as denominators.

## 1. Finite combinatorial input

Take all momenta outgoing, negative helicities at $r,s$ and positive elsewhere, and leave all external adjoint indices free. Use the dimensionally reduced ten-dimensional $N=1$ SYM scheme with $D=4-2\epsilon$ loop momenta and four-dimensional external helicities, as in the discussion of [D-dimensional state sums in 1103.3298](https://arxiv.org/pdf/1103.3298). In particular the vector and reduced scalar indices together run over ten components, the scalar multiplicity is $10-D$, and the fermion is adjoint Majorana–Weyl. Use the usual dimensional-reduction metric projections in contractions. Never set the extra loop components to zero.

For specificity here is a coefficient prescription for the entire graph sum. Use the Minkowski action density in Feynman gauge

$$
 -\tfrac14 F^a_{MN}F^{aMN}-\tfrac12(\partial\cdot A^a)^2
 +\tfrac i2\bar\psi^a\Gamma^M(D_M\psi)^a
 -\bar c^a\partial^M(D_Mc)^a ,
$$

where $`D_M=\partial_M+g_0[A_M,\cdot]`$, $`[A,B]^a=f^{abc}A^bB^c`$, $`F_{MN}=\partial_M A_N-\partial_N A_M+g_0[A_M,A_N]`$ and derivatives vanish in reduced directions. Normalize $\operatorname{tr} T^aT^b=\delta^{ab}/2$. Let $`S_j`$ be the integrated field-degree $j$ part. Form the connected amputated contractions with the $n$ labeled vectors of

$$
 \sum_{v+2w=n+2}\frac{(iS_3)^v(iS_4)^w}{v!\,w!}. \tag{1}
$$

Use inverse quadratic propagators $`iS_2''{}^{-1}`$ with the usual Grassmann ordering (equivalently use the antisymmetric quadratic form for real fermions). Keep the contraction signs. Contract external legs with
$`\varepsilon_+^\mu(p;q)=\langle q|\gamma^\mu|p]/(\sqrt2\langle qp\rangle)`$ and
$`\varepsilon_-^\mu(p;q)=[q|\gamma^\mu|p\rangle/(\sqrt2[qp])`$
in a consistent polarization phase convention. Strip the momentum delta. Omit external self energies in the on-shell massless dimensional prescription, and set scaleless loops to zero. Equation (1) counts two loops because $3v+4w=2I+n$ and $I-v-w+1=2$. The factorials use **all contractions** with no additional graph symmetry factor. This specifies coefficients by finite polynomial operations at any $n$, including quartics, ghosts, Yukawa interactions and all color structures.

For each contraction factor off bridges with their propagators and keep their momenta in the polynomial numerator. Wick rotate the two integrations, using Euclidean measure $`d^D l_1 d^D l_2/\pi^D`$ in the formula below. With original $`d^Dl/(2\pi)^D`$ put $`i/(4\pi)^{D/2}`$ per loop outside, and for every loop-dependent scalar denominator $`1/(q^2+i0)`$ put a minus outside and use its Euclidean square inside (mostly minus signature). Continue numerator components by the same rotation. Denote all outside factors by $`C_g`$ and expand the remaining numerator $`N_g(l)`$ in monomials, retaining tensor indices. These instructions also fix conventions if an overall $i$ is stripped from the amplitude.

## 2. Formula

Route each loop line as $`q_i=c_i^t l+r_i`$ with $`c_i`$ a two-column of integers, $`r_i`$ an external momentum sum. Introduce temporary powers $`\nu_i`$ near 1 for the Euclidean denominators, $`\nu=\sum\nu_i`$. Define

$$
 A=\sum_i\alpha_i c_ic_i^t,\quad b=\sum_i\alpha_i c_i r_i,\quad
 U=\det A,\quad H=\operatorname{adj} A,\quad
 F=U\sum_i\alpha_i r_i^2-b^t H b .
$$

Use the on-shell and momentum-conservation relations in **collecting** $F$ before any sector choice. Delete zero monomials. In particular a forest carrying a single lightlike external momentum has zero coefficient. If $F$ vanishes identically the loop scale is scaleless.

For each monomial in $`N_g`$ sum over all partial pairings of its loop slots. For $k$ pairs and $h$ singletons form a polynomial by the replacements

$$
 (l_i^\mu,l_j^\rho)\longmapsto H_{ij}g_D^{\mu\rho}/2,
 \qquad l_i^\mu\longmapsto -(Hb)_i^\mu
$$

in Euclidean conventions, retaining all original tensor contractions. Denote the resulting coefficients by $`P_m=[\alpha^m]P`$. Put

$$
 \lambda=\nu-3D/2-2k-h,\qquad \sigma=D+k-\nu .
$$

For primary index $j$ set $`\alpha_j=1`$. In the remaining log orthant triangulate the common refinement of the minimum-monomial fans of $U,F$, including orthant walls. Use any triangulation into full-dimensional simplicial cones, with primitive ray columns $`v_a`$ assembled as $V$. This is the [geometric sector method](https://arxiv.org/abs/1806.01086). On each cone substitute $`\alpha_i=\prod_a t_a^{V_{ia}}`$ for $i\ne j$. Write $`U=t^u U_*`$, $`F=t^f F_*`$ using componentwise minimum exponents. Define

$$
 z_a=\sum_{i\ne j} V_{ia}(\nu_i+m_i)+u_a\lambda+f_a\sigma .
$$

Choose centers $c,d$ with $`\sup|1-U_*/c|,\sup|1-F_*/d|<1`$ on the cube, with branches as below. Write $`B=1-U_*/c,\ E=1-F_*/d`$. The scalar summand is

$$
 \mathcal S_{jmV}
 =|\det V|\,c^\lambda d^\sigma
 \sum_{p,q\ge0}\frac{(-\lambda)_p(-\sigma)_q}{p!\,q!}
 \sum_\beta [t^\beta]\big(B^p E^q\big)
 \prod_a\frac1{z_a+\beta_a}. \tag{2}
$$

All polynomial coefficient sums here are finite. Our answer for the component is

$$
 \boxed{\displaystyle
 \mathcal A^{(2)}_{n;r,s}
 =\left.\sum_{g\ {\rm in}\ (1)} C_g
 \sum_{\rm monomials,\ pairings}
 \frac{\Gamma(\nu-D-k)}{\prod_i\Gamma(\nu_i)}
 \sum_m P_m\sum_{j,V}\mathcal S_{jmV}
 \right|_{\nu_i\to1}.} \tag{3}
$$

If the bare coupling has been written $`g_0=\mu^\epsilon g`$, (1) already includes its scale power. The MHV superamplitude in the supersymmetric convention follows by multiplying by $`\delta^{(8)}(\sum_i\lambda_i^{\rm spinor}\eta_i)/\langle rs\rangle^4`$. The choice of component does not project the color tensor.

## 3. Derivation and continuation

Schwinger parametrization and completing the two Gaussian squares give the mean $-Hb/U$, covariance $`H g_D/(2U)`$ and factor $`U^{-D/2}\exp(-F/U)`$. On writing the original parameters as a common scale times primary coordinates, each mean is scale independent and each covariance contributes one inverse scale. The scale integration therefore gives $`\Gamma(\nu-D-k)(U/F)^{\nu-D-k}`$. Together with $U^{-D/2-k-h}$ this gives exactly $\lambda,\sigma$. The projective measure is $`\prod_{i\ne j}\alpha_i^{\nu_i+m_i}d\log\alpha_i`$, which proves the $`z_a`$ formula including the Jacobian. Expansion of the two unit powers and integration of monomials now gives (2).

Here are details on defining this calculation in the massless case.

1. Work coefficientwise in $F$ with its **actual support**. Start with positive coefficients and reach the physical values via the lower half-plane for $`-s_T-i0`$, where $`s_T`$ is the Minkowski square flowing across a two-forest. Equivalently rotate all nonzero coefficients from positive absolute values to their prescribed phases in $`(-\pi,0)`$ and take the boundary value. Independent continuation in coefficient space is legitimate because the parametric expression depends on those coefficients polynomially before taking the indicated powers. It does not require that a positive Euclidean on-shell momentum configuration exist. A positive constant term of $`U_*`$ gives the first center by taking its maximum. For $`F_*`$ the coefficients in a common open half-plane and a nonzero constant give, after rotation, $`\Re F_*\ge b>0`$, $`|F_*|\le M`$. Take the rotated center real and larger than $`M^2/(2b)`$ and undo the rotation. Use continued powers. This supplies a geometric series at every interior point of the prescription. The boundary value is taken **after** summation, as usual away from singular thresholds.
2. In an integrable sector the result follows by uniform binomial expansion. Else use meromorphic monomial integration. For any bounded set of exponents subtract a finite Taylor jet at each zero face so the remainder is integrable. Taylor monomials give the factors $`1/(z_a+j)`$, and after clearing these finitely many polar factors the functional is bounded by finitely many cube derivatives. Each such derivative of $B^p E^q$ is bounded by a polynomial in $p,q$ times geometric decay, and the two Pochhammer ratios grow at most polynomially on compact sets. Thus the **grouped** series gives the meromorphic continuation with normally convergent pole-cleared expansion. Separating absolute values inside the polynomial sum need not work.
3. The meromorphic rule agrees with analytic regularization of the graph. One can see this separately for each homogeneous numerator term by first treating the two projective powers of $U,F$ as independent, compensating homogeneity in the sum of line weights. For negative real powers and line weights in the relative interior of the corresponding sum of scaled Newton polytopes the log integrand decays in every nonzero projective direction if this polytope has full dimension. This follows by the strict supporting-hyperplane inequalities. Continue to the displayed powers. If the polytope is lower dimensional there is a free log scaling direction and the two half-line Mellin continuations sum to zero, the scaleless convention. Equivalently use endpoint subtraction directly on the Wick-expanded projective integrand.
4. Combine sectors before removing auxiliary powers. For ordinary dimensional regularization take the continuation at generic $D$ first, canceling spurious poles in the auxiliary powers. A completely specified analytic prescription even with intermediate singular representations is the constant Laurent coefficient along $`\nu_i=1+\delta w_i`$ at fixed $D$, using generic line weights and summing all terms of a graph before extraction. For removable poles this gives exactly evaluation. For example choose successive powers of a positive transcendental as $`w_i`$, so no nonzero integral linear form in the direction vanishes. Expand in $\epsilon$ last. Formula (2) then fixes every Laurent coefficient by Gamma derivatives, powers, logarithms and scalar sums. No regulator-dependent term in a loop numerator was dropped by comparing four-dimensional cuts.

## 4. A six-gluon nonplanar term

Take the cubic theta graph with legs $1,2$ on the first path, $3,4$ on the second, $5,6$ on the third, ordered from the same trivalent end. The three paths cannot all border the outside of a planar drawing. At path $j$ put $`R_{j0}=0`$, $`R_{j1}=-p_{2j-1}`$, $`R_{j2}=-p_{2j-1}-p_{2j}`$. The nine lines have shifts $`R_{ja}`$ and loop vectors $`(1,0),(0,1),(-1,-1)`$ respectively. For $`T_j=\sum_a\alpha_{ja}`$, $`B_j=\sum_a\alpha_{ja} R_{ja}`$ one obtains explicitly

$$
 U=T_1T_2+T_2T_3+T_3T_1,\quad
 H=\begin{pmatrix}T_2+T_3&-T_3\\-T_3&T_1+T_3\end{pmatrix},
 \quad b=(B_1-B_3,B_2-B_3)^t,
$$

$$
 F=U\sum_j\alpha_{j2}(p_{2j-1}+p_{2j})_E^2-b^tHb .
$$

For the scalar numerator the prefactor at unit powers is $`\Gamma(5+2\epsilon)`$ and (2) has exponents $3+3\epsilon,-5-2\epsilon$. For the eight three-vector vertices in (1), use the ordinary cubic momentum tensor from the action at both ends and at the six insertions, contracted down the paths. Each term with $k$ pairs and $h$ singletons instead has $`\Gamma(5+2\epsilon-k)`$ and exponents $3+3\epsilon-2k-h,-5-2\epsilon+k$. The adjoint factor is the contraction of the two end structure constants with the three ordered two-generator adjoint chains with orientations fixed by (1). Thus even the numerator terms on this nonplanar family use the same explicit scalar sums. No planar reconstruction or information from a symbol is required.

Equations (1)–(3) are intended as an analytic series representation. They do not offer a fast six-point implementation, a reduction to uniform-weight special functions, or a numerical comparison with the six-point symbol.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
