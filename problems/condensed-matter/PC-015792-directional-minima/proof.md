# Two different directional minimizers, with a uniform alloy comparison

**Partial result.** The optima are specific to period eight. The springs are chosen by k² = w/c to realize prescribed leading transport weights. Amorphous materials, Slack and Cahill comparisons, unrestricted periods and aperiodic order are outside the result. For longer equimolar rings of N planes with h unlike interfaces the leading in-plane value is 1/2 + h/(4N). The two-block stack A⁸B⁸ gives 17/32, already below the period-eight optimum, and grouped stacks approach 1/2 at leading order.

[PC-15792](https://openrsi.foundation/openrsi-physics/commons/p/PC-015792/) allows fixing the pair, temperature, direction and bonding class. Here is an exactly bounded example using two explicitly specified **model materials** and a substitutional alloy benchmark. All scattering parameters, including those for the alloy, are fixed in advance. We use the [self-consistent phonon reservoir model](https://arxiv.org/abs/math-ph/0307035). For context on period optima and interface design see [Simkin and Mahan](https://arxiv.org/abs/cond-mat/9907368) and [the molecular-dynamics comparison](https://www.nature.com/articles/srep14116). Our bounds are for the specified classical model, without claiming a universal floor.

## 1. Materials and result

The spring assignment is an inverse design choice. At leading order each interface enters with its prescribed weight because the coefficient $c$ multiplying $k^2$ cancels. For grouped equimolar periods there are just two unlike interfaces irrespective of the period. Thus the interface contribution per plane falls as $1/(2N)$. This comparison of leading terms does not exchange an infinite-period limit with the exact finite-coupling optimization.

On the simple cubic lattice use unit spacing, mass, damping, Boltzmann constant and reference temperature. Each unit cell has one scalar displacement against a rigid host. Materials A and B have on-site stiffness $a=1,2$, respectively. The potential is
$$
 \tfrac12\sum_i a_i q_i^2 +\tfrac\epsilon2\sum_{\langle ij\rangle} k_{ij}(q_i-q_j)^2 ,
 \qquad 0<\epsilon\le 10^{-10}.
$$
Take $10^{-10}$ for a definite instance. The small parameter allows a rigorous ranking even with all repeated scattering. Use the following anisotropic bond law for *every* configuration. Let $s_i$ count unlike neighbors among the two vertical neighbors of $i$. Put $c_{ij}=2/[(a_i-a_j)^2+2(a_i+a_j)]$. Use positive springs with
$$
 k_{ij}^2 = w_{ij}/c_{ij},\qquad
 w_{ij}=\begin{cases}
 1/2 &\text{vertical, like},\\
 1/4 &\text{vertical, unlike},\\
 (1+(s_i+s_j)/8)/2 &\text{horizontal}.
 \end{cases}
$$
Thus vertical unlike interfaces soften and in-plane bonds stiffen near a change of material. These are actual force constants in a harmonic problem. The $w$ will arise as leading transport coefficients, with a bound on the residual.

Use (001) planes of pure material. Allow all eight-plane words repeated periodically, four A and four B, with shorter fundamental periods allowed. Interfaces are flat, bonded, dislocation-free and unmixed. Compare to an equimolar random substitutional crystal with the identical local law. Define effective conductivity by linear response of the self-consistent bulk to a unit temperature gradient with periodic corrector, as derived below. Write $K=\kappa/\epsilon^2$ in these lattice units. Then
$$
 \begin{aligned}
 K_{\perp,\min}&=K_z(ABABABAB)\in(0.249,0.251),\\
 K_{\parallel,\min}&=K_x(AAAABBBB)=K_y(AAAABBBB)\in(0.5615,0.5635).
 \end{aligned}
$$
The minimizing words are unique up to translation. Equation (2) gives their exact values by a convergent integral and a finite quadratic minimization. The corresponding alloy lower limits exceed $0.33$ and $0.60$. Thus **both** directional minima can be below alloy, for the same pair, with different interface densities.

## 2. Exact transport functional

Let $A=\operatorname{diag}(a_i)$, $L$ the weighted Laplacian of $k$ and $V=A+\epsilon L$. At site $i$ the equation is
$$
 \ddot q_i+\dot q_i+(Vq)_i=\sqrt{2T_i}\,\eta_i
$$
with independent unit white noises. All normal frequencies are bounded away from zero and infinity. Put
$$
 G(\omega)=(V-\omega^2+i\omega)^{-1},\qquad
 W_{ij}=2\int_{\mathbb R} \omega^2|G_{ij}(\omega)|^2 \frac{d\omega}{2\pi}.       \tag{1}
$$
Fourier response gives $\langle\dot q_i^2\rangle=\sum_j W_{ij}T_j$. The weights are symmetric, nonnegative and have row sums one by equipartition at uniform temperature (diagonalize $V$ and use the damped oscillator Gibbs covariance). The bath input power is $T_i-\langle\dot q_i^2\rangle$, so the exact net exchange law is $\sum_j W_{ij}(T_i-T_j)$. It includes coherent propagation over arbitrarily many sites.

For a periodic word or periodized alloy with cell $U$ and direction $e$, define
$$
 K_e=\min_{b\ {\rm periodic}}\frac1{2|U|}\sum_{i\in U}\sum_{j\in\mathbb Z^3}
 \frac{W_{ij}}{\epsilon^2} [e\cdot(j-i)+b_j-b_i]^2 .                \tag{2}
$$
Use periodic lifts, including different images of the same site. The coefficients are those of the infinite periodic crystal. For explicit evaluation one can Fourier transform the cell translations in (1), invert the finite cell matrix with Bloch phases, and take its Fourier coefficients. The integrals and sums converge by Section 3. The positive nearest-neighbor weights proved below make the finite system unique modulo constants.

Indeed the first variation is the self-consistency condition at each inequivalent site for the formal affine temperature derivative $e\cdot i+b_i$. Only a derivative at equilibrium is used. Pairing the symmetric fluxes with displacement gives the mean current opposite the gradient. The $b$ contribution to this pairing vanishes by the same self-consistency equations, giving (2). Equivalently a pair separated by $j-i$ contributes its exchange to each separating cut, so its spatially averaged transport is its flux times the displacement. This also follows from steady energy conservation by turning on one bath at a time. Its power exits at the other sites in proportions (1). The summed oriented bond currents equal the first spatial moment of this source minus sink distribution by summation by parts, justified by spatial decay. Superpose the responses for the gradient, or take the derivative at zero wave number. This uses effective bulk conductivity, excluding boundary contact resistances.

## 3. A uniform error certificate

Write $d_i=a_i-\omega^2+i\omega$, $D=\operatorname{diag}(d_i)$. For real frequency $|1/d_i|\le2$, $k_{ij}\le2$, and the maximum absolute row sum of $L$ is at most 24. In
$$
 G=D^{-1}\sum_{r\ge0}(-\epsilon L D^{-1})^r
$$
the term of order $r$ has row sum in absolute value at most $|d_i|^{-1}(48\epsilon)^r$ and reaches only lattice distances at most $r$. In an off-diagonal entry the first term is $\epsilon k_{ij}/(d_i d_j)$ on neighbors and zero otherwise.

The squared first term in (1) integrates to $\epsilon^2 k_{ij}^2 c_{ij}$. Here is a way to evaluate the integral. Couple just two oscillators of stiffness $a,b$ by off-diagonal $-v$ and keep the diagonal fixed. Set $X=\langle q_1q_2\rangle$, $Y=\langle p_1p_2\rangle$, $Z=\langle p_1q_2\rangle=-\langle q_1p_2\rangle$, with $p=\dot q$. To first order the stationary moment equations give
$$
 aX+Z-Y=vT_2/b,\qquad bX-Z-Y=vT_1/a,\qquad 2Y=(a-b)Z.
$$
They yield $Z=v c_{12}(T_2-T_1)$ to this order. Power from site 2 to site 1 is $v Z$, proving the integral. Corrections to diagonal stiffness affect only higher orders of the off-diagonal weight.

Put $t=48\epsilon$, $u=\sum_{r\ge2}rt^r=t^2(2-t)/(1-t)^2$. For $\ell_{ij}=|i-j|_1$, the weighted absolute row sums (one factor $\ell$) of the first term and remainder are bounded respectively by $t/|d_i|$ and $u/|d_i|$. The absolute difference of squared moduli is bounded by twice the product plus the squared error. Sum with weight $\ell^2$, bound products by products of weighted row sums and integrate, using $2\int \omega^2 |d_i|^{-2}d\omega/(2\pi)=1$. Thus, taking $w=0$ off the neighbor edges,
$$
 \sum_{j\ne i}\ell_{ij}^2 |W_{ij}/\epsilon^2-w_{ij}|
 \le \delta=(2tu+u^2)/\epsilon^2 < 1/20000.                      \tag{3}
$$
The power series after division is increasing. The rational check uses the largest allowed coupling. In particular every neighbor weight is at least $(1-4\delta)w_{ij}$ in scaled units.

## 4. Optimizing and comparing

For the nearest-neighbor $w$ problem denote the minimum by $K_e^0$. If $h$ of the eight vertical transitions are unlike (including the wrap), the series and parallel laws give
$$
 K_z^0=1/(2+h/4),\qquad K_x^0=K_y^0=1/2+h/32 .
$$
Indeed every column is identical. The optimum vertical increment across a bond is $K_z^0/w$, giving constant flux and mean increment one. Horizontally use zero corrector since opposite bonds agree. These choices satisfy the Euler equations, so the two formulas are exact for $w$. All nearest increments have magnitude at most 2, hence any pair has temperature difference at most $2\ell_{ij}$. Dropping all longer links gives the lower bound below, and inserting this trial field into (3) gives the upper bound
$$
              (1-4\delta)K_e^0\le K_e\le K_e^0+2\delta.
$$
The intervals are disjoint for $h=2,4,6,8$. The last and first cases respectively attain the minima stated above.

For the alloy take cubic periodic samples growing in all directions with equimolar independent assignments, or uniform exact half compositions. Even a lower limit suffices for the comparison. In each sample retain only the positive-direction bonds in a given axis and apply weighted Cauchy–Schwarz to their increments, whose average is one. This gives $K_e\ge(1-4\delta)/\langle 1/w_e\rangle$. In the random limit the mean reciprocal in the vertical direction is 3. Horizontally the four unlike indicators at the ends conditionally on the two central types are independent fair bits. Hence the reciprocal mean is
$$
               \sum_{j=0}^4 {4\choose j}2^{-4}\frac{2}{1+j/8}.
$$
These local empirical means converge almost surely. Their variances are $O(1/|U|)$ by finite dependence, or by sampling finitely many distinct sites without replacement with $O(1/|U|)$ errors at exact composition. Sum over integer cube side lengths and use Chebyshev and Borel–Cantelli. The stated alloy bounds follow. The proof also supplies a deterministic sufficient condition for any periodized alloy using its observed reciprocal means.

The small-coupling threshold is conservative. Neither the ranking nor the numerical units are extrapolated to stronger springs. The inverted ordering is possible because a change of plane material suppresses vertical transmission and improves horizontal transport. The benchmark here is the same-model bulk alloy. An acoustic Debye minimum would require different microscopic input for these pinned oscillators.
