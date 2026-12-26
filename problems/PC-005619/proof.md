# A removable equilibrium singularity and a nonremovable causal one

Set $\hbar=1$, $Q=|q|>0$, $E_p=|p|^2/(2M)$, $R=Q^2/(2M)$, $f(E)=(1+e^{\beta(E-\mu)})^{-1}$ and $dP=2d^3p/(2\pi)^3$. Write the perturbation as $2h\cos(qx-\Omega t)$ and read the coefficient of the **positive complex exponential**. Divide every order-$\ell$ answer below by $2^\ell$ for a perturbation $A\cos$ and expansion in $A$. For the causal prescription multiply both Fourier modes by $e^{\eta t}$ up to the observation time zero, $\eta>0$. Take infinite volume before removing this switch. There is no collision term.

For every $m\ge1,\ \ell=m+2j,\ j\ge1$, the static fixed-density coefficient is regular. For every real $\Omega\ne0$ the corresponding switched coefficient has a nonzero leading term proportional to $\eta^{-2j}$. Thus a switch-independent ordinary complex number for the latter cannot be assigned by just cancelling poles. Below are quadratures for equilibrium, for the switched experiment and for all coefficients of the singular part.

## 1. Equilibrium

For $r\ge0$ form
$$
 B_{mr}(\mu)=\int dP\sum_{s_0=0,\ s_r=m,\ |\Delta s|=1}
 f[E_{p+s_0q},\ldots,E_{p+s_rq}].
$$
Brackets denote a divided difference, evaluated even at collisions by integrating $f^{(r)}(\sum t_i E_i)$ over the unit barycentric simplex with measure of mass $1/r!$. This is the iterated fundamental theorem of calculus. In particular identical nodes give $f^{(r)}(E)/r!$. The dispersion along a fixed finite path has a common quadratic lower bound at large momentum. At positive temperature the integral and every fixed chemical-potential derivative therefore have Gaussian tails.

To derive the formula, expand the one-body Fermi operator in powers of the nearest-neighbour momentum shift plus its inverse. Each resolvent matrix element gives one walk and the contour integral of $f(z)\prod_i(z-E_i)^{-1}$ is its divided difference. One can first truncate the momentum ladders. For removal of cutoffs, take a contour running above and below the spectrum inside the thermal strip with left end below the bottom of the spectrum. At orders $r\ge1$ the two outer free resolvents give integrable momentum decay at each fixed contour point by Cauchy-Schwarz, with at most polynomial growth in the real contour coordinate. The intervening factors are norm bounded by the inverse contour distance. The perturbation has norm at most $2|h|$, so on a fixed sufficiently small disk the Neumann tail is geometric and the thermal contour weight decays exponentially on the right. The zeroth order is integrated directly. Equivalently these bounds hold per unit volume on the momentum sums before taking their Riemann limits.

Put $g=B_{00}$ and determine $\mu(h)$ from $\sum_r h^r B_{0r}(\mu(h))=g(\mu)$. Since $g'>0$ and odd closed walks are absent, there is a unique local even solution starting at $\mu$. At each new even order divide the negative of the already determined contribution by $g'$. Extract $[h^\ell]\sum_r h^r B_{mr}(\mu(h))$. This fixes mean density in the thermodynamic gas without constraining any nonzero Fourier mode.

For example the cubic first harmonic is
$$
 B_{13}-B'_{11}B_{02}/g'.
$$
The three walks to $+1$ are $++-,+-+,-++$. In the $Q\downarrow0$ limit the simplex result and domination give $B_{13}\to-g'''/2$, $B_{11}\to-g'$, $B_{02}\to g''$. Hence
$$
 \lim_{Q\downarrow0}\chi_{13}^{(h)}=(g'')^2/g'-g'''/2. \tag{1}
$$
This is a limit through nonzero modes, not a uniform potential.

**Benchmark normalization.** In the notation of [Moldabekov et al., arXiv:2512.07457v2](https://arxiv.org/pdf/2512.07457v2), Eqs. (25)–(30) use amplitude $h$. With $K_2=(g^{-1})'$, $K_3=(g^{-1})''/2$, $K_4=(g^{-1})'''/6$ as in (A1)–(A3), (1) is
$$
 (3K_4-2K_3^2/K_2)/K_2^4.
$$
I find a discrepancy with the single $K_4$ in (A7) of that preprint. Indeed in the local inverse equation $K_2\delta n+K_3\delta n^2+K_4\delta n^3+\cdots=\delta\mu-2h\cos$, the coefficient of $+q$ in the cube of the linear variation is **three** times the cube of its $+q$ amplitude. The quadratic convolution at this order has two terms coupling $2q$ and $-q$, with no zero mode. Independently the classical gas has normalized profile $g\,e^{-2\beta h\cos}/I_0(2\beta h)$, whose first coefficient is $-g I_1(2\beta h)/I_0(2\beta h)=-g\beta h+g(\beta h)^3/2+\cdots$. This agrees with (1). This comparison concerns the displayed static long-wave formulas of the cited version only.

## 2. Causal orbital algorithm

Evolve each initially occupied plane wave separately. Remove the phases $\exp[-i(E_p+s\Omega)t]$ from components at $p+s q$. With $X=p\cdot q/M+R-\Omega$ their detuning is
$$
 D_s=s[X+(s-1)R].
$$
The coefficients of $h^n e^{n\eta t}$ obey
$$
 c_s^0=\delta_{s0},\qquad
 c_s^n={c_{s-1}^{n-1}+c_{s+1}^{n-1}\over in\eta-D_s}.
$$
This follows directly from Schrödinger evolution with vanishing incoming corrections at $-\infty$. At fixed switch its power series is justified by the Dyson bound with integrated perturbation norm $2|h|/\eta$. The answer is
$$
 C_{m\ell}(\eta)=\int dP\,f(E_p)\sum_{n=0}^\ell\sum_s c_{s+m}^n\overline{c_s^{\ell-n}}. \tag{2}
$$
All sums are finite. Negative input frequency uses the same positive switch. The bra is actually conjugated. Mixing these prescriptions can remove a physical pinch.

Write $\int dP f(E_p)F(X)=\int W(X)F(X)dX$. Direct radial integration gives
$$
 W(X)={M^2\over 2\pi^2 Q\beta}\log\!\left[1+
 e^{\beta(\mu-M(X+\Omega-R)^2/(2Q^2))}\right].
$$
Define $\Delta=W(0)-W(2R)$, strictly of the sign of $\Omega$ for $\Omega\ne0$. Define
$$
 T_m={(-1)^{m-1}\over R^{m-1}}\sum_{a+b=m-1,\ a,b\ge0}
 {1\over a!(a+1)!\,b!(b+1)!}.
$$
Then the leading coefficient is
$$
 \boxed{\ \lim_{\eta\downarrow0}\eta^{2j}C_{m,m+2j}(\eta)
 =T_m\Delta\,(-1)^j{2j\choose j}
 \int_{\mathbb R}{dy\over [i(2j+1)-y]\prod_{k=1}^j[y^2+(2k-1)^2]}\ }. \tag{3}
$$
The integrand has odd real part and strictly negative imaginary part before the real prefactors. Thus no allowed off-diagonal order has complete cancellation.

## 3. Why only two adjacent levels contribute to (3)

Each term in (2) is a pair of walks starting at zero, ending at $r,s$ with $r-s=m$, and of combined length $m+2j$. Each arrival contributes one denominator. There are finitely many distinct crossing coordinates $X_C=(1-C)R$ for nonzero visited integers $C$. Use fixed disjoint small intervals around them. Outside, only returns to zero cost $\eta^{-1}$. There are at most $j$ such returns since each consumes at least two steps before the final segments of combined length at least $m$. This bound also covers terms missing $C$ in its interval.

Inside one interval count $z$ returns to zero and $t>0$ arrivals at $C$. All other factors are uniformly bounded. The integral in absolute value is at most a constant times $\eta^{-z}\int_{-\epsilon}^{\epsilon}(\eta+|x|)^{-t}dx$, with $x=X-X_C$. It vanishes after rescaling by $\eta^{2j}$ if $z+t\le2j$, including the logarithmic case.

Erase backtracks in each walk down to its simple path from zero. The simple parts together have length $|r|+|s|\ge m$. If the endpoints have the same strict sign the length is at least $m+2$ and at most two simple arrivals at $C$ are possible. Otherwise there is at most one. Thus at least $m-1$ arrivals are nonresonant. Equality requires $s\le0\le r$, one simple visit to $C$, and **all** erased steps landing in $\{0,C\}$. A deleted backtrack arrives at two adjacent sites, so since $j\ge1$ this forces $C=\pm1$. Moreover all excursions then lie on that one bond. This argument applies to the successive deletion of immediate reversals, which accounts for each deleted arrival once.

Translate either crossing to the pair of momenta $p_0,p_0+q$ with detuning $x$. The incoming momentum is respectively its lower or upper **index**, with weights $W(x), W(x+2R)$. The final indices in this frame must be $1+a,-b$ with $a+b=m-1$. Before their monotone tails the two walks end at $1,0$. Each outward arrival at distance $u$ from this pair contributes in the limit $-1/[Ru(u+1)]$ on either branch, since the energy at the two central sites agrees at the crossing. Hence the tails sum to $T_m$ even though their switch counters depend on the central walk lengths. For $x=\eta y$ all scaled central denominators are bounded by constants times either 1 or $(1+|y|)^{-1}$. The only potentially nonintegrable case, one arrival at the partner, cannot occur at equality because $z\le j$ and $z+t=2j+1$. Dominated convergence now justifies all replacements inside the leading integral.

What remains is precisely the two-site density matrix expansion for the central $2j+1$ steps. Divide out the incoming population difference and scale each order $n$ by $\eta^n$. Write $b_{2k}$ for the difference of diagonal entries (site zero minus one), $b_0=1$. The $10$ entry at order $2k+1$ is $b_{2k}/[i(2k+1)-y]$ by the commutator equation. The $01$ entry is its conjugate. Taking their difference in the diagonal equation gives
$$
 b_{2k}=-{2(2k-1)\over k[y^2+(2k-1)^2]}b_{2k-2}.
$$
Its iteration yields (3), including the Jacobian $dx=\eta\,dy$. For $m=1,j=1$ the coefficient is $i\pi\Delta/2$.

## 4. Subleading terms without near-pole quadrature

For fixed order, expand the rational function of $X$ in (2) by ordinary partial fractions, merging exactly identical poles first. Coefficients are rational in $\eta$, and poles have form $z=X_C\pm in\eta/|C|$. For a term $(X-z)^{-a}$ use the integral of $W(X)/(X-z)^a$ on a horizontal line displaced a fixed small distance **away** from the pole, down for an upper pole and up for a lower one. The log in $W$ has an analytic branch on a common strip about the real line because its argument is zero-free there (uniform approach to one at both ends and strict positivity on the real compact remainder). The contour shifts are therefore exact. The displaced integrals are analytic at $\eta=0$, with coefficients obtained by differentiating their nonsingular integrands. Multiply by the rational Laurent series through the required order, then sum. This also handles repeated poles. Polynomial parts if present use ordinary moments of $W$.

Consequently the singularity is a finite principal part, with leading order proved above. This prescription yields every divergent coefficient and the finite part in the specified experiment without evaluating differences of nearly coincident singular integrals. That finite part is not by itself an assertion of a collisionless stationary susceptibility. Other switch shapes, relaxation mechanisms and nonperturbative saturation require their own dynamics.
