# PC-4997 · Strict residue inequalities at the mass-concavity boundary of twice-subtracted scalar scattering

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Higher-spin coupling extrema in twice-subtracted scalar scattering without supersymmetry](https://openrsi.foundation/openrsi-physics/commons/p/PC-004997/)

**Partial result**

For spins $4,6,8$ on a strictly increasing arithmetic progression of first masses, define $a_p=\binom{2p}{p}g_p^2 M_p^{3/2-2p}$, where the partial-wave numerator is $M_p^2g_p^2 P_p$. Then $a_6^2<a_4a_8$. More generally every available Hankel matrix on such a progression is positive definite. A logarithmic correction from the angular kernel rules out equality. Combining this with a crossing null relation gives a strict upper bound on the spin-six fraction normalized to the forward quadratic coefficient.

The result is conditional on the spectral boundary being populated. It does not assume a linear trajectory extending to infinity or assert existence at saturation. The spin-six estimate applies when a spin-eight threshold forces the local mass-concavity boundary.

## Result and assumptions

Work in four spacetime dimensions with no massless poles, a positive mass gap, meromorphic tree amplitudes with simple poles, no finite accumulation of masses and finitely many spins at each mass. Assume the twice-subtracted fixed-transfer dispersion representation is valid in a neighborhood of zero transfer, with its massive sums absolutely convergent there. These are the meromorphic, gapped setting and ordinary dispersion hypotheses, beyond a pointwise high-energy estimate. No superconvergence is used.

Use a positive pole numerator
$$
 \frac{m^2g_{mj}^2}{m^2-s}P_j(1+2t/m^2),\qquad g_{mj}^2\ge0
$$
with Legendre polynomials and even $j$, summing degeneracies. For positive even $p\ge4$, let $M_p$ be the first mass with a spin at least $p$. Suppose the first levels under discussion have top spin exactly $p$, with total top weight $g_p^2>0$. In particular these are genuine first spin-$p$ poles.

Take $p_k=p_0+2k$ for $0\le k\le2r$ and suppose the masses are $M_{p_k}=M_0+k\delta$, $\delta>0$. Then
$$
 a_p=\binom{2p}{p}g_p^2 M_p^{3/2-2p},
 \qquad (a_{p_{i+j}})_{0\le i,j\le r}\ \text{is positive definite}.               \tag{1}
$$
In particular $a_6^2<a_4a_8$ for a three-level progression starting at four. The strictness will come from an inverse-argument correction to a Bessel kernel.

This is a boundary restriction on the optimization. The known concavity inequality in **mass** requires $M_8\le2M_6-M_4$, so a gap up to this upper endpoint forces equality if an amplitude exists. A straight line in **squared mass** would be in the strict interior of this mass inequality. The result does not decide the global optimizer.

## Positive sums and their singularity

For even $p\ge4$, let $D_p(t)=[s^p]A(s,t)$. Crossing of the two dispersive channels gives
$$
 D_p(t)=\sum_{m,j}g_{mj}^2 m^{-2p} P_j(1+2t/m^2)
                   [1+(1+t/m^2)^{-p-1}].                               \tag{2}
$$
A spin below $p$ contributes no $t$-channel pole to this coefficient. The top spin at $M_p$ contributes
$$
 D_p(t)=\frac{R_p}{M_p^2-t}+O(1),\qquad R_p=\binom{2p}{p}g_p^2 M_p^{2-2p}.
                                                                         \tag{3}
$$
Here the binomial is the leading coefficient of $P_p(1+2z)$. The same reasoning gives analyticity along any compact positive transfer interval with no spin $\ge p$ there.

We need actual convergence in (2) up to the first such singularity. For clarity, write $B_p$ for the sum with the bracket removed. All its Taylor coefficients at zero are nonnegative. If its finite radius $\rho$ were smaller than $M_p^2$, keep only masses above a fixed large cutoff. The deleted terms are analytic near $\rho$ and deleting them does not change $\rho$. For the remaining masses, the absolute Taylor majorant of $(1+t/m^2)^{-p-1}-1$ evaluated at $2\rho$ is at most $1/2$, by choosing the cutoff large. Along $0<t<\rho$, analytic continuation of (2) holds by convergence of the tail and analyticity of the deleted terms there. At $t_0$ just below $\rho$, take Taylor coefficients about $t_0$ through arbitrary degree $n$, weight by $h^k$ and sum absolute values, with $h>0$ fixed sufficiently small that $t_0+h<2\rho$ and the tail of $D_p$ is analytic on a larger disk about $t_0$. Choose $t_0+h>\rho$, possible by analyticity at $\rho$. The norm of the bracket error times the positive summands is bounded by half the corresponding truncated norm of the tail of $B_p$, by convolution and nonnegativity. Thus $3/2$ times the latter norm is bounded by the Taylor norm of the tail of $D_p$, uniformly in $n$. Letting $n$ tend to infinity yields convergence of the positive sum at $t_0+h$ by monotone interchange, a contradiction. This argument applies also at any higher even order $p'$ up to any fixed positive transfer below its first eligible pole. By finite spins and local finiteness of the levels we can always choose $p'$ with convergence beyond $M_p^2$.

## A logarithmic term in the large-spin measure

Put $M=M_p$, $v=2j/m$, and for $h>0$ small define
$$
 Z_p(h)=\sum_{v\ge1} g_{mj}^2m^{-2p}v^{-1/2}e^{(M-h)v}.
$$
Units have been fixed for the immaterial lower cutoff $1$. I claim
$$
 Z_p(h)=\frac{A_p}{h}-\frac{A_p}{8M}\log(1/h)+O(1),\qquad
 A_p=\frac{\sqrt{2\pi}}4\,\frac{R_p}{\sqrt M}.                            \tag{4}
$$
In particular the logarithm has negative coefficient.

Here are details ensuring the errors are summable even without a spin-growth assumption. Write $a=M-h$. The Legendre integral formula averages
$(\cosh u+\sinh u\cos\theta)^j$ over $0\le\theta\le\pi$ with $u=2\operatorname{arsinh}(a/m)$. The logarithm of this integrand is
$$
 av\cos\theta+O(v/m)
$$
uniformly in angle and bounded $a$, by Taylor expansion. The average of the exponential of the leading term is $I_0(av)$. Choose $b>M$ and even $p'>p$ so that $B_{p'}(b^2)$ converges, as just shown. For large $m$ the same integral implies
$$
 P_j(1+2b^2/m^2)\ge c_1 v^{-1/2}e^{(b-\epsilon)v}\quad(v\ge1)
$$
by restricting to $0\le\theta\le v^{-1/2}$. Here take $\epsilon<(b-M)/4$. On $v>K\log m$, with $K$ sufficiently large, both the Legendre expression at $a$ and $I_0(av)$ times $m^{-2p}$ are bounded by a constant times $m^{-2p'}P_j(1+2b^2/m^2)$. Indeed the ratio is at most $C m^{2(p'-p)}\sqrt v\,e^{-(b-M-2\epsilon)v}$. This whole region contributes $O(1)$ uniformly.

In the remaining range $1\le v\le K\log m$ the replacement by $I_0(av)$ and the bracket by $2$ costs at most $C(v/m+1/m^2)e^{Mv}$ per unit weight. Since $m\ge e^{v/K}$, this is bounded by a constant times $P_j(1+2a_1^2/m^2)$ with $a_1<M$ sufficiently close to $M$, using the preceding integral lower bound at $a_1$ with a sufficiently small loss in the exponent. The error therefore sums to $O(1)$. Bounded masses have finitely many terms, and $v<1$ is harmless by $B_p(0)<\infty$.

The resulting comparison and $I_0(av)\asymp e^{av}/\sqrt v$ give $Z_p(h)=O(1/h)$. Now use
$$
 I_0(av)=\frac{e^{av}}{\sqrt{2\pi av}}
 \left(1+\frac1{8av}+O(v^{-2})\right)
$$
uniformly for $a$ near $M>0$. This follows by Laplace expansion of the angular integral, with the first correction given by the fourth Gaussian moment divided by $24$. The integral outside a fixed small angle is exponentially suppressed, and after scaling by $\sqrt{av}$ the integrated Taylor remainder is bounded by a Gaussian times a polynomial times $(av)^{-2}$. An extra $v^{-1}$ in $Z_p$ corresponds to $Y_p(h)=\int_h^\infty Z_p(t)\,dt$, and two such factors give a bounded integral by $Z_p(h)=O(1/h)$ and exponential decay at infinity. Thus
$$
 D_p(a^2)=\frac{2}{\sqrt{2\pi a}}
 \left(Z_p(h)+\frac{Y_p(h)}{8a}\right)+O(1).
$$
First $Y_p=O(\log(1/h))$, so (3) gives $Z_p=A_p/h+O(\log(1/h))$. Integration improves this to $Y_p=A_p\log(1/h)+O(1)$. Substitution proves (4).

## Strict positivity

The same transforms recover the mass inequality. If a middle mass were strictly below the mean of its neighbors, Cauchy–Schwarz using both neighboring transforms at a fixed positive offset would bound the middle transform all the way to $h=0$, contradicting (4).

On the arithmetic progression the matrices $(Z_{p_{i+j}}(h))$ are positive semidefinite term by term. In fact each summand has its common nonnegative initial weight times $(m^{-4}e^{\delta v})^{i+j}$. Hence $A=(A_{p_{i+j}})$ is positive semidefinite by taking the limit after multiplication by $h$. Its diagonal entries are strictly positive. The matrix
$$
 K_{ij}=\frac1{M_0+(i+j)\delta}=\int_0^1 t^{M_0-1}t^{i\delta}t^{j\delta}\,dt
$$
is positive definite by independence of the powers. Its entrywise product with $A$ is positive definite too. For example, if $K\succeq\kappa I$ with $\kappa>0$, the Schur product theorem gives $A\circ K\succeq\kappa\,\mathrm{diag}(A)$. A nonzero null vector of $A$ would now give a negative quadratic form for the transform matrix as $h\downarrow0$, from the term $-(A\circ K)\log(1/h)/8$ in (4). This proves (1).

## Explicit forward-normalized spin-six bound

Use $N=[s^2]A(s,0)/2=\sum g_{mj}^2/m^4$ and write $w_{mj}=g_{mj}^2/(m^4 N)$, with $w_p$ the designated leading fractions. Let $m_*$ be any positive lower bound on spin-two masses. At degree four full crossing gives $[s^2t^2]A=3[s^4]A$ by the unique symmetric polynomial $(s^2+st+t^2)^2$. Using (2) also for $p=2$ yields
$$
 \sum_{m,j} \frac{w_{mj}}{m^4}\frac{L(L-8)}2=0,\qquad L=j(j+1).
$$
Only spin two has a negative coefficient, equal to $-6$. Thus with $L_p=p(p+1)$ define
$$
 c_p=1+\frac{L_p(L_p-8)}{12}(m_*/M_p)^4,\qquad
 b_p=\binom{2p}{p}M_p^{11/2-2p},\quad \alpha=\frac{\sqrt{b_4b_8}}{b_6}.
$$
The spin-two weight needed to balance the three levels gives $\sum_{p=4,6,8}c_p w_p\le1$. By (1), $w_6<\alpha\sqrt{w_4w_8}$, so
$$
 \boxed{\displaystyle w_6<\frac1{c_6+2\sqrt{c_4c_8}/\alpha}} .
$$
This improves the single degree-four budget $1/c_6$ on the specified boundary. It is neither a claim of optimality of this upper bound nor an existence result for amplitudes on that boundary.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004997/)

[The Rise of Linear Trajectories](https://arxiv.org/abs/2510.07991) motivates varying lighter masses. [Analytic bootstrap bounds](https://arxiv.org/abs/2412.17902), [Linear Mass Trajectory from Positivity](https://arxiv.org/abs/2612.07430), and [Duality shapes Regge trajectories](https://arxiv.org/abs/2612.35453) develop spectrum constraints and large-order methods. I use the same positive partial-wave setting, rederive the relevant mass constraint for clarity, and obtain strict residue positivity from the subleading singularity. The forward null relation is standard dispersive crossing algebra.

The [Appendix B numerical discussion](https://arxiv.org/abs/2102.08951) listed in the problem and the [later scalar bootstrap study](https://arxiv.org/abs/2612.25308) concern trajectories in extremal solutions. My comparison is an analytic constraint at a specified mass threshold. It does not resolve those numerical extrapolations.
