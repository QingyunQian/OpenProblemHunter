# PC-5924 · Landau damping writes a continuum of distinguishable currents into a moment-indeterminate tag

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Universal collisionless plasma equilibria and maximum-entropy variational functional](https://openrsi.foundation/openrsi-physics/commons/p/PC-005924/)

**Full solution**

In a gyrotropic magnetized slab I construct uncountably many initial states with identical spatially averaged joint velocity distributions, magnetic-moment-resolved Casimirs, nonlinear electric field and entire histories of all local polynomial velocity moments. Their initially identical detector outputs become pairwise distinct after nonlinear Landau damping. A positive response coefficient and a factorized distance formula classify the stationary outputs, including at fixed Gaussian resolution.

The problem explicitly asks for a specified regime and coarse-graining. This is collisionless phase mixing in an exact electrostatic symmetry sector, without weak collisions or transverse fluctuations. Simultaneous equality of all moments uses a moment-indeterminate perpendicular distribution. I exclude unique entropy prediction from the listed common data in this regime.

## A stable active marginal and a continuum of hidden signs

The outgoing-velocity classification in [#382](https://github.com/OpenRSI-Foundation/physics-commons/issues/382) and the matching of any fixed finite moment order in a persistent BGK wave in [#953](https://github.com/OpenRSI-Foundation/physics-commons/issues/953) leave a distinct dynamical test. Can a decaying nonlinear field create a continuum of different readings starting from the same joint velocity law, even if the full polynomial moment hierarchy agrees forever? Here the answer is yes.

I use a collisionless electrostatic slab, spatially periodic along a uniform nonzero magnetic field, homogeneous across it and gyrotropic in velocity. This is an invariant sector of Vlasov–Poisson with a fixed neutralizing background. Write $x\in\mathbb R/(2\pi\mathbb Z)$, $v=v_\parallel$, $s=|v_\perp|^2/2>0$ and $y=\log s$ in fixed units. Absorb the gyrophase factor into the distribution and let $f$ denote the density in $dx/(2\pi)\,dv\,dy$. The change of measure does not affect transport because $s$ is constant. The equations are
$$
 f_t+v f_x+E f_v=0,\qquad E_x=\int f\,dv\,dy-1,\qquad \langle E\rangle_x=0.
$$
The detector averages over $x$ and convolves independently in $(v,y)$ with centered Gaussians of fixed positive widths. Thus it measures joint velocities at finite parallel and logarithmic perpendicular-energy resolution.

Let $\mu$ be a centered Gaussian density of variance $\sigma^2>1$ and $m$ a standard normal density. Take $0<d<1/2$ and all sufficiently small $a>0$. Use
$$
 f_b(0)=m(y)\mu(v)[1+a\cos x+d\,b(y)\sin x], \tag{1}
$$
where $b$ is odd, one-periodic and bounded by one in absolute value. For comparison fix $|b|$ throughout the family. There are uncountably many smooth choices even with this restriction. Put nonzero smooth bumps on disjoint intervals in $(0,1/2)$ accumulating only at zero, scale the $j$th bump to have derivatives through order $j$ bounded by $2^{-j}$, choose its sign independently, extend oddly and repeat periodically. These are positive plasma preparations since $a+d<1$.

### What agrees, including at later times

For every integer $k\ge0$,
$$
 \int e^{ky}m(y)b(y)\,dy=e^{k^2/2}\int m(z)b(z+k)\,dz=0. \tag{2}
$$
This uses the classical lognormal moment ambiguity. In particular the driving marginal $F=\int f_b\,dy$ starts at $\mu(v)(1+a\cos x)$. It evolves autonomously by the full nonlinear one-dimensional Vlasov–Poisson system. Write $E_a$ for its field and let $H$ solve passive transport in that same field from $\mu(v)\sin x$. Then exactly
$$
 f_b(t)=m(y)[F(t,x,v)+d\,b(y)H(t,x,v)]. \tag{3}
$$
Consequently the following data agree for every member.

* The initial joint velocity law after spatial averaging is $m\mu$.
* At each $s$, the fine-grained level volumes agree initially. Changing a sign at that $s$ amounts to $x\mapsto-x$. The density conversion from $dy$ to $ds$ multiplies all members by the same factor there. All these tagged Casimirs persist under area-preserving $(x,v)$ transport.
* The field history and every local polynomial velocity moment agree for all time. Gyrophase averaging kills odd transverse powers and converts the surviving monomials to constants times $s^k v^j$. Apply (2) to (3). In particular the energies, pressure tensors and flows match.

The tail in $s$ is important. Simultaneous equality of every order would force equality of local distributions in a moment-determinate class.

### The common field generates a strictly nonzero tag current

For the driving marginal, the nonlinear damping result of [Grenier, Nguyen and Rodnianski](https://arxiv.org/pdf/2004.05979) gives
$$
 \|E_a(t)\|_\infty\le C a e^{-ct}. \tag{4}
$$
Here the analytic perturbation has norm $O(a)$. For spatial mode $k\ne0$ the Penrose correction in the closed right half-plane is bounded by $\int_0^\infty t\exp(-\sigma^2k^2t^2/2)\,dt=1/(\sigma^2 k^2)<1$. For the size dependence in (4), use the closing estimate for $\zeta$ in the proof of Proposition 4.3, bounded by a constant times the square root of the initial quadratic generator, and the analytic weight in (2.3) there. Sum the modes after dividing by $|k|$. Only $F$ needs this theorem.

Let $X_a(t;x,v)$ be the position characteristic and
$$
 V_a(x,v)=v+\int_0^\infty E_a(t,X_a(t;x,v))\,dt .
$$
Define measures $P_a,Q_a$ by pushing forward $\mu(v)(1+a\cos x)$ and $\mu(v)\sin x$ in normalized $x$ and Lebesgue $v$ under $V_a$. The second is signed. Both have finite first moment. The quantity detecting the otherwise invisible mode is
$$
 I_a=\int u\,Q_a(du).
$$
I claim
$$
 \lim_{a\downarrow0}\frac{I_a}{a}=\frac12\int_0^\infty L(t)G(t)\,dt
 \ \ge\ \frac{1-\sigma^{-2}}{2(1+\sigma^{-2})^2}\|G\|_{L^2(0,\infty)}^2>0, \tag{5}
$$
where $G(t)=\exp(-\sigma^2t^2/2)$ and
$$
 L=G-K*L,\qquad K(t)=tG(t)
$$
with causal convolution.

Indeed the first variation of $E_a$ is $L(t)\sin x$. Linearizing transport about $\mu$ gives free initial perturbation $\mu(v)\cos(x-vt)$ and the source $-L(r)\sin(x-v(t-r))\mu'(v)$ integrated in $r$. Integrating by parts in $v$ gives the stated Volterra equation via Poisson. For clarity, the linearization on any fixed finite time interval follows also by writing $h_a=(F-\mu)/a$. It obeys transport with field $E_a$ and source $-(E_a/a)\mu'$. Subtract the linear solution $h_0$, retaining $E_a\partial_v$ on the left. The source difference is the field of $h_a-h_0$ times $-\mu'$ and $-E_a\partial_v h_0$. The field of the difference is bounded in supremum by a constant times its phase-space $L^1$ norm by one-dimensional Poisson inversion. Since $\|\partial_v h_0\|_1$ is bounded on compact times, transport and Gronwall give $\|h_a-h_0\|_1=O_T(a)$ and uniform field convergence after rescaling.

In $I_a$ the initial $v$ term integrates to zero. Use (4) to pass to the limit in the time integral divided by $a$, with $X_a\to x+vt$ at each fixed time. Averaging $\sin x\sin(x+vt)$ gives $\cos(vt)/2$. Integration against $\mu$ proves the equality in (5). Young's inequality gives $\|K*\|_{2\to2}\le\sigma^{-2}<1$. Hence $L\in L^2$, $\int LG\ge(1-\sigma^{-2})\|L\|_2^2$ and $\|G\|_2\le(1+\sigma^{-2})\|L\|_2$. This proves (5) for the nonlinear problem without a large-time linear approximation at fixed $a$.

### Stationary classes and entropy

The limiting spatially averaged joint law before blur is
$$
 m(y)\,dy\,[P_a(du)+d\,b(y)Q_a(du)] . \tag{6}
$$
This follows directly from characteristics and (4). After Gaussian convolution convergence is in total variation by the $L^1$ translation bound on the Gaussian and the uniform tail bound on the impulse. The unblurred limit, extended homogeneously in space, is stationary with zero field. Denote the Gaussian kernels by $g_v,g_y$. The distance between limiting detector laws is exactly
$$
 \frac d2\,\|g_y*[m(b-b')]\|_1\,\|g_v*Q_a\|_1. \tag{7}
$$
The last factor is strictly positive by (5), since centered convolution preserves the first moment. The first vanishes precisely when the signs agree almost everywhere, by injectivity of Gaussian convolution on finite measures. Thus *every* sign choice is distinguishable from every other at the limit. For example the conditional parallel first-moment density after blur is $d I_a\,g_y*(mb)$, because reflection $(x,v)\mapsto(-x,-v)$ makes $P_a$ even and $Q_a$ odd. At $a=0$ all this information vanishes. The transient field creates the signal.

This also identifies the failure of a universal entropy prescription. No unique maximizer determined by the common data listed above, even including all the tagged Casimirs, can predict (6) or the blurred readings. In particular on the detector densities $p$ the Boltzmann entropy $-\int p\log p\,du\,dy$ is finite by boundedness and finite second moments. The choices $b$ and $-b$ have equal entropy by $u$ reflection, yet strictly positive distance. A surviving datum sufficient in this family is the initial sine quadrature conditional on $y$, equal to $d b(y)/2$. Equations (5)–(7) test its predictive power directly. There is no need to assume a maximum-entropy closure with the outgoing distribution itself imposed as a constraint.

The construction concerns collisionless phase mixing along the field. It makes no prediction for turbulent Casimir breaking, transverse instabilities or the later collisional epoch.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005924/)

[Official PC-005924](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/296.json) · [Damböck #382](https://github.com/OpenRSI-Foundation/physics-commons/issues/382) · [Titov #953](https://github.com/OpenRSI-Foundation/physics-commons/issues/953) · [Grenier, Nguyen and Rodnianski, Theorem 1.1, §4.4](https://arxiv.org/pdf/2004.05979) · [Durrett, lognormal moment example](https://sites.math.duke.edu/~rtd/PTE/PTE5_011119.pdf#page=148) · [Helander on magnetic-moment constraints](https://arxiv.org/abs/1706.05219) · [Heyde on lognormal moment indeterminacy](https://academic.oup.com/jrsssb/article/25/2/392/7035281)

## Prior work on this problem

Damböck (#382) classifies measures after integrable damping and Titov (#953) matches any prescribed finite set of moment orders in a stationary trapping wave. Here a common time-dependent field near a Penrose-stable Maxwellian produces the separation from zero, with all polynomial orders matched simultaneously. I use the nonlinear damping estimates of Grenier, Nguyen and Rodnianski and the classical lognormal moment ambiguity.
