# PC-7539 | A rolling model with nonunique tunneling data

We find a continuous family obeying the stated wave conditions for one fixed nonconstant potential and construct an outgoing positive-lapse integral with an explicit prescription at zero size.

## Exact reduction

Set $q=a^2$, $\varphi=\sqrt{2/3}\,\phi$ in Planck units, $V=3\lambda\cosh\varphi$, $`\lambda>0`$. The potential has a positive minimum and exponential wings of slope squared $2/3$. With physical lapse $N/a$ and $X=q\cosh\varphi,\ Y=q\sinh\varphi$ the closed Friedmann action, up to a constant, is

$$
 \int [(-\dot X^2+\dot Y^2)/(4N)+N(1-\lambda X)]dt.
$$

Indeed $-dX^2+dY^2=-dq^2+q^2d\varphi^2$. Absorb the overall action constant in $\hbar$ and use flat kinetic ordering and units giving
$`H=\partial_X^2-\partial_Y^2+\lambda X-1`$. The physical wedge is $`X>|Y|`$. This is the soluble scalar reduction used in [the no-boundary literature](https://arxiv.org/abs/2112.07986). Both original fields are dynamical.

Write $`z_k=(\lambda X+k^2-1)/\lambda^{2/3}`$,
$`L_k=\operatorname{Ai}(-z_k)`$ and $`R_k=\operatorname{Bi}(-z_k)-i\operatorname{Ai}(-z_k)`$. For **any** smooth compactly supported $f$, $`\int f(k)e^{ikY}R_k(X)\,dk`$ solves the constraint and is bounded on the closed wedge. Only the expanding phase $`-2z_k^{3/2}/3-\pi/4`$ occurs at infinity since $`p_X<0`$ gives $`\dot X=-2Np_X>0`$. The amplitude is $`O(X^{-1/4})`$ uniformly for bounded $k$. At fixed finite $\varphi$ the large-$`q`$ phase derivative is negative. For $`|Y|`$ comparable to large $X$, repeated integration by parts suppresses the packet since the $k$ phase derivative is $`Y+O(\sqrt X)`$. Distinct packets are independent by analyticity in $Y$ and Fourier uniqueness at fixed $X$. Even imposing reflection symmetry leaves infinitely many choices. Boundedness and outgoing asymptotics alone cannot normalize away the difference.

## A boundary prescription independent of the unknown solution

Choose $`h\in C_c^\infty((u_0,u_1))`$, $`0<u_0<u_1`$, and set

$$
 J=h'(X)\delta(Y-X),\qquad
 \Psi_h=i\lim_{\epsilon\downarrow0}\int_0^\infty dN\,e^{-\epsilon N}e^{-iNH}J.
$$

This is a zero-three-volume source since $X^2-Y^2=q^2=0$. At $q=\delta$ approach it with $`\varphi=\operatorname{arcosh}(X/\delta)`$ and $Y=\sqrt{X^2-\delta^2}$. Diverging initial scalar values with finite $q\cosh\varphi$ are explicitly admitted. Use the full real $X,Y$ Fresnel contours at intermediate slices. Gaussian integration over canonical momenta gives the displayed action. This analytically extends the quadratic model outside the wedge, allowing complex original fields. The lapse is positive real with Abel damping.

The integral is $`(H-i0)^{-1}J`$. In Fourier variable $k$ its Green kernel is

$$
 L_k(\min(X,t))R_k(\max(X,t))/W,\qquad W=-\lambda^{1/3}/\pi .
$$

The left solution decays at negative infinity, the right one is selected by $-i0$, and the derivative jump is one. Inside the open wedge $J=0$. At $`X>u_1`$ the outgoing weight is

$$
 f_h(k)=\int h'(t)e^{-ikt}L_k(t)\,dt/(2\pi W).
$$

It is generically nonzero, already at $k=0$ if $h$ is a positive bump where $`L_0'`$ has fixed sign.

## Checking regularity at a characteristic source

At $`K=|k|\gg1`$ on compact $X,t$ intervals the kernel is a constant times $`K^{-1}e^{-iK|X-t|}`$ plus a reflected term proportional to $`K^{-1}e^{-i(2\theta_K+K(X+t))}`$, up to uniform $`O(K^{-2})`$. This follows by expanding the Airy phases, with $`\theta_K`$ independent of both positions. In the reflected term integrated against $`h'(t)e^{-ikt}`$ the potentially nonoscillatory integral vanishes by $\int h'=0$. Split the direct term at $t=X$. For $k=K$ the nonoscillatory coefficient is $`h(X)e^{-iKX}`$ and for $k=-K$ it is $`-h(X)e^{iKX}`$. The other halves gain an inverse power by integration by parts. Fourier inversion leaves a multiple of
$`h(X)\int_1^\infty\sin(K(Y-X))dK/K`$, uniformly bounded up to the edge with one-sided limits. A point source would lack this cancellation.

For $`X>u_1`$, the same cancellation in the left Airy wave gives $`f_h(k)=O(K^{-3/2})`$. Hence the field is bounded, decays at least as $X^{-1/4}$ and is outgoing in the asymptotic mode sense, with square-integrable outgoing weight. Interference currents need not have a fixed pointwise sign.

See [Vilenkin and Yamada](https://arxiv.org/abs/1808.02032) and [the backreaction analysis](https://arxiv.org/abs/1812.08084). The zero-size edge distribution and configuration contour are extra data. A prescription restricted to finite initial scalar and real metrics throughout, or a general-potential result, remains open.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
