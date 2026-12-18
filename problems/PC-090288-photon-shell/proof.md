# PC-90288 · Photon shells at the Schwarzschild photon sphere limit

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

For [proposal #2741](https://github.com/OpenRSI-Foundation/physics-commons/issues/2741), fix $M_0>0$. I obtain an affirmative answer. More precisely, for **each** $a>3M_0$ there are smooth massless shells with inner radius $a$, outer radius tending to $a$, and
$$
 \sup_{r\ge a}\frac{2m(r)}r\ \longrightarrow\
 1-\frac{1}{9(1-2M_0/a)}.                                    \tag{1}
$$
Taking a diagonal sequence $a\downarrow3M_0$ then gives both requested limits. The qualification $r\ge a$ excludes the horizon and the inner vacuum.

## 1. Kinetic and metric variables

Use $ds_{\rm spacetime}^2=-e^{2\mu}dt^2+u^{-2}dr^2+r^2d\Omega^2$, $u^2=1-2m/r$. For $2M_0<r\le a$ use the vacuum of mass $M_0$ with $e^{2\mu}=(1-2M_0/r)/(1-2M_0/a)$. Thus $u(a)=U=\sqrt{1-2M_0/a}>1/\sqrt3$ and $\mu(a)=0$. One constant normalization of time at infinity is left until the end.

In orthonormal radial momentum $w$ and squared angular momentum $L=r^2|v_T|^2$, the conserved null energy is $E=e^\mu\sqrt{w^2+L/r^2}$. These are the static conventions of [Andréasson](https://arxiv.org/pdf/2102.08170). Put $\phi(t)=\exp(-1/t)$ for $t>0$, zero otherwise. Near the shell take
$$
 f=\frac{\epsilon^{-5/2}}{8\pi^2 a^2}
 \phi\!\left(\frac{1-E}{\epsilon}\right)
 \phi\!\left(\frac{L-a^2}{\epsilon a^2}\right),\qquad \epsilon>0.   \tag{2}
$$
This is nonnegative, bounded at fixed $\epsilon$, smooth and invariant along the null geodesics wherever used. The function $(1-2M_0/r)/r^2$ is strictly decreasing on $r>3M_0$. Thus on $3M_0<r<a$ the minimum energy allowed by $L\ge a^2$ is greater than one. Formula (2) is identically zero there. Glue it to the zero solution towards the horizon in this open gap, leaving the entire inner region empty. One need not populate a second component with the same constants of motion.

## 2. An exact initial value problem with a regular limit

Put
$$
 r=a e^{\epsilon s},\quad T=e^{-2\epsilon s},\quad
 G=(e^{-2\mu}-T)/\epsilon,\quad h=\sqrt{T+\epsilon G}=e^{-\mu}.
$$
In the moments substitute $w=\sqrt\epsilon\,\xi$, $L=a^2(1+\epsilon l)$, and let
$$
 S=\sqrt{T+\epsilon(\xi^2+Tl)},\qquad
 K=\phi\!\left(\frac{G-\xi^2-Tl}{h(h+S)}\right)\phi(l).
$$
Indeed $E=S/h$. Integrating over $\xi\in\mathbb R$, $l\ge0$, define
$$
 D_\epsilon=\int K S\,d\xi\,dl,\qquad
 Y_\epsilon=\int K \xi^2/S\,d\xi\,dl .
$$
The measure in the matter moments is $\pi r^{-2}dw\,dL$. Multiplying (2) by $S$ for the density and by $w^2/S$ for the radial pressure gives $8\pi r^2\rho=D_\epsilon/\epsilon$ and $8\pi r^2p=Y_\epsilon$. There is no radial current by parity. Using $m_r=4\pi r^2\rho$ and $r\mu_r=(1-u^2+8\pi r^2p)/(2u^2)$, we get, with prime denoting $d/ds$,
$$
 \begin{aligned}
 u'&=\frac{\epsilon(1-u^2)-D_\epsilon}{2u},\\
 G'&=2T-(T+\epsilon G)\frac{1-u^2+Y_\epsilon}{u^2},
 \qquad (u,G)(0)=(U,0).
 \end{aligned}                                                       \tag{3}
$$
The angular field equation follows by stress conservation and the contracted Bianchi identity. The same rescaling principle was used for massive shells in [PC-90280](https://github.com/OpenRSI-Foundation/physics-commons/issues/2772) and [PC-90281](https://github.com/OpenRSI-Foundation/physics-commons/issues/2777).

On compact subsets of the variables with $u>0$ and sufficiently small $\epsilon$, $h,S$ stay positive and the integrands vanish unless $\xi^2+Tl<G$. There is a common bounded integration rectangle. Smoothness of $\phi$ through zero gives local $C^1$ convergence of the right sides, including the vacuum edges.

At $\epsilon=0$, $h=S=T=1$. Write $D,Y$ for the limiting moments, now functions only of $G$. By integrating $\partial_\xi K=-2\xi\partial_G K$ by parts,
$$
 dY/dG=D/2,\qquad u'=-D/(2u),\qquad G'=3-(1+Y)/u^2 .
$$
Both moments vanish for $G\le0$ and are positive for $G>0$. The function $Y$ increases to infinity since one can integrate over $1\le l\le2$ and $\sqrt G/4\le\xi\le\sqrt G/2$ for large $G$.

## 3. Exact return, exterior and the full supremum

In the limiting system $3u+(1+Y)/u$ is conserved, by differentiating and using the preceding moment identity. Write $V=1/(3U)<U$. Then
$$
 Y=3(U-u)(u-V),\qquad G'=6-3(U+V)/u.
$$
The initial derivative $3(U-V)/U$ is strictly positive. During the excursion $G>0$, we have $V<u<U$, $u$ strictly decreasing and $G$ bounded by the pressure relation. The orbit can be continued until return since $V>0$. If $G$ remained positive forever, $u$ would have a limit less than $U$. An interior limit would keep $D$ bounded away from zero and force continued decrease. The only remaining possibility $u\to V$ gives $G'\to3(V-U)/V<0$ and so also forces a finite return. Thus $G$ returns transversally at some finite $s_*$ with $u=V$.

Continue a short distance past this return. Continuous dependence on $\epsilon$ on the extended compact interval in (3) gives positive $u$ throughout and a first return at $s_\epsilon\to s_*$ for every sufficiently small $\epsilon>0$. To exclude intervening zeros use positive derivative near the start, strict positivity on the middle compact interval and negative derivative near the end. Therefore $R_\epsilon=a\exp(\epsilon s_\epsilon)$ is a genuine outer edge. The distribution vanishes identically in an open interval immediately after it. Glue to zero there on all farther components. These gluings give a smooth Vlasov solution since the definitions agree on open overlaps. There is a single matter annulus, the momenta are bounded there at fixed $\epsilon$, and the stress joins vacuum smoothly.

On $r\ge R_\epsilon$ the mass is constant, with $2m(R_\epsilon)/R_\epsilon<1$. The exterior is Schwarzschild, static and asymptotically flat after a constant time normalization. In particular the maximum of $2m/r$ in that exterior is at its inner boundary. Inside the shell uniform convergence of $u_\epsilon$ on the extended compact $s$ interval and convergence of $s_\epsilon$ imply
$$
 \min_{0\le s\le s_\epsilon}u_\epsilon(s)\longrightarrow
 \min_{0\le s\le s_*}u(s)=V .
$$
This proves (1) even if a finite-thickness maximum of compactness is attained before the outer edge.

To check confinement directly, every occupied characteristic has $E<1$ and $L>a^2$ in the original time normalization. In both adjoining forbidden intervals the minimum energy at fixed $L$ exceeds this cutoff, so conservation and continuity prevent escape in either direction. On the closed annulus the lapse and $u$ have positive minima for each member. The momentum there stays bounded and away from zero, so the regular geodesic flow continues in both time directions. Matching to zero on the other components requires no reflection law. Under the final constant rescaling of time, both the conserved energy and its cutoff acquire the same positive factor.

For $a_j=(3+1/j)M_0$, choose a thickness parameter small enough that the error in (1) is below $1/j$ and $R_{\epsilon_j}/a_j<1+1/j$. No uniform return estimate as $U\downarrow1/\sqrt3$ is needed. The right side of (1) tends to $2/3$. Every member has an open vacuum gap to the central black hole. The limiting compactness and the required approach from above therefore hold simultaneously.
