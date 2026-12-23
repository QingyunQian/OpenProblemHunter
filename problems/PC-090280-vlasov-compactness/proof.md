# Sharp surface compactness for massive Einstein–Vlasov matter with positive cosmological constant

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

## Theorem

For the class in [PC-90280](https://github.com/OpenRSI-Foundation/physics-commons/issues/2738), at every $`0<\eta<1`$,

$$
 \boxed{\displaystyle C_{\rm EV}(\eta)=\frac{4(2-\eta)}{3(3-\eta)}.}
$$

In fact one may fix **both** $`\Lambda>0`$ and the outer radius $`R_*=\sqrt{\eta/\Lambda}`$ in the approximating sequence. Each member has a regular vacuum centre, a smooth nonnegative unit-rest-mass distribution with finite momentum support, a smooth matter edge, and a Schwarzschild–de Sitter exterior in the static region. Only the limit is singular.

The comparison in Section 1 strengthens the constant barrier in [Andréasson and Böhmer, Theorem 1 and Section 3](https://arxiv.org/pdf/0904.2497). Their Proposition 1 already identifies a shortfall for thin shells under its hypotheses. Here the vacuum at the *current radius* gives the comparison function. Sections 2–4 construct the kinetic sequence independently of any assumption that suitable thin shells exist.

## 1. A moving bound from the regular vacuum

Write the metric as $-e^{2\mu}dt^2+u^{-2}dr^2+r^2d\Omega^2$. Use $\dot{}=r\,d/dr$ and set

$$
 z=\Lambda r^2,\quad x=2m/r+z/3=1-u^2,\quad
 (q,y,b)=8\pi r^2(\rho,p_r,p_T),\qquad D=q-y-2b.
$$

Here $`p_T`$ denotes one tangential pressure. Vlasov matter has $q,y,b,D\ge0$ since the trace defect has integrand $`f/\sqrt{1+|v|^2}`$ in orthonormal spatial momentum $v$. The mass, lapse and radial conservation equations are

$$
 \dot x=q+z-x,\qquad
 \dot\mu=\frac{x+y-z}{2u^2},\qquad
 \dot y=2b-(q+y)\dot\mu,\qquad \dot z=2z.                 \tag{1}
$$

These hold also across vacuum subintervals. For the upper bound it suffices that the mass and scaled radial pressure are locally absolutely continuous away from the regular centre and the equations hold almost everywhere. In particular radial conservation in the weak form gives this regularity for locally integrable stress with a regular metric.

Let

$$
 h=3u+\frac{1+y-z}{u},\qquad
 U=\sqrt{1-z/3},\qquad H=3U+\frac{1-z}{U}=\frac{4-2z}{U}.
$$

Mass positivity gives $`0<u\le U`$. The vacuum solution $m=y=0$ has $h=H$. For general matter substitution of (1) cancels the density term:

$$
 \begin{aligned}
 2u^3\dot h
 &=(-2+3x+y-z)(q+z-x)+2u^2(2b-2z)-(q+y)(x+y-z)\\
 &=2x-3x^2-2(y-z)-(y-z)^2-8zu^2-2Du^2,\\
 \dot h &= F(h,u,z)-D/u,\qquad
 F(h,u,z)=3h-6u+\frac{4-8z-h^2}{2u}.
 \end{aligned}                                                   \tag{2}
$$

Two signs suffice for comparison. For $h\ge H$ and $u\le U$,

$$
 F_h=3-h/u\le -(1-z)/U^2<0,\qquad
 2u^2 F_u=h^2+8z-4-12u^2
 \ge H^2+8z-4-12U^2=\frac{4z}{3-z}\ge0 .
$$

Therefore wherever $`h>H`$, $`\dot h\le F(H,U,z)=\dot H`$. Since $h-H\to0$ at the regular centre, its positive part is identically zero. Equivalently one may integrate the positive-part inequality on $`[\log r_0,\log r]`$ and send $`r_0`$ to zero.

At the surface $y=0$ and $z=\eta$. Thus $3u^2-Hu+1-z\le0$. Its roots are $U$ and $`V=(1-z)/(3U)`$. Consequently

$$
 \frac{2m(R)}R=U^2-u(R)^2\le U^2-V^2
 =\frac{4(2-\eta)}{3(3-\eta)} .                              \tag{3}
$$

The vacuum comparison and the inner edge of the construction below use the same larger root.

## 2. A smooth massive shell and its exact rescaled equations

Fix $\Lambda$ and vary the inner radius $a$ in a small neighborhood of $`R_*`$ with $`0<\Lambda a^2<1`$. Use the time normalization $`\mu(a)=0`$. On $r\le a$ take regular de Sitter vacuum, so $m=0$ and $`e^{2\mu}=(1-\Lambda r^2/3)/(1-\Lambda a^2/3)`$.

Let $w$ be orthonormal radial momentum and $`L=r^2|v_T|^2`$ squared angular momentum. For particles of rest mass **one** the constants along characteristics are $L$ and $E=e^\mu\mathcal E$, where $\mathcal E=\sqrt{1+w^2+L/r^2}$. For $`\epsilon>0`$ set

$$
 L_0=a^2/\epsilon,\qquad E_c^2=1+1/\epsilon,\qquad
 \Phi(t)=\begin{cases}\exp(-1/t)&t>0,\\0&t\le0.\end{cases}
$$

Use the following distribution starting at $a$, through the first shell and into its outer vacuum gap:

$$
 f=\frac{1}{8\pi^2 a^2\sqrt\epsilon}\,
 \Phi(E_c^2-E^2)\ \Phi\!\left(\frac{L-L_0}{a^2}\right).       \tag{4}
$$

On the inner vacuum the same formula vanishes since $e^{2\mu}\ge1$ and $`1+L_0/r^2\ge E_c^2`$. The outer continuation is specified in Section 4. Equation (4) is constant along the geodesic flow on its domain and even in $w$. In particular the current vanishes radially. The orthonormal momentum volume is $\pi r^{-2}\,dw\,dL$ after the tangential angular integration. The energy and radial pressure integrands against this measure are $f\mathcal E$ and $fw^2/\mathcal E$, respectively. These conventions agree with the massive shell formulation of [Andréasson](https://arxiv.org/pdf/gr-qc/0605151).

Introduce the stretched variable $s$ and the available squared radial momentum $G$ at the lower angular cutoff:

$$
 r=ae^{\epsilon s},\qquad T=e^{-2\epsilon s},\qquad
 G=E_c^2 e^{-2\mu}-1-T/\epsilon,\qquad
 e^{2\mu}=\frac{1+\epsilon}{T+\epsilon(1+G)}=:B .
$$

In the integrals put $`l=(L-L_0)/a^2`$ and $`S^2=T+\epsilon(1+w^2+Tl)`$. Then $\mathcal E=S/\sqrt\epsilon$ and $`E_c^2-E^2=B(G-w^2-Tl)`$. With integration over $w\in\mathbb R$, $l\ge0$ set

$$
 \begin{aligned}
 K&=\Phi(B(G-w^2-Tl))\Phi(l),\\
 Q_\epsilon(s,G)&=\int K S\,dw\,dl,\qquad
 Y_\epsilon(s,G)=\int K\,w^2/S\,dw\,dl .
 \end{aligned}
$$

Directly, $`q=Q_\epsilon/\epsilon`$ and $`y=Y_\epsilon`$. Both moments vanish for $G\le0$ and are positive for $`G>0`$. From (1), writing a prime for $d/ds$, the exact initial value problem is

$$
 \begin{aligned}
 u'&=-\frac{Q_\epsilon+\epsilon(z-x)}{2u},\\
 G'&=2T-[T+\epsilon(1+G)]\frac{x+Y_\epsilon-z}{u^2},\\
 x&=1-u^2,\quad z=\Lambda a^2 e^{2\epsilon s},\qquad
 u(0)=\sqrt{1-\Lambda a^2/3},\quad G(0)=0 .
 \end{aligned}                                                    \tag{5}
$$

In particular the unit rest mass is retained for every $`\epsilon>0`$. The two independent Einstein equations solved here suffice: the Vlasov equation gives stress conservation, and the radial Bianchi identity then gives the angular Einstein equation at $`r>0`$. The centre is vacuum.

On any compact set of $`(s,G)`$, for small $\epsilon\ge0$ the integrals are supported in a common bounded rectangle by $`w^2+Tl<G`$. Both $S$ and the denominator of $B$ stay bounded away from zero there. Smoothness and flatness of $\Phi$ at zero give convergence of the moments and their first derivatives by differentiation on that fixed rectangle. Thus the vector fields converge locally in $C^1$ wherever $`u>0`$, including at the two edges $G=0$. This also gives ordinary continuous dependence on $a$.

## 3. The limiting return is finite and transversal

At $\epsilon=0$ put $`z_0=\Lambda a^2`$ and write $`U=\sqrt{1-z_0/3}`$, $`V=(1-z_0)/(3U)`$, $`H=3(U+V)`$. Now $T=B=S=1$ and the moments are functions only of $G$, denoted $Q,Y$. Integration by parts in $w$, using $`\partial_w\Phi(G-w^2-l)=-2w\Phi'(G-w^2-l)`$, gives

$$
 Y'(G)=Q(G)/2 .
$$

Here the prime on $Y$ denotes its argument derivative. The function $Y$ increases strictly from zero to infinity on $`G>0`$. For unboundedness one can take $1\le l\le2$ and $\sqrt G/4\le w\le\sqrt G/2$ at large $G$.

The limiting equations are

$$
 u'=-Q(G)/(2u),\qquad G'=3-(1-z_0+Y(G))/u^2,\qquad (u,G)(0)=(U,0).
$$

They preserve $`3u+(1-z_0+Y(G))/u=H`$, since its derivative is $`G'(u'+Q/(2u))`$. Hence

$$
 Y(G)=3(U-u)(u-V),\qquad G'=6-H/u .                        \tag{6}
$$

Initially $`G'=3(U-V)/U>0`$. While $`G>0`$, $u$ decreases strictly, $`V<u<U`$ and $G$ stays bounded by (6). The limiting trajectory cannot terminate in this region in finite time. If it stayed there forever, $u$ would decrease to a limit smaller than $U$. An interior limit would force $`Q(G)`$ bounded below by a positive constant by (6), which is impossible. At the only remaining limit $V$, $G'$ tends to $`3(V-U)/V<0`$, also impossible for a forever positive $G$. Thus there is a finite first return $`s_*>0`$ to $G=0$, with $`u=V>0`$ and strictly negative $G'$. The solution extends for a short time past it with $`G<0`$.

## 4. Regularity, outer edge and exact radius

Apply continuous dependence to the compact limiting trajectory just described at $`a=R_*`$, extended slightly beyond return. Its $u$ stays strictly positive. For all sufficiently small $`\epsilon>0`$ and all $a$ sufficiently near $`R_*`$, (5) therefore has a first positive zero $`s_\epsilon(a)`$ near $`s_*`$. To see the first-zero assertion, use positive derivative near zero, a positive minimum on the intervening compact subinterval and strictly negative derivative near the return. The same signs persist uniformly. This zero depends continuously on the parameters and converges to $`s_*`$ as $`(\epsilon,a)\to(0,R_*)`$.

The matter support ends at $`R_\epsilon(a)=a\exp(\epsilon s_\epsilon(a))`$. The parameter $a$ here is free. At $`a=R_*`$ this radius is larger than $`R_*`$. At $`a=R_*e^{-\epsilon(s_*+1)}`$ it is smaller for small $\epsilon$. By continuity some $`a_\epsilon`$ between the two choices gives $`R_\epsilon(a_\epsilon)=R_*`$ **exactly**. In particular $`a_\epsilon\to R_*`$, while $\Lambda$ never varies.

On a short open interval immediately beyond the zero, $`G<0`$ and (4) vanishes identically for all momenta. Continue by taking $f=0$ throughout the remaining static exterior, gluing inside that empty interval. This is a local smooth solution of the Vlasov equation everywhere: the two definitions agree on an open overlap. In particular no particles are added if the same energy and angular momentum would again be allowed farther out. No assumption of a single global distribution function of the two integrals on disconnected orbital components is required. The stress vanishes smoothly at both edges. Each member has compact momentum support on its finite matter annulus by the energy cutoff and the positive continuous lapse. There is no central coordinate singularity of the distribution since it is zero in an entire central ball.

In the exterior (1) gives constant $m=M$ and $e^{2\mu}$ proportional to $1-2M/r-\Lambda r^2/3$, with the positive constant absorbed into time normalization. The factor is positive at the matching radius and throughout the connected static exterior up to the cosmological horizon. The vacuum inner ball and (5) give strict positivity throughout the interior. The shell has nonempty interior because $`G>0`$ between the two zeros.

Finally $`u(R_*)\to V=(1-\eta)/(3\sqrt{1-\eta/3})`$. Thus $`2m(R_*)/R_*\to1-\eta/3-V^2`$, exactly (3). This proves sharpness in the required massive kinetic class at each fixed $`0<\eta<1`$.

## Scope

At $\eta\downarrow0$ the expression tends to $8/9$ and at $\eta\uparrow1$ it tends to $2/3$. The proof needs no uniform lower bound on $V$ as $\eta\uparrow1$. The construction concerns a surface supremum, with no assertion about stability or attainment by a smooth member.
