# An inward displacement of the regular cap fold and conditional Airy transport

## Revised result

The fold coefficient is determined by a scalar Jacobi solution. The Ai connection assumes a single complex lateral AdS thimble. Continuation of the real Bi cycle retains a second saddle. Neither the transverse functional determinant nor a global gravitational cycle is determined.

### Boundary problem and choice of cycle

Use Euclidean $ds^2=N^2dt^2+a^2d\Omega_3^2$, $0\le t\le1$, constant complex proper lapse after fixing $\dot N=0$. Including the final Dirichlet Gibbons–Hawking term gives the action

$$
2\pi^2\int_0^1[-3a\dot a^2/N-3Na+a^3\dot\phi^2/(2N)+Na^3 V]dt .
$$

Fix $a_f,\phi_f$. At the regular cap $a=0$, $\dot a/N=1$, $\dot\phi/N=0$. The momenta $-12\pi^2 a\dot a/N,2\pi^2 a^3\dot\phi/N$ vanish there. For initial momentum data add the initial Legendre term $p_a(0)a(0)+p_\phi(0)\phi(0)$, zero here. Lapse variation gives the constraint below.

For the integral take only a reduced analytic cubic phase with regular nonzero amplitude or a finite-dimensional analytic Morse splitting with uniformly invertible transverse Hessian. Assume fixed cubic decay sectors, no other saddle or singularity crossing and uniform integrable decay on the ends. Local analyticity of $U$ cannot supply these global assumptions or invertibility of a functional Hessian.

Write $z_0$ for the negative-potential argument of [Lehners, eqs. (21)–(22)](https://arxiv.org/abs/2105.12075), $z$ for the positive-potential argument and $\omega=e^{2\pi i/3}$. On the upper path $\arg\Lambda:\pi\to0$, $z_0\to\omega z$. A single sheet of the real Bi choice continues to

$$
\mathrm{Bi}(\omega z)=e^{-i\pi/6}\mathrm{Ai}(z)+e^{i\pi/6}\mathrm{Ai}(\omega^{-1}z).
$$

Choose instead $\mathrm{Bi}(z_0)-i\mathrm{Ai}(z_0)=2e^{-i\pi/6}\mathrm{Ai}(\omega^{-1}z_0)$, giving pure Ai after transport. On the lower path conjugate everything. Both identities follow by matching values and derivatives at zero in the Airy ODE. The initial lateral contour is complex and differs from the real regular AdS prescription. The growing large-cap term survives continuous single-branch transport of Bi.

Here is a local semiclassical continuation theorem. It supplies a family, a region of final data and the connection rule there. It concerns the pair connected to the small and large spherical caps. Its application to a functional integral would require a separate transverse analysis. I specify what is needed to identify it with the whole answer.

Use $8\pi G=1$ and take $V=\lambda U$, with $U$ real analytic near zero,
$U=3+\nu\phi^2/2+O(\phi^3)$, $0<\nu<9/4$. Higher Taylor coefficients need no tuning. Continue $\lambda$; write $X=\lambda a_f^2$, $h=\phi_f$. Consider bounded $X$ along the regular AdS small-cap sheet from a finite negative point towards zero, round zero, and then out along the subcritical interval to a neighborhood of 1. The bypass and any lateral Stokes prescription are fixed before perturbation. The following assertions hold for sufficiently small $|h|$ on compact such paths. Analytic saddle positions refer to a local sheet, with winding caps excluded.

## Shooting map and discriminant

Use Euclidean proper distance $\rho$, $w=\sqrt\lambda\,\rho$, $A=\sqrt\lambda\,a$. The regular initial conditions are $(A,A',\phi,\phi')=(0,1,c,0)$. The equations are

$$
 A''=-A(\phi'^2+U)/3,\quad (A^3\phi')'=A^3 U_\phi,\qquad
 A'^2=1+A^2(\phi'^2/2-U)/3 .
$$

The last equation is preserved by the first two. Regular shooting is analytic in $c,w$. Locally this follows by integrating the first two equations with $A/w$ close to 1. The apparent inverse cube in $\phi'$ cancels against an integral of order $w^4$; the resulting integral map for $A/w,\phi,\phi'$ is a contraction on a sufficiently short disk with bounded derivatives of $U$. Continue by ordinary analytic dependence away from further zeros of $A$.

At $c=0$, $A=\sin w$ and the scalar Jacobi field is

$$
 f=\partial_c\phi={}_2F_1(\Delta_+,\Delta_-;2;\sin^2(w/2)),\quad
 \Delta_\pm=3/2\pm\sqrt{9/4-\nu}.
$$

Substitution gives $f''+3\cot w\, f'=\nu f$, $f(0)=1$. It is positive up to and just beyond the equator by integrating $(\sin^3 w f')'$. On $w=i y$ the hypergeometric argument is negative and the Euler integral with exponent parameter $\Delta_-\in(0,2)$ has positive integrand. There is therefore a thin continuation corridor free of scalar Dirichlet zero modes, including an arbitrarily small bypass near zero. These positivity tests matter because a fold of the radius alone need not be a fold of the joint projection.

Eliminate $c=h/f(w)+O(h^2)$ and set $B(w,h)=A(w,c(w,h))^2$. Away from the equator and origin the unperturbed small-cap derivative $\sin(2w)$ is nonzero on the indicated axis segments. At the origin use $w^2$ as coordinate. At the equator $B_w=0,\ B_{ww}=-2$ when $h=0$. There is one simple critical point $w_c=\pi/2+O(h^2)$ nearby. At that point **the derivative at fixed initial scalar** $A'$ is only $O(h^2)$, since $A_c=O(h)$ and $c_w=O(h)$. Hence its square contributes no quadratic term to the constraint. This gives the displaced caustic

$$
 \boxed{X_c(h)=1-\frac{\nu-[f'(\pi/2)/f(\pi/2)]^2}{6}\,h^2+O(h^3).}
$$

The displacement is strictly inward. The logarithmic derivative $y=f'/f$ is positive and satisfies $y'=\nu-y^2-3\cot w\,y$. Comparison with $\sqrt\nu\tanh(\sqrt\nu w)$ gives $y(\pi/2)<\sqrt\nu$. In particular replacing $V$ by its final value alone would give the wrong coefficient.

## Which saddles are counted

For $D=X_c(h)-X$ the two solutions split as $w_c\pm k(h)\sqrt D+O(D)$ with $k(0)=1$. They are real on the near subcritical side and a conjugate pair on the supercritical side for real data. Their on-shell exponent difference, with $\hbar$ removed, has the form $D^{3/2}g(D,h)$ with $g(0,0)\ne0$ for fixed nonzero $\lambda$. Indeed the derivative of the action in $X$ at fixed $h$ is a nonzero multiple of $A'$ near the equator by the gravitational boundary momentum. Its splitting is proportional to $\sqrt D$ with nonzero coefficient since $A''=-1$ at the unperturbed fold. Integrate from coalescence. This argument keeps the scalar boundary term fixed.

In a gauge-fixed saddle integral with invertible transverse Hessian and regular nonzero measure, integrate out the transverse variables locally. The remaining phase has a simple fold (one null direction, two distinct critical points splitting as above). In Airy coordinates its variable part is $s^3/3-\xi s$, with $(4/3)\xi^{3/2}$ the exponent difference, $\xi$ real positive for $D>0$ at positive potential. This normal form follows by centering the cubic and matching the two critical values; the analytic coordinate extends at each simple stationary point by taking the square root of the phase difference there. At coalescence the cubic root is regular. Stokes rays satisfy $\arg\xi=0,\pm2\pi/3$; equal-magnitude rays have $\arg\xi=\pi,\pm\pi/3$. For simultaneous continuation of $\lambda$ its phase in $g$ must be retained.

Take the single complex contour specified above. Deform this **cycle** in $h$ with fixed decay ends, without crossing a distant saddle connection, singularity or determinant zero. Its local coefficients are unchanged by homotopy in each lateral chamber. Explicitly the path joins the two cubic decay sectors about $\arg s=-\pi/3,+\pi/3$. For $\xi>0$ it descends through $+\sqrt\xi$ only (small cap, smaller exponential after removing the common factor). At $\xi<0$ both saddles occur. With common amplitude frozen at the fold their combination is proportional to
$|\xi|^{-1/4}\sin(2|\xi|^{3/2}/(3\hbar)+\pi/4)$
outside the $O(\hbar^{2/3})$ layer. For general prefactors use their respective saddle values, or retain the Airy integral inside the layer. The other lateral connections follow by rotating the cubic coordinate by $2\pi/3$ and using that the sum of the three cyclically oriented sector-to-sector paths is zero. Thus one adds or subtracts the adjacent cycle with unit coefficient, without assigning discontinuous weights to a continuous integral.

This proves persistence and locates the transition in the isolated cap sector. It does not exclude other cycles for large sources, shifted singularities or additional globally connected saddles. In particular analyticity of $V$ alone says nothing about those intersection numbers. For the wider scalar saddle issue see [Jonas, Lehners and Meyer](https://arxiv.org/abs/2112.07986) and the [no-boundary review](https://arxiv.org/abs/2303.08802).

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
