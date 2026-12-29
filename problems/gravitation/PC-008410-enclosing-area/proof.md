# An enclosing-area criterion and a strict separation at fixed matching

Write $m_w,m_s,m_h$ for the weak area, strict area and no-enclosing-minimal-surface infima. Take smooth orientable one-ended exteriors with the usual asymptotically flat falloff for ADM mass and nonnegative integrable scalar curvature. Allow arbitrary smooth embedded enclosing boundaries, including disconnected ones. We discuss touching separately. In each comparison fix either $H_+=H$ or $H_+\le H$, using the normal toward infinity on both sides.

**Results.** For data from any smooth bounded connected Euclidean domain $\Omega$ with spherical boundary and $H>0$, $m_h=0$ and
$$
 m_w=0 \quad\Longleftrightarrow\quad
 \Omega\text{ is outward minimizing in }\mathbb R^3 .                 \tag{1}
$$
For smooth distinct enclosures, $m_s=0$ under exactly the same condition. Thus (1) classifies equality of all three on this data class, under either matching convention.

There are smooth mean-convex Euclidean balls (topologically) with
$$
                       0=m_h<m_w\le m_s<\infty .                   \tag{2}
$$
This separation persists for touching finite-perimeter enclosures. Conversely the three masses agree for strictly outward-minimizing Euclidean domains, including convex ones, even under that stronger test. Section 4 gives further equality regimes.

For weak comparisons we can test all bounded finite-perimeter supersets. The same weak inequality follows from testing smooth boundaries separated from $\Omega$. Indeed one can push a superset outward by a small ambient collar flow so it contains a neighborhood of $\overline\Omega$, then use smooth approximation of sets of finite perimeter retaining a smaller such neighborhood. The latter follows by mollifying the indicator in charts and taking regular levels by coarea. Perimeters approach the original one.

## 1. Passing an obstacle through positive mass stability

The Euclidean exterior works for $m_h$ by the maximum principle. Every matching mass is nonnegative. Apply [Jauregui, Theorem 3](https://arxiv.org/pdf/1806.08348) to glue the Euclidean domain to an exterior and approximate by smooth complete metrics of nonnegative scalar curvature with arbitrarily close masses. His extendability condition holds by an actual Euclidean collar. Now apply the positive mass theorem. The Euclidean exterior gives $m_w=0$ if $\Omega$ is outward minimizing.

Suppose conversely that $m_w=0$. Write $A=|\partial\Omega|$. The same approximation of a minimizing sequence gives complete smooth $(M_i,g_i)$ containing **exactly** the given Euclidean $\Omega$, with nonnegative scalar curvature and masses tending to zero. Every bounded superset of $\Omega$ satisfies
$$
                           P_i(F)\ge A-o(1) .                       \tag{3}
$$
Indeed choose the approximation for each individual exterior so the metrics are multiplicatively $1+o(1)$ close everywhere. The theorem's arbitrarily small uniform error suffices, using the positive lower eigenvalue bound for each fixed asymptotically flat metric in its end and compact charts. The bound is uniform in the competitor.

Use [Dong–Song, §3, especially (6) and Proposition 3.5](https://arxiv.org/pdf/2302.07414). There are regions $E_i$ containing the end with smooth compact boundary of area tending to zero and harmonic coordinates $u_i:E_i\to Y_i\subset\mathbb R^3$ diffeomorphic onto the image. Their singular values are uniformly $1+o(1)$ there, and
$$
                       \int_{E_i}|\nabla^2 u_i|^2=o(1).            \tag{4}
$$
Specifically use regions inside their small Gram-error set with error tending sufficiently slowly to zero so the boundary area bound tends to zero. Equation (6) gives (4) since each gradient is bounded there. The coordinates are asymptotic to end coordinates. At mass zero use Euclidean rigidity and a global isometry.

Here is the needed trace argument. Metric convergence after deleting a bad set, by itself, does not pass an obstacle condition to the limit.

Put $D_i=\Omega^\circ\cap E_i$. Its relative perimeter in the fixed Euclidean domain tends to zero. The relative isoperimetric inequality gives, on a subsequence, either $|D_i|\to0$ or $|\Omega\setminus D_i|\to0$. In the first case the trace of $\mathbf 1_{D_i}$ on $\partial\Omega$ tends to zero in $L^1$, by the bounded-variation trace inequality
$$
 \|\operatorname{Tr} f\|_{L^1(\partial\Omega)}
 \le C_\Omega(\|f\|_{L^1(\Omega)}+|Df|(\Omega)).
$$
Then $\Omega\cup(M_i\setminus E_i)$ is an enclosure of perimeter at most $|\partial E_i|+\int_{\partial\Omega}\operatorname{Tr}\mathbf 1_{D_i}=o(1)$, contradicting (3). Points also on $\partial E_i$ cost at most its area, and the remaining exposed points of $\partial\Omega$ have trace one. Thus $D_i$ occupies almost all of $\Omega$.

Inside $\Omega$, extend the Euclidean derivative matrices $Du_i$ from $D_i$ by zero. They are uniformly bounded and their total variation tends to zero by (4), Cauchy–Schwarz on the fixed volume and the vanishing area of the jump set. By the BV Poincaré inequality and a subsequence they converge in $L^1$ to a constant matrix $Q$. The singular value bound and full limiting volume give $Q\in O(3)$. Rotate or reflect the target to set $Q=I$.

For each component take a median $b_i^j$ of $u_i^j-x^j$ on $D_i$. Clip $u_i^j-x^j-b_i^j$ to $[-1,1]$ on $D_i$ and extend by zero on $\Omega\setminus D_i$. Each such function has median zero, total variation $o(1)$ by derivative convergence and the jump-area bound, and hence $L^1$ norm $o(1)$ by Poincaré. Its boundary trace tends to zero as well. Subtract $b_i$ in the target. Consequently, for every fixed $\delta>0$,
$$
 |\{x\in\partial\Omega\cap E_i^\circ:|u_i(x)-x|\ge\delta\}|=o(1).
                                                                    \tag{5}
$$
All BV estimates here are on one fixed smooth connected domain, regardless of the geometry of the excisions.

Let $W$ be a bounded smooth Euclidean open set containing $\overline\Omega$ with a positive gap. Consider the bounded superset
$$
 F_i=\Omega\cup(M_i\setminus E_i)\cup\{x\in E_i:u_i(x)\in W\}.
$$
Its perimeter is at most
$$
 |\partial E_i|+(1+o(1))|\partial W|
       +|\{x\in\partial\Omega\cap E_i^\circ:u_i(x)\notin W\}| .
$$
Indeed inside $E_i^\circ$ the new interface is a portion of the single inverse image of $\partial W$ plus exposed boundary of $\Omega$. The inverse has area distortion $1+o(1)$. Everything else costs at most $|\partial E_i|$. Formula (5) kills the last term. By (3), $|\partial W|\ge A$, proving (1).

A disjoint smooth tie for a Euclidean weak minimizer would be a closed minimal surface by arbitrary local variations, impossible in Euclidean space. For a smooth touching enclosure a distinct connected boundary component with free points must be minimal on the free open set. It cannot have both open contact and free points. At an interface point approached by open contact and free points, continuity would give both $H>0$ and $H=0$. Such a point exists if both occur since the contact set is closed and the boundary of its interior lies in the closure of the free set. With empty contact interior, minimality extends everywhere by continuity, again impossible. A component entirely on the obstacle equals its boundary and extra components cost positive area. This proves the smooth strict assertion. We do not use this continuity argument for less regular touching tests.

## 2. A mean-convex ball failing the criterion

Use a tube of radius one around a smooth simple planar arc. Give it two parallel straight legs of length at least $100$ at center distance $D=5/2$, connected at one end by a long detour with arbitrarily small centerline curvature $|\kappa|\le k$. Close the free ends by smooth convex rotational caps with nonnegative principal curvatures and at least one uniformly positive. Such caps result from revolving a meridian whose tangent turns smoothly from axial to radial, with curvature zero near the cylindrical seam, positive during the turn and constant near the pole. Rescale so its radial drop is one.

For precision on the bend, take a smooth U-shaped model with vertical legs at $x=\pm 1$, joined by a rounded top. Make a symmetric tangent-angle turn of $\pi$, flat near its endpoints, and scale the resulting horizontal displacement to two. Scale this fixed bend by $T$. Before the bend splay the original legs to $\pm T$ along the graphs
$$
 x=\pm[D/2+(T-D/2)\,\zeta(s/T)],\qquad 0\le s\le T
$$
in the vertical coordinate $s$, with $\zeta$ increasing from zero to one and constant near both ends. Insert straight collars as needed. Curvature is $O(1/T)$ throughout. The normal tubes are embedded for large $T$. The opposite graph branches have horizontal separation at least $D>2$. On each branch and the top use rescaling and the tubular neighborhood theorem on fixed embedded pieces with overlapping straight collars. The scaled individual graph pieces converge smoothly to embedded graphs. The caps fit in the disjoint end cylinders.

In centerline arclength $s$ the tube metric is
$$
       (1-\kappa(s)\cos\theta)^2ds^2+d\theta^2 .
$$
Its outward principal curvatures are $1$ and $-\kappa\cos\theta/(1-\kappa\cos\theta)$. Hence the entire smooth sphere has $H$ bounded below by a fixed positive constant for small $k$.

Over a straight common length $100$ replace the pair of unit disks in every cross-section by their convex hull, keeping everything else and adding the two end faces of the extra material. The side perimeter drops from $4\pi$ to $2\pi+2D$. The total extra faces cost at most $2(\pi+2D)$, much less than $100(2\pi-2D)$. Thus a finite-perimeter enclosure has strictly smaller area. Approximation gives a smooth separated one. By (1), $0=m_h<m_w$.

## 3. Finiteness of the strict infimum

To ensure (2) compares nonempty classes we construct a strictly mean-convex foliation starting with the given metric and $0<H_+<H$. Then [Jauregui, Theorem 5](https://arxiv.org/pdf/1806.08348) gives finiteness for exact matching too, because the Euclidean domain is extendable. The collar argument there controls the outermost minimizing enclosure.

On $0\le t\le1$ use $dt^2+a(t)^2\gamma_t$, with $a=1+\eta(3t-t^2)$, $\eta>0$ small. In the tube formula replace $\kappa$ by $\chi(t)\kappa$, with $\chi$ one near zero, zero from $1/3$ on, and leave the caps fixed. In the absence of bending, the straight capped cylinder metric $\gamma_*$ has Gauss curvature nonnegative. Its scaled leaves have
$$
 H=2a'/a,\qquad R=2K_*/a^2-4a''/a-2(a'/a)^2 .
$$
Both are bounded below by positive constants depending on $\eta$ on this interval, uniformly in cylinder length. The actual changes in these bounds are $O(k)$ for a fixed cutoff. Indeed the slice Gauss curvature on the tube is $-\chi\kappa\cos\theta/(1-\chi\kappa\cos\theta)$ and the extrinsic terms involve only first and second time derivatives in
$$
                R=2K_{\rm leaf}-|A_{\rm leaf}|^2-H^2-2\partial_t H.
$$
Take $\eta$ first so $6\eta<\min H_{\partial\Omega}$ and then take $k$ sufficiently small.

Write $\gamma_*=ds^2+f(s)^2d\theta^2$ on the full meridian of length $L$, from pole to pole. Here $f''\le0$. Interpolate $f$ linearly to $f_1=(L/\pi)\sin(\pi s/L)$, writing the smooth metrics as $\Gamma_\tau$ for $0\le\tau\le1$. The smooth pole conditions are preserved, and $K_{\Gamma_\tau}>0$ for $\tau>0$, also at the poles by the third-order expansion. During $1/2<t<3/4$ turn $\tau$ smoothly from zero to a sufficiently small fixed $\tau_0>0$. The positive margins persist by continuity on this now fixed compact capped cylinder.

For the remaining time changes put $b=\log a$. Once $\tau=\tau_0$ is fixed,
$$
            R=2e^{-2b} K_{\Gamma_{\tau_0}}-4b''-6(b')^2 .
$$
Continue $b$ beyond $t=1$ until its positive derivative is as small as desired, then keep this derivative equal to a small constant $d>0$. Continue the original quadratic $a$ toward $t=3/2$, where $b'=0$, cutting $b'$ smoothly to $d$ while $d\le b'\le 2d$ by a nondecreasing smooth function of the original derivative, identity above $2d$ and constant $d$ below $d$. Integrate this modified derivative. On the transition $b''\le0$ and the fixed positive minimum curvature controls $6(2d)^2$.

Take a smooth increasing switch $\sigma$ from zero to one on $[0,1]$, constant near both ends. On a further interval of length $1/d$ set $\tau=\tau_0+(1-\tau_0)\sigma(d t')$ with $t'$ measured from its start, and add $C\sigma(dt')$ to the linear continuation of $b$. Choose fixed $C$ large enough to dominate the negative part of $\frac12\operatorname{tr}_{\Gamma_\tau}\partial_\tau\Gamma_\tau$ in $H=2b'+\frac12\operatorname{tr}_{\Gamma_\tau}\partial_t\Gamma_\tau$. Then $H>0$. The scale is bounded independently of $d$, intrinsic curvatures have a fixed positive lower bound, and the extrinsic terms in $R$ are $O(d^2)$. Choose $d$ sufficiently small. This reaches round spheres of increasing radius $q$ with $q'=dq<1$ near the terminal leaf.

For a round foliation $dt^2+q^2g_{\mathbb S^2}$, set $m(q)=q(1-(q')^2)/2$. Then $R=4m_q/q^2$. Here $0<m_q<1/2$ near the terminal leaf for small $d$. Extend the derivative smoothly to zero with values in $[0,1/2)$, agreeing initially, and integrate. The inequality $2m(q)<q$ persists. Solving $q'=\sqrt{1-2m(q)/q}$ gives a smooth asymptotically flat Schwarzschild tail. The positive divergence of the leaf unit normal proves strict area outer minimization by the divergence theorem, including touching finite-perimeter supersets. This completes (2).

## 4. Further equality regimes and conventions

For **disjoint smooth** enclosures put $M_A=\sqrt{A/(16\pi)}$. In any weak competitor of mass below $M_A$, a disjoint tie would be a compact enclosing minimal surface, and in fact no such enclosing minimal surface can exist. Its outermost enclosure would have area at least $A$, contrary to the [Riemannian Penrose inequality](https://arxiv.org/abs/math/9911173), as in [Jauregui, Theorem 16](https://arxiv.org/pdf/1806.08348). Thus $m_w<M_A$ implies $m_s=m_w$ and $m_h\le m_w$ under this convention. For $\lambda_1(-\Delta_\gamma+K_\gamma)>0$, [Mantoulidis–Schoen, Theorem 2.1](https://arxiv.org/pdf/1412.0382) gives $m_s\le M_A$ under relaxed matching, since their minimal inner leaf is followed by a strictly mean-convex foliation. The same upper bound holds under exact matching for extendable positive-mean-curvature regions by Jauregui's Theorem 5. Hence weak and strict disjoint infima agree in those regimes even if $m_w=M_A$.

If one also considers exact $H=0$ with this spectral positivity and allows the boundary itself to be minimal, all three values are $M_A$. For the area rules use the Penrose inequality for an outward-minimizing minimal boundary. For the horizon rule use that a connected minimal boundary without a distinct surrounding minimal surface is outward minimizing. Indeed the area-minimizing hull is minimal off the obstacle and cannot detach at a touching point of the minimal obstacle by the strong comparison principle. The upper bounds follow from the same foliated extensions. This includes the round Schwarzschild horizon.

The separation (2) uses positive $H$ and the same data and matching in every comparison. No general equality between strict and weak infima for arbitrary nonsmooth touching competitors is needed, nor is a classification for all non-Euclidean fill-ins claimed.
