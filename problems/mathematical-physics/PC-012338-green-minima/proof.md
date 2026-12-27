# PC-12338 · Generic disjointness for exponential Green minimizers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Let $X$ be **any** compact connected Riemann surface. Give the smooth positive probability forms on $X$ the $C^\infty$ topology. Write $M_t(\sigma,N)$ for the set of ordered global minimizers of the energy in the question, at exponent $t>0$.

**Theorem.** For a residual set of forms, simultaneously for every $N\ge2$ and **every** pair $0<a<b$, one has
$$
M_a(\sigma,N)\cap M_b(\sigma,N)=\varnothing.
$$
For $N=1$ the same holds generically with one exponent fixed in advance and the other arbitrary, hence simultaneously for a countable set of choices of the fixed exponent. For every fixed $N\ge1$ and fixed distinct pair, disjointness holds on an **open dense** set. Thus, even allowing one common minimizer for all positive exponents is exceptional on every surface. An explicit small perturbation of the sphere illustrates the result below.

This is a generic negative answer. Classification of exceptional forms, including all individual homogeneous examples, remains open.

## Coordinates for changing the background

Use $L=dd^c=(2\pi)^{-1}\Delta_{\rm Eucl}\,dx\,dy$ in a holomorphic chart. Fix a smooth reference probability form $\sigma_0$ and its normalized kernel $G_0$. For a real $h$ set $\sigma=\sigma_0+Lh>0$. The kernel is
$$
G(z,w)=G_0(z,w)-h(z)-h(w)+C(h),
$$
since it has the correct equation and is symmetric. Indeed integration against the new background, using $\int G_0(z,w)Lh(z)=h(w)-\int h\,\sigma_0$, gives a constant independent of $w$ before normalization. Smooth forms are all reached this way by solvability of the zero-mean Poisson equation on a compact connected surface. The potential with fixed additive normalization depends continuously on the smooth form, also seen by integrating the fixed kernel against the difference of forms and using its local log plus smooth decomposition.

For $W=(w_j)_{j=1}^N$ with distinct points, write
$$
V(z)=\sum_j G(z,w_j),\qquad
B_t=\int e^{tV}\sigma,\qquad F_t=d_W(t^{-1}\log B_t).
$$
Set $D_v(z)=\sum_j d_{w_j}G(z,w_j)[v_j]$ for a real tangent vector $v$ at $W$. Put $H_{t,v}=D_v-F_t[v]$. The smooth part of the log kernel and the first variation used here are also given by Hedenmalm and Xie, Theorem 2.1.1 and (7.1.7). The covector $F_t$ averages $d_W V$ against $e^{tV}\sigma/B_t$. In a direction $f$ perturbing $h$, differentiation gives
$$
\partial_f F_t[v]=-\sum_j df(w_j)[v_j]
+\frac1{B_t}\int e^{tV} H_{t,v}\,(Lf-tN f\,\sigma). \tag{1}
$$
All terms constant in $z$ in the weight variation cancel on centering. The integrands containing $D_v$ are locally $O(r^{t-1})$ at a pole. For smooth backgrounds these maps are smooth on the configuration space, including in $t>0$ and finite-dimensional smooth background perturbations. One can use a partition of unity and translate the integration coordinate with each pole, leaving $|x|^t$ times smooth factors in the energy integral. Exponent derivatives add integrable log powers. Formula (1) and its continuity in the background hold already for $h\in C^{k+2}$ with integer $k\ge2$, by the same argument.

## A full-rank variation

Temporarily choose $h\in C^{k+2}$ so that the density of $\sigma$ is nowhere locally $C^{k+1}$. Such $h$ occur in every $C^{k+2}$ neighborhood of zero. In countably many closed coordinate disks with interiors forming a basis, exclude for each integer $m\ge1$ the condition that $\partial_x^k$ of the density has Lipschitz constant at most $m$ there. Each condition is closed and has empty interior. At a function satisfying it one can add an arbitrarily small multiple of a cutoff times $|x-x_0|^{k+5/2}$ centered in the disk, whose corresponding derivative of the density is not Lipschitz. Apply Baire's theorem in $C^{k+2}$, retaining positivity. Smooth perturbations of this background need not be used to improve its regularity.

At this background the map from smooth directions $f$ to
$(\partial_f F_a,\partial_f F_b)$ is onto the $4N$-dimensional fiber at **every** distinct $W$ and $0<a<b$. To see this, suppose $(v,u)$ annihilates it. Near each pole separately use a linear function in centered coordinates times a cutoff equal to one near zero and supported in radius $\varepsilon$, with arbitrary fixed differential there. Its size is $O(\varepsilon)$ and its second derivatives are $O(1/\varepsilon)$. In (1) the integral tends to zero, by the bound $O(\varepsilon^t)$ for the $Lf$ contribution. Hence $u_j=-v_j$ for every $j$.

Off the poles set $H=H_{a,v}$, $K=H_{b,v}$. Both functions are harmonic there, since $L_zG=-\sigma$ off the diagonal and its right-hand side is independent of the pole. Testing (1) away from the poles and integrating by parts yields
$$
L(P-Q)=N(aP-bQ)\sigma,\qquad
P=e^{aV}H/B_a,\quad Q=e^{bV}K/B_b.
$$
Expanding on a chart, using $LV=-N\sigma$, gives
$$
2N(aP-bQ)\sigma =
\left[
\frac{e^{aV}}{B_a}(a^2 H|\nabla V|^2+2a\nabla V\cdot\nabla H)
-\frac{e^{bV}}{B_b}(b^2 K|\nabla V|^2+2b\nabla V\cdot\nabla K)
\right]\frac{dx\,dy}{2\pi}.
$$
The right-hand density is $C^{k+1}$. Thus $aP=bQ$ identically off the poles, since any strict inequality would give the forbidden extra derivative on an open disk. If $v\ne0$, then $H$ has a dipole singularity at a pole with nonzero velocity, so there is a disk with $H,K$ both nonzero. There
$$
e^{(b-a)V}=\frac{aB_b H}{b B_a K}
$$
is smooth. This too is impossible by $LV=-N\sigma$. The annihilator is zero, as claimed.

## Back to smooth forms

Take a compact subset $C$ of the product of the distinct configuration space and the exponent domain $0<a<b$. For $N=1$ restrict the domain to pairs containing a fixed exponent. Write $d$ for the number of free exponents. In these cases $2N+d<4N$.

The absence of a joint zero of $(F_a,F_b)$ on $C$ is open by compactness. To show density near any smooth reference form, choose $k$ large enough that the prescribed neighborhood is controlled by $C^k$ closeness of densities. Use the preceding rough background sufficiently close to the reference. At each point of $C$ finitely many **smooth** functions give a spanning list, and by continuity and compactness one combined finite list works everywhere on $C$. Smoothly approximate $h$ in $C^{k+2}$ by chart mollification. The rank persists throughout $C$ by compactness, as does positivity. The intermediate background has now served its purpose.

Let $s\in\mathbb R^p$ be parameters along that finite list, based at the smooth approximation. In an open neighborhood of $C$ and for small $s$, parameter derivatives still have full rank. By the ordinary implicit function theorem the joint zero set there is a smooth manifold of dimension $p+2N+d-4N<p$, if nonempty. Its projection into the parameter ball has Lebesgue measure zero, by countably many locally Lipschitz charts of lower dimension. Thus an arbitrarily small smooth perturbation removes all joint zeros on $C$.

Exhaust by countably many compact sets and intersect the open dense conditions, also over the stated countable choices of $N$ and fixed exponents. The smooth positive probability forms constitute a Baire space. Hedenmalm and Xie, Theorem 7.1.5, prove that a minimizing configuration has no collisions. Hence a common minimizer would be among the excluded joint zeros. Finally, for fixed exponents, absence of common minimizers itself is open because $X^N$ is compact and the two continuous energies vary uniformly with the background, including at collisions. This proves the theorem.

## A concrete family already at one point

Take the round sphere with normalized area $\sigma_0$, $u$ the height coordinate, and
$$
h=-P_2(u)+P_3(u)/10,\qquad \sigma_\epsilon=\sigma_0+\epsilon Lh,
$$
where $P_2=(3u^2-1)/2$, $P_3=(5u^3-3u)/2$. For all sufficiently small positive $\epsilon$, the minimizer sets at $2$ and $4$ are disjoint.

Indeed $G_0(z,w)=\tfrac12(1+\log((1-z\cdot w)/2))$, by the defining equation and normalization. At $t=2m$, $m=1,2$, the normalized exponential kernel is $(m+1)((1-z\cdot w)/2)^m$. Its rotational average against $P_\ell(u_z)$ is $c_{m,\ell}P_\ell(u_w)$, where
$$
c_{m,\ell}=\frac{m+1}{2}\int_{-1}^1 ((1-x)/2)^m P_\ell(x)\,dx.
$$
For these two degrees this follows directly by substituting $u_z=xu_w+\sqrt{(1-x^2)(1-u_w^2)}\cos\theta$ and averaging. Since $LP_\ell=-2\ell(\ell+1)P_\ell\sigma_0$, the first background derivative of $(2m)^{-1}\log B_{2m}$ multiplies a mode of $h$ by $-1-(1+\ell(\ell+1)/m)c_{m,\ell}$ up to an additive constant. The two rows of $c$ for $\ell=2,3$ are $(0,0)$ and $(1/10,0)$. The two first-order objectives are therefore
$$
A P_2(u)-P_3(u)/10,\qquad A=1,\ 7/5.
$$
Both are strictly convex with interior minimizers. A common stationary point would require $u=0$ by subtraction, but the derivative at zero is $3/20$. The unperturbed energies are constant in $w$ and the Taylor expansions are uniform by the kernel formula on the compact sphere. Consequently minimizers concentrate in disjoint neighborhoods of the two minimizing latitudes, proving the assertion.
