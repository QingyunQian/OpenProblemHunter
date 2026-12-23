# Exact zero-point energy for two electrons with a radial density in three dimensions

**Theorem.** For every density in [PC-90579](https://github.com/OpenRSI-Foundation/physics-commons/issues/4118), the proposed limit holds. If $`r=|x|`$, $`s=f(r)`$, $`d=r+s`$, $`b=-f'(r)`$ and $`\mu=\rho/2`$, the answer is

```math
 \frac12\int_{\mathbb R^3}
 \left[\sqrt{2(b+1/b)/d^3}+2\sqrt{(r/s+s/r)/d^3}\right]\mu(x)\,dx .
```

The recovery uses one noisy observation shared between **two copies of the first marginal on a patch**. We draw from the posterior twice and send only the second draw through the co-motion map. This preserves both marginals exactly and permits optimizing the distribution of the displacement in graph coordinates. Separate physical-coordinate smoothing suffices on a small remainder.

[Colombo, Di Marino and Stra](https://arxiv.org/abs/2106.06282) established the semiclassical lower-bound framework and the one-dimensional two-electron recovery. Fixed-marginal smoothing has been developed by [Cotar, Friesecke and Klüppelberg](https://arxiv.org/abs/1706.05676) and [Bindini](https://arxiv.org/abs/1901.07407). We give the estimates needed here, including the sharp kinetic limit for the shared observation and control where the graph coordinates degenerate.

## 1. Radial geometry

Regard $`\mu`$ as a probability density. The mass reflection defining $`f`$ is a smooth decreasing involution of the positive half-line with

```math
 b=\frac{r^2 e^{-V(r)}}{s^2 e^{-V(s)}}.
```

The smooth involution $`T(x)=-sx/r`$ off the origin preserves $`\mu`$. Also $`d`$ is bounded below by a positive constant $`d_*`$, since $`d`$ tends to infinity at either end. Define the bounded radial dual by $`u'(r)=-1/d^2`$, normalized by $`2u(r_*)=1/(2r_*)`$ at the fixed radius $`f(r_*)=r_*`$. Integrability of this derivative at infinity follows from $`d\ge r`$. Differentiation gives $`u(r)+u(f(r))=1/d`$. At fixed $`r>0`$ the derivative in $`t`$ of $`1/(r+t)-u(r)-u(t)`$ is negative before $`t=f(r)`$ and positive afterwards. Thus $`W(x,y)=1/|x-y|-u(x)-u(y)\ge0`$ by the triangle inequality and continuity at zero, with the usual infinite collision cost. At positive radii equality requires $`y=T(x)`$. This also proves uniqueness of the optimal plan, since neither marginal has an atom at zero. For any other symmetric optimal dual with equality along the graph the same derivative is forced locally: upper and lower differences at $`x,x'`$ follow by pairing with $`T(x)`$ and $`T(x')`$, respectively, and agree to first order. This identifies the smooth representative on the punctured space.

Here are useful global bounds. We have $`cr\le V'(r)\le Cr`$. For $`s\ge1`$, comparison with $`e^{-V(s)-cs(t-s)}`$ above $`s`$ gives

```math
 \int_s^\infty t^2 e^{-V(t)}dt\le C_1 s e^{-V(s)}.
```

As $`r\downarrow0`$ that integral is comparable to $`r^3`$ by mass reflection, so $`b=O(1/(rs))`$. As $`r\to\infty`$, the tail above $`r`$ is comparable to $`s^3`$ and at least $`c_1 r e^{-V(r)}`$ by integration over $`[r,r+1/r]`$. Hence $`b=O(rs)`$ there, bounded by Gaussian decay of the tail. In particular

```math
 |u'|\le C_2,\qquad \|D^2 u(x)\|\le C_2(1+1/r) \tag{1}
```

by $`u''=2(1-b)/d^3`$ and the tangential derivative $`u'/r`$.

Write $`A=DT(x)`$ and $`C_y=D^2_{yy}W(x,T(x))`$. In radial and two transverse directions these are diagonal, with entries

```math
 a=(b,-s/r,-s/r),\qquad c_y=d^{-3}(2/b,r/s,r/s).
```

Indeed the Coulomb $`yy`$ entries are $`d^{-3}(2,-1,-1)`$, from which we subtract the Hessian of $`u`$ at radius $`s`$. The full Hessian $`H`$ kills the tangent vectors $`(v,Av)`$, by differentiation of the zero gradient along the graph. Thus

```math
 H=B^t C_y B,\qquad B=(-A,\ I).
```

The three positive eigenvalues are $`(1+a_i^2)c_{y,i}`$, proving the displayed integrand. It is integrable. Both $`b`$ and $`s/r`$ have finite $`\mu`$ integrals by the above bounds, $`s=O(\sqrt{1+|\log r|})`$ at zero from the tail upper estimate and the radial volume element. Their reciprocals have the same respective integrals by the involution. This proves finiteness even before taking square roots since $`d\ge d_*`$.

## 2. Energy and lower bound

Put $`\delta=\lambda^{-1/4}`$. For a joint density $`p`$ with marginals $`\mu`$ the scaled excess is

```math
 E_\delta(p)=\frac{\delta^2}{2}\int|\nabla\sqrt p|^2+\delta^{-2}\int Wp. \tag{2}
```

The spin-summed squared modulus of any admissible state gives a lower bound on its scaled excess via (2), by the gradient inequality for the norm of a vector. Conversely symmetrizing $`p`$ under particle exchange does not increase (2), by convexity of $`|\nabla p|^2/p`$ with the usual zero convention. The square root of this symmetric density times a normalized spin singlet is one admissible pure state. We can therefore construct nonsymmetric joint densities in the upper bound. For subdensities, the same expression is homogeneous and subadditive.

A bounded-energy sequence is tight by its marginals, and every weak limit is the unique optimal graph plan by lower semicontinuity of $`W`$ and $`\int Wp=O(\delta^2)`$. For any smooth compactly supported vector field $`F`$ with $`|F|^2\le2W`$, expanding the square of $`\delta\nabla\sqrt p+\delta^{-1} F\sqrt p`$ gives

```math
 E_\delta(p)\ge\tfrac12\int(\operatorname{div} F)p .
```

Choose a smooth cutoff $`0\le\chi(x)\le1`$ compactly supported off zero, $`0<\eta<1`$, and near the graph take

```math
 F(x,y)=(1-\eta)\chi(x) H(x)^{1/2}(0,y-T(x)).
```

Multiply by a smooth cutoff in $`y-T(x)`$ equal to one near zero and supported in a sufficiently small ball. The square root is smooth there by constant rank and the positive spectral gap on this compact patch. The required inequality follows from the uniform quadratic expansion with positive definite $`C_y`$, using the slack $`1-\eta`$. On the graph the divergence equals $`(1-\eta)\chi\operatorname{Tr}\sqrt H`$ because $`(v,w)-(0,w-Av)`$ is tangent. Take weak limits, exhaust the punctured space and let $`\eta\downarrow0`$. This proves the lower bound.

## 3. Sharp smoothing on a compact patch

Let $`h`$ be a smooth nonnegative subdensity supported in a compact patch off zero with $`\sqrt h\in H^1`$. Let $`k`$ be a smooth probability density positive in the open ball $`B_R(0)`$, zero outside its closure $`\overline{B_R(0)}`$, with $`\sqrt k\in C_c^\infty(\mathbb R^3)`$. Write $`k_\delta(v)=\delta^{-3}k(v/\delta)`$ and $`H_\delta=h*k_\delta`$. The joint density

```math
 g_\delta(x,z)=h(x)h(z)\int_{\{H_\delta(w)>0\}}
 \frac{k_\delta(w-x)k_\delta(w-z)}{H_\delta(w)}\,dw \tag{3}
```

has both marginals $`h`$ by direct integration, with the convention that the integrand is zero outside the open set $`\Omega_\delta^+=\{w\in\mathbb R^3: H_\delta(w)>0\}`$ (since $`\int h(x)\int_{\{H_\delta=0\}}k_\delta(w-x)\,dw\,dx=\int_{\{H_\delta=0\}}H_\delta(w)\,dw=0`$). Equivalently mix two independent posterior draws with the observation measure $`H_\delta(w)dw`$. Its support has $`|x-z|\le 2R\delta`$ for kernel radius $`R`$. Let $`p_\delta`$ be the pushforward by $`(x,z)\mapsto(x,T(z))`$. Its marginals are $`h`$ and $`T_\#h`$. Set

```math
 l(q)=\int k(v)k(v-q)\,dv,\qquad
 M=I+A^{-1}A^{-t},\quad K=A^t C_y A .
```

We will prove

```math
 \lim_{\delta\downarrow0}E_\delta(p_\delta)=
 \int h(x)\left[
 \tfrac12\int (\nabla\sqrt l)^t M(x)\nabla\sqrt l\,dq+
 \tfrac12\int q^t K(x)q\,l(q)\,dq\right]dx . \tag{4}
```

**Interior calculation, regularization, and Lipschitz regularity across $`|q|=2R`$.** In coordinates $`q=(z-x)/\delta`$ write $`a_\delta(x,q)=\delta^3 g_\delta(x,x+\delta q)`$. Its formula is

```math
 a_\delta(x,q)=h(x)h(x+\delta q)\int
 \frac{k(v)k(v-q)}{H_\delta(x+\delta v)}\,dv.
```

Let $`U_0\subset\subset\{h>0\}`$ be an open set with $`\overline{U_0}\subset\{h>0\}`$, so $`h\ge c_0>0`$ on an $`r_0`$-neighborhood of $`U_0`$. For $`0<\delta<r_0/(2R)`$, whenever $`x\in U_0`$, $`|v|\le R`$, and $`|q|\le 2R`$, both $`h(x+\delta q)`$ and $`H_\delta(x+\delta v)`$ are bounded below by $`c_0`$. Define

```math
 f_\delta(x,q;v)=\sqrt{\frac{h(x)h(x+\delta q)}{H_\delta(x+\delta v)}}\,\sqrt{k(v)}\,\sqrt{k(v-q)},
```

so that $`\sqrt{a_\delta(x,q)}=\|f_\delta(x,q;\cdot)\|_{L^2(dv)}`$. Because $`\sqrt k\in C_c^\infty(\mathbb R^3)`$ vanishes identically outside $`|v|<R`$ and $`|v-q|<R`$, the function $`f_\delta`$ is smooth on $`U_0\times\mathbb R^3\times\mathbb R^3`$, is supported in $`\overline{B_{2R}(0)}\times\overline{B_R(0)}`$ in $`(q,v)`$, and has uniformly bounded first derivatives in $`(x,q)`$ for small $`\delta`$. By the reverse triangle inequality in $`L^2(dv)`$,

```math
 \big|\sqrt{a_\delta(x_1,q_1)}-\sqrt{a_\delta(x_2,q_2)}\big|
 \le \|f_\delta(x_1,q_1;\cdot)-f_\delta(x_2,q_2;\cdot)\|_{L^2(dv)},
```

so $`\sqrt{a_\delta}`$ is **Lipschitz on $`U_0\times\mathbb R^3`$**, including across the boundary sphere $`|q|=2R`$. Hence $`\sqrt{a_\delta}\in W^{1,\infty}(U_0\times\mathbb R^3)`$ has **no boundary contribution at $`|q|=2R`$** to its weak derivative, and its weak gradient vanishes almost everywhere on $`\{|q|\ge 2R\}`$ (where $`a_\delta\equiv 0`$).

To justify the derivative-norm bound where $`a_\delta`$ can vanish, regularize for $`\varepsilon>0`$ by

```math
 u_\varepsilon(x,q)=\sqrt{\|f_\delta(x,q;\cdot)\|_{L^2(dv)}^2+\varepsilon^2}=\sqrt{a_\delta(x,q)+\varepsilon^2}\in C^\infty(U_0\times\mathbb R^3).
```

Differentiating under the integral sign and applying Cauchy–Schwarz in $`L^2(dv)`$ gives, for every coordinate derivative $`\partial\in\{\partial_{x_j},\partial_{q_j}\}`$,

```math
 |\partial u_\varepsilon(x,q)|
 =\left|\frac{\int_{\mathbb R^3} f_\delta(x,q;v)\,\partial f_\delta(x,q;v)\,dv}{\sqrt{\|f_\delta(x,q;\cdot)\|_{L^2(dv)}^2+\varepsilon^2}}\right|
 \le \frac{\|f_\delta\|_{L^2(dv)}\,\|\partial f_\delta\|_{L^2(dv)}}{\sqrt{\|f_\delta\|_{L^2(dv)}^2+\varepsilon^2}}
 \le \|\partial f_\delta(x,q;\cdot)\|_{L^2(dv)}.
```

As $`\varepsilon\downarrow 0`$, $`u_\varepsilon\to\sqrt{a_\delta}`$ uniformly on $`U_0\times\mathbb R^3`$, while $`\{\nabla_{x,q}u_\varepsilon\}`$ is uniformly bounded in $`L^2(D)`$ on every bounded open $`D\subset U_0\times\mathbb R^3`$. Passing to a weak $`L^2(D)`$ limit identifies the distributional gradient $`\nabla_{x,q}\sqrt{a_\delta}`$, and weak lower semicontinuity on arbitrary measurable subsets $`B\subset U_0\times\mathbb R^3`$ yields

```math
 |\partial\sqrt{a_\delta}(x,q)|^2\le \int_{\mathbb R^3}|\partial f_\delta(x,q;v)|^2\,dv
 \qquad\text{for a.e. }(x,q)\in U_0\times\mathbb R^3,
```

and summing over coordinates gives $`|\nabla_{x,q}\sqrt{a_\delta}|^2\le\int_{\mathbb R^3}|\nabla_{x,q}f_\delta|^2\,dv`$ a.e., uniformly bounded on $`U_0\times\overline{B_{2R}(0)}`$ and zero for $`|q|>2R`$. The identical argument with $`f(q;v)=\sqrt{k(v)}\sqrt{k(v-q)}`$ shows that $`\sqrt l`$ is Lipschitz across $`|q|=2R`$ with $`|\nabla\sqrt l(q)|^2\le\int k(v)|\nabla\sqrt k(v-q)|^2\,dv`$ a.e.

On $`U_0\times\{|q|<2R\}`$, both $`a_\delta`$ and $`l`$ are strictly positive and smooth, and $`a_\delta\to h(x)l(q)`$ together with its first derivatives pointwise. The scaled gradients of the square root in the original $`x,z`$ slots, after absorbing the volume factor, are

```math
 \delta\nabla_x\sqrt{a_\delta}-\nabla_q\sqrt{a_\delta},\qquad
 \nabla_q\sqrt{a_\delta}.
```

After changing $`z`$ to $`y=T(z)`$ the second expression becomes

```math
 DT(z)^{-t}\left(\nabla_q\sqrt{a_\delta}-
 \tfrac\delta2\sqrt{a_\delta}\,\nabla\log|\det DT(z)|\right),
```

where the gradient of the log determinant is in $`z`$. These expressions converge pointwise on $`U_0\times\{|q|<2R\}`$ to the two terms giving the kinetic form in (4), vanish a.e. on $`\{|q|\ge 2R\}`$ (with no boundary term on $`|q|=2R`$), and are dominated uniformly in small $`\delta`$ by a constant multiple of $`\mathbf{1}_{|q|\le 2R}`$. Dominated convergence gives the kinetic limit on $`U_0`$. Also $`\delta^{-2}W(x,T(x+\delta q))\to q^t K(x)q/2`$ uniformly on the compact patch for bounded $`q`$.

**Global $`H^1`$ regularity via difference quotients and no kinetic loss at patch edges.** Because $`H_\delta`$ can vanish outside $`\Omega_\delta^+`$, we prove $`\sqrt{g_\delta}\in H^1(\mathbb R^6)`$ and the localized bound (5) via difference quotients rather than differentiating under the integral sign. Write $`\sqrt{g_\delta(x,z)}=\|\Phi_\delta(x,z;\cdot)\|_{L^2(\Omega_\delta^+)}`$ with

```math
 \Phi_\delta(x,z;w)=\mathbf{1}_{\Omega_\delta^+}(w)\frac{\sqrt{h(x)k_\delta(w-x)}\,\sqrt{h(z)k_\delta(w-z)}}{\sqrt{H_\delta(w)}}.
```

For any coordinate unit vector $`e_j`$ ($`j=1,2,3`$) and nonzero shift $`t\in\mathbb R\setminus\{0\}`$, set $`D_{x_j}^t u(x,z)=(u(x+te_j,z)-u(x,z))/t`$. By the reverse triangle inequality in $`L^2(\Omega_\delta^+,dw)`$,

```math
 \big|D_{x_j}^t\sqrt{g_\delta}(x,z)\big|^2
 \le \int_{\Omega_\delta^+}\big|D_{x_j}^t\big(\sqrt{h(x)}\sqrt{k_\delta(w-x)}\big)\big|^2
 \frac{h(z)k_\delta(w-z)}{H_\delta(w)}\,dw.
```

Integrating first over $`z\in\mathbb R^3`$ by Tonelli gives $`\int_{\mathbb R^3}\frac{h(z)k_\delta(w-z)}{H_\delta(w)}\,dz=1`$ for every $`w\in\Omega_\delta^+`$, so the potentially singular denominator $`H_\delta(w)`$ cancels identically before sending $`t\to 0`$. Applying the discrete product rule

```math
 D_{x_j}^t\big(\sqrt{h(x)}\sqrt{k_\delta(w-x)}\big)
 =\big(D_j^t\sqrt{h}(x)\big)\sqrt{k_\delta(w-x-te_j)}
 +\sqrt{h(x)}\,D_{x_j}^t\big(\sqrt{k_\delta(w-\cdot)}\big)(x),
```

using $`(a+b)^2\le 2a^2+2b^2`$, enlarging $`\Omega_\delta^+`$ to $`\mathbb R^3`$, integrating $`w`$ via $`\int k_\delta=1`$ and translation invariance, and invoking the standard $`L^2`$ difference-quotient bound $`\|D_j^t v\|_{L^2(\mathbb R^3)}\le\|\partial_j v\|_{L^2(\mathbb R^3)}`$ for $`v\in H^1(\mathbb R^3)`$ yields, for every measurable set $`E\subset\mathbb R^3`$ and every $`t\ne 0`$,

```math
 \sum_{j=1}^3\int_{x\in E}\int_{\mathbb R^3}\big|D_{x_j}^t\sqrt{g_\delta}(x,z)\big|^2 dx\,dz
 \le 2\int_{\mathbb R^3}|\nabla\sqrt h|^2
 + 2\delta^{-2}\!\left(\int_{\mathbb R^3}|\nabla\sqrt k|^2\right)\int_E h.
```

Taking $`E=\mathbb R^3`$ gives a uniform $`L^2(\mathbb R^6)`$ bound on $`D_{x_j}^t\sqrt{g_\delta}`$ independent of $`t`$, and by symmetry $`g_\delta(x,z)=g_\delta(z,x)`$ the same bound holds for $`D_{z_j}^t\sqrt{g_\delta}`$. Since $`\iint g_\delta=\int h<\infty`$, the difference-quotient characterization of Sobolev spaces yields $`\sqrt{g_\delta}\in H^1(\mathbb R^6)`$, with $`D_{x_j}^t\sqrt{g_\delta}\to\partial_{x_j}\sqrt{g_\delta}`$ and $`D_{z_j}^t\sqrt{g_\delta}\to\partial_{z_j}\sqrt{g_\delta}`$ strongly in $`L^2(\mathbb R^6)`$ as $`t\to 0`$. Letting $`t\to 0`$ in the localized bound above gives the $`\nabla_x`$ contribution on $`E\times\mathbb R^3`$. For $`\nabla_z\sqrt{g_\delta}`$, because $`g_\delta(x,z)=0`$ whenever $`|x-z|>2R\delta`$, Stampacchia's lemma implies $`\mathbf{1}_{x\in E}|\nabla_z\sqrt{g_\delta}|^2\le \mathbf{1}_{z\in E^{2R\delta}}|\nabla_z\sqrt{g_\delta}|^2`$ a.e., where $`E^a`$ denotes the closed $`a`$-neighborhood of $`E`$. Applying the symmetric bound on $`z\in E^{2R\delta}`$, summing the $`x`$- and $`z`$-estimates, and multiplying by $`\delta^2`$ gives

```math
 \delta^2\int_{x\in E} (|\nabla_x\sqrt{g_\delta}|^2+
 |\nabla_z\sqrt{g_\delta}|^2)\,dx\,dz
 \le 4\delta^2\int|\nabla\sqrt h|^2+
 4\left(\int|\nabla\sqrt k|^2\right)\int_{E^{2R\delta}} h . \tag{5}
```

All coordinate change factors on the patch are bounded and the Jacobian correction has scaled squared norm $`O(\delta^2)`$.

Apply (5) to $`E=\{h\le\tau\}`$. First send $`\delta`$ to zero with $`\tau>0`$ fixed. The limiting upper bound for this part is at most a patch constant times $`\int_{h\le\tau}h`$, tending to zero as $`\tau\downarrow0`$. The potential part has the same control directly from its uniform bound and the first marginal. This finishes (4).

## 4. Optimizing the interior cost

Freeze $`M,K`$ at a patch center. They are diagonal in the same orthonormal frame, with entries $`M_i=1+a_i^{-2}`$ and $`K_i=a_i^2 c_{y,i}`$. For a centered Gaussian $`l`$ with variances $`v_i`$ in that frame the cost inside (4) is

```math
 \sum_i\left(\frac{M_i}{8v_i}+\frac{K_i v_i}{2}\right).
```

Choose $`v_i=\frac12\sqrt{M_i/K_i}`$. The value is $`\frac12\sum_i\sqrt{M_iK_i}=\frac12\operatorname{Tr}\sqrt H`$. This $`l`$ would be obtained from a Gaussian observation kernel $`k`$ with variances $`v_i/2`$.

We may approximate this cost arbitrarily closely with the compact kernels used in (3). Multiply the Gaussian square root by smooth cutoffs equal to one up to radius $`R/2`$, positive inside radius $`R`$, vanishing beyond it, with gradient bounded by a constant times $`1/R`$, and renormalize. For the resulting kernels $`k_R`$, the density, its gradient and $`|\nabla\sqrt{k_R}|^2`$ have common bounds of the form $`C e^{-c|v|^2}`$ for all large $`R`$. The autocorrelations $`l_R`$ and their gradients converge pointwise to those of the positive Gaussian $`l`$. Moreover

```math
 |\nabla\sqrt{l_R(q)}|^2
 \le \int k_R(v)|\nabla\sqrt{k_R}(v-q)|^2\,dv
```

by the norm inequality. The right side and $`l_R`$ have Gaussian envelopes. Thus both terms in (4) converge by domination. Once the compact kernel has been fixed, the cost and target are continuous functions of the base point. For any tolerance $`\eta>0`$ each center has a neighborhood on which its chosen kernel costs at most $`\frac12\operatorname{Tr}\sqrt H(x)+\eta`$.

## 5. A bound independent of the cutoff for the remainder

Suppose the unused part of the first marginal is $`h_0\le\mu`$ and put $`h_1=T_\#h_0\le\mu`$. Assume both square roots have finite Dirichlet integral, as arranged below. Write $`m_0=\int h_0=\int h_1`$. Fix a single smooth compact probability kernel $`k`$ positive on $`B_1(0)`$, vanishing outside $`\overline{B_1(0)}`$, with $`\sqrt k\in C_c^\infty(\mathbb R^3)`$, and set $`k_\delta(v)=\delta^{-3}k(v/\delta)`$. Define the convolved marginals $`H_{i,\delta}=h_i*k_\delta`$ ($`i=0,1`$), the joint observation density of the graph subplan $`(x,T(x))_\#h_0`$,

```math
 \nu_\delta(w_0,w_1)=\int_{\mathbb R^3} h_0(x)\,k_\delta(w_0-x)\,k_\delta(w_1-T(x))\,dx,
```

and the open positivity set

```math
 \Omega_\delta=\big\{(w_0,w_1)\in\mathbb R^3\times\mathbb R^3:\ H_{0,\delta}(w_0)>0,\ H_{1,\delta}(w_1)>0\big\}.
```

By Tonelli's theorem and $`h_1=T_\#h_0`$, the marginals of $`\nu_\delta`$ are

```math
 \int_{\mathbb R^3}\nu_\delta(w_0,w_1)\,dw_1 = H_{0,\delta}(w_0),\qquad
 \int_{\mathbb R^3}\nu_\delta(w_0,w_1)\,dw_0 = H_{1,\delta}(w_1).
```

In particular, $`\nu_\delta(w_0,w_1)=0`$ identically outside $`\Omega_\delta`$: if $`H_{0,\delta}(w_0)=0`$ then $`h_0(x)k_\delta(w_0-x)=0`$ for a.e. $`x`$, and if $`H_{1,\delta}(w_1)=0`$ then $`h_1(y)k_\delta(w_1-y)=0`$ for a.e. $`y`$, so $`h_0(x)k_\delta(w_1-T(x))=0`$ for a.e. $`x`$ because $`T`$ is a diffeomorphism on $`\mathbb R^3\setminus\{0\}`$.

Define the remainder density $`p_{0,\delta}`$ explicitly by

```math
 p_{0,\delta}(x',y')=\iint_{\Omega_\delta}\nu_\delta(w_0,w_1)\,
 \frac{h_0(x')\,k_\delta(w_0-x')}{H_{0,\delta}(w_0)}\,
 \frac{h_1(y')\,k_\delta(w_1-y')}{H_{1,\delta}(w_1)}\,dw_0\,dw_1,
```

with the zero-denominator convention that the integrand is set to $`0`$ outside $`\Omega_\delta=\{H_{0,\delta}(w_0)>0,\,H_{1,\delta}(w_1)>0\}`$. Probabilistically, starting from $`(x,T(x))`$ with density $`h_0(x)`$, one draws independent noisy observations $`w_0\sim k_\delta(\cdot-x)`$ and $`w_1\sim k_\delta(\cdot-T(x))`$ and then resamples $`(x',y')`$ from the two independent posteriors.

**Exact marginals.** Integrating $`p_{0,\delta}(x',y')`$ over $`y'\in\mathbb R^3`$ by Tonelli gives $`\int_{\mathbb R^3}\frac{h_1(y')k_\delta(w_1-y')}{H_{1,\delta}(w_1)}\,dy'=1`$ for every $`(w_0,w_1)\in\Omega_\delta`$. Next, because $`\nu_\delta(w_0,w_1)=0`$ whenever $`H_{1,\delta}(w_1)=0`$, integrating over $`\{H_{1,\delta}(w_1)>0\}`$ yields $`\int_{\mathbb R^3}\nu_\delta(w_0,w_1)\,dw_1=H_{0,\delta}(w_0)`$, canceling $`H_{0,\delta}(w_0)`$ and leaving

```math
 \int_{\mathbb R^3} p_{0,\delta}(x',y')\,dy'
 = h_0(x')\int_{\{H_{0,\delta}(w_0)>0\}} k_\delta(w_0-x')\,dw_0.
```

Since $`\int_{\mathbb R^3} h_0(x')\int_{\{H_{0,\delta}(w_0)=0\}} k_\delta(w_0-x')\,dw_0\,dx'=\int_{\{H_{0,\delta}=0\}} H_{0,\delta}(w_0)\,dw_0=0`$, the remaining integral equals $`1`$ for a.e. $`x'`$ with $`h_0(x')>0`$ (and everywhere when $`h_0`$ is continuous), so the first marginal is identically $`h_0`$. By the exact same calculation integrating $`x'`$ and $`w_0`$ first, the second marginal is identically $`h_1`$.

**Kinetic bound.** Write $`\sqrt{p_{0,\delta}(x',y')}=\|\Psi_\delta(x',y';\cdot,\cdot)\|_{L^2(\Omega_\delta,\,\nu_\delta\,dw_0\,dw_1)}`$ where

```math
 \Psi_\delta(x',y';w_0,w_1)
 = \frac{\sqrt{h_0(x')\,k_\delta(w_0-x')}}{\sqrt{H_{0,\delta}(w_0)}}\,
   \frac{\sqrt{h_1(y')\,k_\delta(w_1-y')}}{\sqrt{H_{1,\delta}(w_1)}}.
```

Applying the same difference-quotient argument as in Section 3 to $`D_{x'_j}^t\sqrt{p_{0,\delta}}`$ ($`j=1,2,3`$, $`t\ne 0`$), the reverse triangle inequality in $`L^2(\Omega_\delta,\,\nu_\delta\,dw_0\,dw_1)`$ gives

```math
 \big|D_{x'_j}^t\sqrt{p_{0,\delta}}(x',y')\big|^2
 \le \iint_{\Omega_\delta}\nu_\delta(w_0,w_1)\,
 \frac{\big|D_{x'_j}^t\big(\sqrt{h_0(x')}\sqrt{k_\delta(w_0-x')}\big)\big|^2}{H_{0,\delta}(w_0)}\,
 \frac{h_1(y')\,k_\delta(w_1-y')}{H_{1,\delta}(w_1)}\,dw_0\,dw_1.
```

Integrating over $`y'\in\mathbb R^3`$ eliminates the second factor, and integrating over $`\{H_{1,\delta}(w_1)>0\}`$ replaces $`\nu_\delta`$ by $`H_{0,\delta}(w_0)`$, canceling both denominators identically before sending $`t\to 0`$. Enlarging $`\{H_{0,\delta}>0\}`$ to $`\mathbb R^3`$ and applying the discrete product rule and $`L^2`$ difference-quotient bounds just as in Section 3 gives, uniformly in $`t\ne 0`$,

```math
 \sum_{j=1}^3\iint_{\mathbb R^6}\big|D_{x'_j}^t\sqrt{p_{0,\delta}}(x',y')\big|^2 dx'\,dy'
 \le 2\int_{\mathbb R^3}|\nabla\sqrt{h_0}|^2 + 2\delta^{-2}m_0\int_{\mathbb R^3}|\nabla\sqrt k|^2,
```

and symmetrically for $`D_{y'_j}^t\sqrt{p_{0,\delta}}`$ with $`h_1`$ in place of $`h_0`$. Sending $`t\to 0`$ establishes $`\sqrt{p_{0,\delta}}\in H^1(\mathbb R^6)`$ and

```math
 \delta^2\int|\nabla\sqrt{p_{0,\delta}}|^2
 \le 2\delta^2\sum_{i=0}^1\int|\nabla\sqrt{h_i}|^2+
 4m_0\int|\nabla\sqrt k|^2 .
```

**Potential bound.** Substituting $`\nu_\delta`$ into the displayed formula for $`p_{0,\delta}`$ shows that every nonzero contribution satisfies $`|w_0-x|<\delta`$, $`|w_0-x'|<\delta`$, $`|w_1-T(x)|<\delta`$, and $`|w_1-y'|<\delta`$, hence $`|x'-x|<2\delta`$ and $`|y'-T(x)|<2\delta`$. In particular, the support of $`p_{0,\delta}`$ stays off collisions for $`4\delta<d_*/2`$. For the potential use a Taylor expansion from the old graph point $`(x,T(x))`$. The Coulomb Hessian is uniformly bounded on the connecting segment. Each dual remainder at an old point $`a\ne0`$ is bounded by $`C\delta^2(1+1/|a|)`$. Indeed for $`|a|\ge4\delta`$ this follows from (1), and otherwise Lipschitz continuity bounds the remainder by $`C\delta\le4C\delta^2/|a|`$. All first derivatives cancel at the old graph point. Integrating against $`h_0(x)\,dx`$ (and using $`h_1=T_\#h_0`$) gives

```math
 \limsup_{\delta\downarrow0} E_\delta(p_{0,\delta})
 \le C_3\sum_{i=0}^1\int(1+1/|a|)h_i(a)\,da . \tag{6}
```

The constant is independent of the division into patches. The derivatives of the cutoff densities need only be finite for each fixed division.

## 6. Assembly and order of limits

Exhaust the punctured space by compact annuli. For a given annulus take a finite family of the neighborhoods of Section 4 covering it. Use nonnegative smooth functions $`\theta_j`$ compactly supported in those patches, together with $`\theta_0`$ vanishing on the annulus and one near zero and infinity, with $`\sum_{j\ge0}\theta_j^2=1`$. Such a family is obtained from nonnegative bump functions covering the annulus and a smooth function for the complement, dividing each by the square root of their sum of squares. Put $`h_j=\theta_j^2\mu`$. For the remainder of Section 5 use $`h_0`$ and its image $`\theta_0(T(\cdot))^2\mu`$ (the latter is denoted $`h_1`$ only within Section 5). Their square roots are in $`H^1`$ since the cutoffs are constant at both ends and $`\sqrt\mu`$ has finite Dirichlet integral.

Sum the patch plans from Section 3 and the remainder plan. The marginals are exactly $`\mu`$ and $`T_\#\mu=\mu`$ at every sufficiently small $`\delta`$. Symmetrize and use the singlet of Section 2. First send $`\delta`$ to zero for this **fixed finite family**. By subadditivity, (4) and (6), the upper limit is at most

```math
 Z[\rho]+\eta+
 C_3\int\left(2+1/|x|+1/|T(x)|\right)\theta_0(x)^2\mu(x)\,dx.
```

The weight is integrable by invariance of $`\mu`$ and local integrability at the origin. Exhausting by annuli kills the last term by domination, independently of patch refinements. Letting $`\eta`$ tend to zero proves the matching upper bound. Combined with Section 2 this gives the asserted limit for the full radial class.

## Checks

Run `python3 check.py` using standard Python 3. The script checks the directional Hessian blocks, covariance balance and a discrete posterior marginal identity with exact rational arithmetic. It also compares independent derivative formulas on the Gaussian example using floating point. The proof above does not use numerical convergence.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. See the [redacted Codex session trajectory](trace/session_trajectory_redacted.jsonl) (and the earlier remote-command extract [trace/events.jsonl](trace/events.jsonl)) for time-stamped reasoning summaries, literature consultations, remote commands, and verification results selected for this problem, with unrelated work, provider-encrypted reasoning blobs, and private paths omitted/redacted.
