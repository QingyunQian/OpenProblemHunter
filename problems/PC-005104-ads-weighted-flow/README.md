# PC-5104 | A weighted flow inequality with angular scalar fields

We obtain the sharp Schwarzschild–AdS bound for a nonspherical class, including angularly varying scalar fields and also allowing extrinsic curvature. The extra hypotheses are a smooth foliation with specified behavior at infinity and an integral condition on angular variation. We prove neither the existence of such a flow on arbitrary data nor the unrestricted conjecture.

Use $`L=1`$, $`8\pi G=1`$ in the constraints and mass parameter $`M`$ such that the Schwarzschild metric coefficient is $`1+r^2-M/r`$. We combine the spherical superpotential square of [arXiv:2611.21722, §3.3](https://arxiv.org/pdf/2611.21722) with the flow geometry of [Malec, Mars and Simon](https://arxiv.org/pdf/gr-qc/0201024). The new feature is a **ray-dependent** integrating factor. Its angular cost can be paid by the tangential scalar energy.

## Hypotheses and statement

On the exterior suppose there are spherical leaves $`r>r_0`$ in coordinates

```math
 g=u^2dr^2+r^2h(r),\qquad \partial_r dA_h=0,\qquad \int dA_h=4\pi .
```

This is inverse mean curvature flow parametrized by area radius. Write $`H=2/(ru)`$, $`p=\operatorname{tr}_S K`$ for extrinsic curvature $`K`$, $`\alpha=p/H`$, and $`G=r^2(H^2-p^2)/4`$. Require $`|\alpha|<1`$ outside and $`G\to0`$ uniformly at the inner MOTS. Let $`D,\Delta,\mathcal K`$ denote the leaf gradient, Laplacian and Gauss curvature for $`h`$, and use averages with $`dA_h/(4\pi)`$. Suppose the leaves approach the specified round mass chart with

```math
 r(1+r^2-G)\ \text{uniformly bounded},\qquad
 \lim_{r\to\infty}\langle r(1+r^2-G)\rangle=M .
```

For example one can take the round-leaf chart with $`p=o(r^{-3/2})`$ and $`u^{-2}=1+r^2-m(\theta)/r+o(1/r)`$ in the energy frame. We impose this end condition explicitly in view of [Neves' convergence obstruction](https://arxiv.org/abs/0711.4335).

For the scalar map $`\phi`$ take the fast falloffs in the question and put

```math
 k=\frac r2|\partial_r\phi|^2,\qquad
 w(r,\theta)=\exp\left[-\int_r^\infty k(s,\theta)ds\right].
```

All scalar norms include the target metric. Assume smoothness in the open exterior with differentiated falloff and convergence of the following angular integral. Our sufficient condition is

```math
 \int_{r_0}^{\infty}\left\langle w\left[
 1-\mathcal K+\tfrac12|D\phi|^2
 -\tfrac14|D\log w|^2-\frac{|D\alpha|^2}{4(1-\alpha^2)}
 \right]\right\rangle dr\ \ge0 . \tag{1}
```

Then $`M\ge r_0+r_0^3`$. For instance (1) holds whenever $`\alpha`$ and the norm of the radial scalar derivative are constant on each leaf, by Gauss–Bonnet. This requires no symmetry of $`h`$ or of $`u`$. Below we verify (1) also with nonconstant radial derivative norm.

## The weighted identity

Use $`\nu=u^{-1}\partial_r`$ and let $`\chi,\Pi`$ denote the trace-free parts of the leaf second form and $`K|_{TS}`$ in the physical leaf metric. Let $`z=K_{\nu\nu}`$, $`\tau=K(\nu,\cdot)|_{TS}`$, treating $`\tau`$ as a covector with norm for $`h`$ unless indicated. Write $`L_u=D\log u`$. Choose the momentum sign $`j=\operatorname{div}(K-(\operatorname{tr}K)g)`$ and scalar momentum $`\pi`$ so $`j_\nu=\pi\cdot\nu\phi`$. The constraint density is

```math
 \mu=\tfrac12(|\pi|^2+|\nu\phi|^2+r^{-2}|D\phi|^2)+V .
```

For transparency the radial identities before weighting are

```math
 \begin{aligned}
 (r u^{-2})'&=\mathcal K-u^{-1}\Delta u-\tfrac{r^2}2(R_g+|\chi|^2),\\
 R_g/2&=\mu-zp-p^2/4+r^{-2}|\tau|^2+|\Pi|^2/2,\\
 j_\nu&=-\nu p+H(z-p/2)-\chi:\Pi+
 r^{-2}(\operatorname{div}_h\tau+2\tau\cdot L_u).
 \end{aligned} \tag{2}
```

The first follows by inserting $`\partial_r H=-\Delta_{r^2h}u-u(|{\rm II}|^2+\operatorname{Ric}(\nu,\nu))`$ in Gauss' equation. The others are the Hamiltonian and normal momentum equations, using $`\nabla_\nu\nu=-\nabla_{r^2h}\log u`$. Tensor contractions of $`\chi,\Pi`$ use the physical metric.

Subtract $`(r^3p^2/4)'`$ from the first line and use the last two. With $`Y=rG`$ one obtains

```math
 \begin{aligned}
 Y'+kY={}&\mathcal K-u^{-1}\Delta u-r^2 V-\tfrac12|D\phi|^2\\
 &-|\tau|^2-\alpha(\operatorname{div}_h\tau+2\tau\cdot L_u)-r^2 B,\\
 B={}&\tfrac12|\pi-\alpha\nu\phi|^2+
 \tfrac12(|\chi|^2+|\Pi|^2-2\alpha\chi:\Pi)\ge0 .
 \end{aligned}
```

Indeed the remaining radial scalar energy is $`r^2(1-\alpha^2)|\nu\phi|^2/2=kY`$.

Use $`A=r^3-r_0^3`$ and differentiate

```math
 C(r)=\left\langle w\big[r-r_0+A P(\phi)^2-Y\big]\right\rangle .
```

Since $`w'=kw`$, the radial potential and derivative terms in $`C'`$ are $`w`$ times

```math
 r^2(V+3P^2-2|\nabla_\phi P|^2)
 +2r^2\left|\nabla_\phi P+\frac{AP}{2r^2}\partial_r\phi\right|^2
 + k\left(r-r_0+\frac{A r_0^3}{r^3}P^2\right)\ge0 .
```

The $`r^2B`$ term is nonnegative too. In the remaining angular average integrate the two divergence terms by parts. With $`b=D\log w`$ the lapse and mixed terms become

```math
 \begin{aligned}
 &|L_u|^2+|\tau|^2+2\alpha\tau\cdot L_u
 -b\cdot L_u-(D\alpha+\alpha b)\cdot\tau\\
 &\quad=|L_u+\alpha\tau-b/2|^2+
 (1-\alpha^2)\left|\tau-\frac{D\alpha}{2(1-\alpha^2)}\right|^2
 -\frac{|b|^2}4-\frac{|D\alpha|^2}{4(1-\alpha^2)} .
 \end{aligned}
```

This proves that $`C'`$ dominates the integrand of (1). At the horizon $`C\to0`$ by regularity and $`0\le w\le1`$. At infinity $`w\to1`$ uniformly and $`r^3(P^2-1)=o(1)`$ by fast falloff and stationarity of $`P`$ at the vacuum. Integration proves the bound. The vacuum Schwarzschild solution attains it.

## Nonradial examples with potential below its vacuum value

Start with a time-symmetric Schwarzschild exterior, $`F_0=1+r^2-(r_0+r_0^3)/r`$. Keep $`h`$ unit round, $`K=\pi=0`$, and prescribe one scalar in normal coordinates by $`\phi=\varepsilon f(r)Y_1(\theta)`$ with $`f`$ a nonzero smooth bump in $`r_0<R_1<r<R_2`$, and $`Y_1`$ a first spherical harmonic. One can take $`P=1+\phi^2/4`$, $`V=2P_\phi^2-3P^2`$, so $`V''(0)=-2`$ and $`V<-3`$ off zero. The positive angular energy in (1) has integral of order $`\varepsilon^2`$. The negative cost is $`O(\varepsilon^4)`$ since $`D\log w=O(\varepsilon^2)`$ on $`[r_0,R_2]`$ and vanishes beyond. Thus (1) holds for small nonzero amplitudes.

For detail on realization, set $`u=F_0^{-1/2}v`$ with $`v=1`$ up to $`R_1`$. Equation (2) for $`K=0`$ is exactly

```math
 2rF_0 v_r=v^2\Delta v+(1+3r^2)(v-v^3)
 +v^3\big[\tfrac12|D\phi|^2+r^2(V+3)\big]
 +\tfrac12 r^2 F_0 v|\partial_r\phi|^2 .
```

On $`[R_1,R_2]`$ this is uniformly parabolic near $`v=1`$ and smooth dependence gives $`v=1+O(\varepsilon^2)`$ in each fixed smooth norm. Outside put $`b_0=r F_0`$, $`z_0=b_0(v-1)`$ and $`dt/dr=1/(2b_0)`$. Cancellation of the linear reaction gives

```math
 \partial_t z_0=v^2\Delta z_0-(b_0'/b_0)(3z_0^2+z_0^3/b_0).
```

The time interval is finite, the coefficients $`1/b_0,b_0'/b_0`$ are bounded and extend continuously to zero at its end. The small solution persists there by parabolic continuation (the maximum principle bounds $`|z_0|`$ by the small solution of a quadratic growth inequality, then uniform parabolic regularity applies). Thus $`z_0`$ has a smooth angular limit and $`u^{-2}=F_0-2z_0(\infty,\theta)/r+o(r^{-1})`$, giving the stated energy limit. Reflection symmetry of the squared source removes the spatial mass components. The inner collar is unchanged, and the closed form $`r_0^2 dA_h`$ of comass at most one calibrates the horizon against enclosures. This produces nonspherical data in the claimed class.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
