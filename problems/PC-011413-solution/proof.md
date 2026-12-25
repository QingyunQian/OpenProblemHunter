# The integrated trapezoid error starts at order four

Take period one, the fixed points at $`q_1=0,1/2`$ with $`p_1=0`$, and $`K_1=8`$. Use the lobe convention in which the left endpoint is the continuation of $`0`$ and the right endpoint the continuation of $`1/2`$. For **every** admissible barrier as in the question with these endpoints, the integrated difference (true minus NHIM-only) is

```math
\boxed{-\frac{\xi^4}{4\pi^2}
 \left(\frac{769\sqrt 6}{9732096}+\frac{31\sqrt 2}{163840}\right)
 +O(\xi^6).}
```

In particular the proposed normalization fails whenever the stipulated barrier exists at these parameters and nonzero sufficiently small coupling. This is a statement about the integrated formula, independent of how one interpolates the graphs. A second-order check misses the effect.

**Regularity scope.** I construct actual barriers with any prescribed *finite* differentiability $`C^r`$, with the coupling bound allowed to depend on $`r`$. The calculation applies verbatim to a $`C^\infty`$ barrier given as in the question. I do not assert the existence of a $`C^\infty`$ interpolating graph for one fixed nonzero coupling solely from finite-order normal hyperbolicity. If smooth is read as requiring an unconditional $`C^\infty`$ existence example, that additional issue is left open.

## 1. Removal of the barrier from the integral

In the original unit-period coordinates write $`(q,p,u,v)=(q_1,p_1,q_2,p_2)`$, $`Q=q+p`$, $`U=u+v`$. With $`\alpha=p\,dq\wedge du\wedge dv`$ one has exactly

```math
F^*\alpha-\alpha=d(G\,du\wedge dv).
```

Indeed $`dV_U(Q,U)`$ is killed by $`dQ\wedge dU`$, and $`dU\wedge dv=du\wedge dv`$. Integrate over the preimage face of the lobe, oriented from left to right over the parameter torus. Its image is the corresponding barrier face, and Stokes gives the integral of $`G_R-G_L`$ over the two endpoint graphs. Equivalently this is the total flux formula (18) of [the original analysis](https://arxiv.org/pdf/2210.09863). Area in a section is given by the difference of the two $`p\,dq`$ integrals along faces traversed in the same sense. There is no requirement that the preimage arc itself be a graph over $`q`$. The true integrated flux contains **no** trapezoids. It remains to compute their two separate torus averages in (C5)–(C6).

To check admissibility at finite regularity, the two normal traces at zero coupling are $`2+8`$ and $`2-8`$. The tangent shear and its inverse have only polynomial growth under iteration. Thus the product tori are $`r`$-normally hyperbolic for any fixed finite $`r`$ (or rescale the tangent norm to make the one-step shear as close to an isometry as needed). Persistence gives nearby graph tori of any specified finite order for sufficiently small coupling. For joint parameter regularity add a frozen circle coordinate $`t`$, use coupling $`h\sin t`$, and apply the same theorem on the product with this circle at small $`h`$. Slice the resulting graph near $`t=0`$ and use $`\xi=h\sin t`$ as coordinate. Local uniqueness identifies it with the continuation. See Berger and Bounemoura, [Corollary 2.2](https://arxiv.org/pdf/1109.3280). Fix an order at least eight for the expansions.

At zero coupling take $`p=0`$. For small coupling let $`p=P(q,u,v)`$ be the sum of the two endpoint momentum functions multiplied by disjoint periodic cutoffs in $`q`$ equal to one near their respective unperturbed positions. This contains both graphs and is small in $`C^1`$. On it the condition that the image also lie on the barrier is a $`C^1`$-small perturbation of $`8\sin(2\pi q)/(2\pi)=0`$. Uniformly on the torus there are exactly two simple zeros, already supplied by the invariant graphs. In any fixed $`(u,v)`$ section the entire preimage curve has the embedding parameter $`Q`$, with

```math
U=u+v,\quad p=P(Q,U,v-V_U(Q,U))+V_Q(Q,U),\qquad q=Q-p.
```

Its two arcs and the barrier arcs continue the two lobes transversely. At zero coupling the lift from 0 to $`1/2`$ closes without winding and gives the positive exit area (the preimage arc has $`p<0`$ in the interior). This persists. The construction establishes nonvacuity for each fixed finite order and does not exchange the quantifiers on $`r`$ and $`\xi`$.

## 2. Centering the kick

For the remaining calculation use radians for **all four** coordinates. Subtract the relevant fixed angle from the first angular coordinate and call the displacement $`x`$, its outgoing momentum $`p`$, the second angle $`u`$ and its outgoing momentum $`v`$. Use

```math
(k,e)=(8,\xi)\quad\text{or}\quad(-8,-\xi),\qquad
 g=k\sin x+e\sin(u+x),\quad h=e\sin(u+x).
```

Both factors of a trapezoid are now in radians, so divide its mean by $`4\pi^2`$ at the end. Write the graph in *centered* coordinates

```math
w=v-h/2,\qquad x=X(u,w),\qquad Z(u,w)=p-g/2 .
```

The change of parameter is invertible for small coupling. Reversal at a site preserves position and sends $`(p,v)`$ to $`(g-p,h-v)`$. This reverses the drift-then-kick map, and preserves each nearby torus by uniqueness. Thus $`X`$ is even and $`Z`$ odd in $`w`$.

At fixed $`(u,v)`$ let $`w_-,w_+`$ be the near-identity solutions of

```math
w_-=v-h(X(u,w_-),u)/2,\qquad
 w_+=v+h(X(u,w_+),u)/2 .
```

The true endpoint uses $`w_-`$. The tilde endpoint is reached with **incoming** second momentum $`v`$ from $`u-v`$, so its centered coordinate is $`w_+`$. Their outgoing first momenta are $`Z_\pm+g_\pm/2`$ with the corresponding arguments. The $`g_-+g_+`$ part of the averaged trapezoid cancels: under $`v\mapsto-v`$ the two $`X`$ values exchange and their difference reverses sign. Therefore in radians its exact mean is

```math
I(k,e)=\frac12\left\langle(X_--X_+)(Z_-+Z_+)\right\rangle_{u,v}.
```

The average here and below uses flat normalized Lebesgue measure, not the induced symplectic area of an invariant graph.

## 3. Two jets suffice

In this section a prime denotes differentiation in the second argument. Define

```math
y=\cos w,\quad A=(2y-2-k)^{-1},\quad
 B=\frac{A(1-y)-A'(\sin w+\sin 2w)}{2(2\cos 2w-2-k)} .
```

Both denominators stay away from zero. Uniformly, with the derivatives used below,

```math
\begin{aligned}
 X(u,w)&=e A\sin u+e^2 B\sin 2u+O(e^3),\\
 Z(u,w)&=e A\cos u\sin w+e^2 Z_2(u,w)+O(e^3),\\
 Z_2&=B\sin 2w\cos 2u-\tfrac12 A\sin^2u\sin w\\
 &\hspace{7mm}+\tfrac12 A'\{\sin^2u(\cos w+\cos^2 w)+\cos^2u\sin^2 w\}.
 \end{aligned}
```

For verification, the neighboring angles are $`u_\pm=u\pm w+h/2`$, and the centered momenta there are $`w\pm(h+h_{\rm neighbor})/2`$. Thus to first order their momentum shifts are $`\pm e(\sin u+\sin(u\pm w))/2`$. Substitute in the neighboring graph values $`X_{\rm next},X_{\rm prev}`$. Their sum is $`2X+g`$ and half their difference is $`Z`$. At first order the sum equation is

```math
X_1(u+w,w)+X_1(u-w,w)-(2+k)X_1(u,w)=\sin u.
```

At second order the right side for $`X_2`$ is
$`\{A(1-y)-A'(\sin w+\sin 2w)\}\sin(2u)/2`$.
The homogeneous operator has trivial kernel by $`|2+k|>2`$ and the supremum norm. This gives the displayed coefficients and the difference gives $`Z_2`$.

In the exact mean, evaluate functions on the right below at $`(u,v)`$. Since $`h=e\sin u+e^2 A\sin u\cos u+O(e^3)`$ and $`\partial_v h=O(e^2)`$ along the graph, Taylor expansion gives

```math
X_--X_+=-h\,X'+O(e^4),\qquad
 \tfrac12(Z_-+Z_+)=Z+O(e^3).
```

The cubic term integrates to zero. In fact $`I`$ is even in $`e`$ by translation of $`u`$ by $`\pi`$. Averaging the quartic term in $`u`$ uses

```math
\langle\sin^2 u\,Z_2\rangle_u=
 -B\sin 2v/4-3A\sin v/16+A'(3y+2y^2+1)/16 .
```

Before integrating by parts the quartic coefficient is the negative $`v`$-average of

```math
AB'\sin v/4+A^2 A'\sin v/8+A'\langle\sin^2 u\,Z_2\rangle_u.
```

Integrate the $`B'`$ term by parts. With $`y=\cos v`$, $`J=A'\sin v=2(1-y^2)A^2`$ one obtains $`I=e^4\langle L_k\rangle_v+O(e^6)`$, where

```math
L_k=\tfrac14B[J(1+2y)+Ay]
   +J(-A^2/8+3A/16)
   -(1-y^2)A^4(3y+2y^2+1)/4 .
```

In particular one does not need to solve third or fourth order cohomological equations.

## 4. Exact evaluation and check

The two rational functions reduce to

```math
\begin{aligned}
 L_8={}&-\frac{4y+9}{1408(y^2-3)}+\frac1{352(y-5)}
 +\frac3{128(y-5)^2}+\frac7{16(y-5)^3}+\frac3{8(y-5)^4},\\
 L_{-8}={}&-\frac{2y-1}{640(y^2+1)}+\frac1{320(y+3)}
 +\frac5{128(y+3)^2}-\frac3{16(y+3)^3}+\frac1{8(y+3)^4}.
 \end{aligned}
```

For $`|a|>2`$ the tangent half-angle substitution gives
$`\langle(a-2\cos v)^{-1}\rangle=\operatorname{sgn}(a)/\sqrt{a^2-4}`$.
Use derivatives in $`a`$ for higher powers, and $`4y^2=2+2\cos 2v`$ for the quadratic denominators (odd numerators integrate to zero). The means are respectively

```math
-769\sqrt6/9732096,\qquad 31\sqrt2/163840 .
```

The signed difference is $`I(8,\xi)-I(-8,-\xi)`$ divided by $`4\pi^2`$, proving the formula at the start.

[check.py](check.py) reproduces the exact integrations. Independently it solves a truncated two-sided recurrence for both the actual point and its predecessor at $`(u-v,v)`$, pushes the latter forward and integrates the original trapezoid. At $`\xi=0.01`$ the two measured ratios in radians are $`-0.0001935404`$ and $`0.0002675771`$ against the exact limits $`-0.0001935511`$ and $`0.0002675819`$. This check is supplementary to the expansion.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
