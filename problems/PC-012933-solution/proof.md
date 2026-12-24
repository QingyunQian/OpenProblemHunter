# Stationary scale symmetry in three dimensions and the role of chronology

**Answer to the stated question: no.** Timelikeness of the translation is weaker than the existence of a time function. Section 1 gives a strict null-energy counterexample with exactly two Killing fields. It does have closed timelike curves. This distinction matters for the intended physics, so Sections 2–5 prove a complementary rigidity result:

> On the full scale cylinder, with the usual global translation and dilation actions, **chronology** (no closed timelike curves) and the null energy condition force a single-valued conformal Killing *algebra of isometries* acting on boundary time. No extremal horizon, field Lagrangian, staticity or strict null energy condition is needed.

Here “full scale cylinder” means the normal form (2) below with the full ranges of its two noncompact coordinates. We justify this form for complete dilations and a global real translation coordinate over a cylindrical orbit space. Enhancement means existence of Killing vector fields with the stated brackets, not completeness of finite special conformal transformations on a single real-time patch. An internal Killing field may be added to the dilation when choosing the conformal triple.

Use signature $`(-,+,+)`$ and $`R_{ij}=\partial_l\Gamma^l_{ij}-\partial_j\Gamma^l_{il}+\Gamma^l_{ij}\Gamma^h_{lh}-\Gamma^h_{il}\Gamma^l_{jh}`$. For positive Newton constant the matter null energy condition in Einstein gravity is precisely $`R_{kk}\ge0`$ on null vectors, independently of the cosmological constant.

## 1. The counterexample

Take $`t,w\in\mathbb R`$, $`x`$ of period $`2\pi`$, and


```math
g=-(e^w dt+B(x)\,dx)^2+dw^2+dx^2,\qquad
 B(x)=3+\frac{\sin(Mx)}{10M},\qquad M=1000. \tag{1}
```


This is a smooth everywhere nondegenerate orthonormal coframe description. $`P=\partial_t`$ has norm squared $`-e^{2w}`$ and $`D=\partial_w-t\partial_t`$ preserves the coframe, with $`[D,P]=P`$. For any nonzero null vector normalize its coframe components to $`(1,a,b)`$, $`a^2+b^2=1`$. The Ricci contraction and scalar are


```math
R_{kk}=(b-B)^2+aB'\ \ge (2.9-1)^2-0.1>0,\qquad
 R=-2+B^2/2 .
```


For example, the Ricci matrix in this coframe has diagonal $`1+B^2/2,-1+B^2/2,B^2/2`$ and off-diagonal $`R_{01}=B'/2,\ R_{02}=-B,\ R_{12}=0`$. Define $`8\pi G T=\mathrm{Ric}-Rg/2+\Lambda g`$. This is a smooth conserved stress tensor solving Einstein's equation with the required energy condition. The question specifies no additional matter equation.

Every Killing field annihilates $`R`$, hence has zero $`x`$ component by density and continuity. Write it as $`T_0\partial_t+W\partial_w`$. The $`xx,tt`$ equations respectively give $`\partial_x T_0=0`$ and $`W=-\partial_t T_0`$. Then $`xw`$ forces $`\partial_w T_0=0`$ and $`tw`$ forces $`\partial_t W=0`$. This leaves only constant combinations of $`P,D`$, even locally. In particular no issue of multivalued continuation is needed to rule out the third generator.

The fixed-$`t,w`$ circles here are timelike. Even requiring the two individual coordinate directions other than time to be spacelike can be arranged, though **not** spacelike time slices. To see this, put $`w=y+f(x),\ t=s+e^{-y}h(x)`$ with $`f=\sin(Mx)`$, and


```math
c=\frac{\int e^{-f}B\,dx}{\int e^{-f}\sqrt{1+f'^2}\,dx},\qquad
 h'=e^{-f}(c\sqrt{1+f'^2}-B),\qquad h(0)=0 .
```


Integrate over one short period $`2\pi/M`$. The denominator is at least $`4/e`$, so $`0<c<1`$ and $`h`$ is periodic. Also $`e^f|h|\le 2e^2(3.1)(2\pi/M)<1`$. Thus $`g_{xx}`$ in the new chart is $`(1-c^2)(1+f'^2)>0`$ and $`g_{yy}=1-e^{2f}h^2>0`$. The chart preserves the translation and scaling forms. This change of labels does not remove the invariant causal defect. We make no claim of a physical causal holographic dual for (1).

## 2. Global scale coordinates and a sign lemma

For the complementary theorem put


```math
g=e^{2U(x)}\big[-(e^w dt+B(x)\,dx)^2+
 (dw+A(x)\,dx)^2+dx^2\big]. \tag{2}
```


Here $`x`$ has some period, the coefficients are smooth and periodic, and $`P,D`$ have the form in Section 1. To obtain (2), first use $`W=\log\sqrt{-g(P,P)}`$. Then $`DW=1`$ by the bracket. The projected dilation flow trivializes the translation orbit cylinder as $`\mathbb R_W`$ times its zero level, which is a connected circle by the topology of the cylinder. Transport a circle coordinate and a choice of time origin along this flow. In the resulting coordinates $`D=\partial_W-t\partial_t`$, since it scales the translation parameter by $`e^{-s}`$ at flow time $`s`$. The invariant one-forms are $`e^W dt,dW,dx_0`$. Complete the timelike square. The remaining positive quotient metric has form $`L^2(dW+A_0 dx_0)^2+H^2 dx_0^2`$, with all coefficients functions of $`x_0`$. Take $`U=\log L,\ w=W-U,\ dx=H\,dx_0/L`$. After extracting $`e^{2U}`$ a term proportional to $`dw`$ inside the time square is removed by shifting $`t`$ by a suitable periodic function times $`e^{-w}`$. These operations are global and leave the induced boundary dilation intact.

In the coframe inside the brackets in (2), use null vectors $`(1,\pm1,0)`$. Direct substitution gives


```math
R_{kk}=z_\pm^2+z_\pm'+U'z_\pm,\qquad z_\pm=\pm B-A .
```


A smooth periodic $`z`$ satisfying $`z'+(U'+z)z\ge0`$ either vanishes identically or has strict constant sign. Indeed multiply by the positive integrating factor for this first order inequality on the universal cover. At a zero, the previous and next copies of that zero force equality throughout the period. Thus each of $`B-A,B+A`$ has constant strict sign or vanishes identically.

## 3. Periodic null coordinates or a marginal orbit

A function $`u=t+e^{-w}a(x)`$ has null differential precisely when


```math
a'= B-Aa-b,\qquad a^2+b^2=1. \tag{3}
```


We seek periodic solutions with $`b`$ either identically zero or nowhere zero. We show there are two with everywhere distinct $`a`$ values, or one with $`|a|<1`$ and
$`\int(-A+a/b)\,dx=0`$.

* If $`B-A`$ and $`B+A`$ are nonzero of opposite signs, the vector field at $`a=-1,1`$ points inward at both ends or outward at both ends for either choice of $`b=\pm\sqrt{1-a^2}`$. Move each endpoint slightly inside. Forward or backward flow preserves the resulting interval and its period map has a fixed point. The solutions for the two choices cannot cross: their difference has the same strict derivative sign at every zero, impossible on a circle.
* If both vanish, take $`a=\pm1`$. If exactly one vanishes there is the corresponding constant solution $`a=\pm1`$. Reverse the time coordinate if necessary to make $`B>0`$ (changing $`B`$ to $`-B`$). With positive square root the right side is strictly negative just inside the vanishing endpoint, because the square root dominates the linear term. It is positive just inside the opposite endpoint. The same interval argument supplies a second solution.
* It remains, after possibly reversing time, that $`B>|A|`$. Consider

```math
a'=f_\lambda(x,a)=B-Aa-\lambda\sqrt{1-a^2},\qquad \lambda\ge1.
```

For large $`\lambda`$ there is a periodic interior solution by using the left endpoint moved slightly inside and the barrier zero. The infimum $`\lambda_*`$ of parameters admitting a periodic interior solution is achieved: on bounded parameter ranges both extrema must be uniformly away from $`\pm1`$, since there $`f_\lambda`$ is strictly positive. Compactness follows from the differential equation. If $`\lambda_*>1`$ a solution at $`\lambda_*`$ must have multiplier one by smooth dependence and the implicit function theorem. The multiplier equals $`\exp\int(-A+\lambda_* a/\sqrt{1-a^2})\,dx`$.

Here chronology enters. In the multiplier-one case let $`r>0`$ be periodic with $`r'/r=A-\lambda_*a/\sqrt{1-a^2}`$. Along $`w=-\log r`$ the least future null travel time per circuit in increasing $`x`$ is the integral


```math
I_1=\int \left(\sqrt{(r'-Ar)^2+r^2}-Br\right)dx .
```


This follows directly from (2). Replacing $`r^2`$ under the radical by $`\lambda_*^2 r^2`$ gives $`I_{\lambda_*}=0`$: the radical equals $`-a(r'-Ar)+\lambda_*\sqrt{1-a^2}\,r`$, and integration by parts uses the equation for $`a`$. If $`\lambda_*>1`$ then $`I_1<0`$. Adding a strictly positive constant to the null travel-time derivative to make its integral zero gives a closed future timelike curve. This contradicts chronology. Thus $`\lambda_*=1`$.

At one, a multiplier-one solution gives precisely the marginal case in the claim. Otherwise a simple fixed point gives a second one: extend the right side smoothly outside a slightly shrunken interval, bounded and positive on both exterior strips and beyond. Displacement after one period is positive at both ends, and changes sign at a simple fixed point. Every fixed point lies strictly inside throughout its orbit by positivity on the exterior. Distinct solutions on this branch are disjoint by uniqueness. This finishes the alternatives. If time was reversed, flip the signs of both the translation and special conformal generator in the resulting triple to return to the original orientation.

## 4. Two solutions give enhancement

Use their null functions $`u,v`$ and $`q=u-v`$. These are global coordinates together with the circle, since $`q=e^{-w}(a_1-a_2)`$ has fixed nonzero sign. The gradients are independent null vectors. Their common orthogonal line is spacelike. Completing its square, translation and scale invariance and a circle arclength reparametrization give


```math
g=-2F(x)\frac{du\,dv}{q^2}
 +\left(dx+\frac{C(x)du+E(x)dv}{q}\right)^2,\qquad F>0 . \tag{4}
```


Indeed the inverse metric on the two differentials has vanishing diagonal, with negative off-diagonal since both evaluate to one on the timelike $`P`$. The new circle length coefficient before arclength adjustment depends only on the circle. Each of $`C,E`$ is either identically zero or nowhere zero: $`\nabla u`$ is proportional to $`Y=\partial_v-(E/q)\partial_x`$, and its original angular component is $`-e^{-w-2U}b_1`$, with the corresponding statement for $`X=\partial_u-(C/q)\partial_x`$ and $`v`$. Arclength changes the angular components by a positive factor.

For clarity the Ricci identities used here and below are included as reproducible tensor calculations in `check.py`. In (4),


```math
q^2 R_{XX}=-C C''+C C'F'/F-(C')^2+C',\qquad
 q^2 R_{YY}=-E E''+E E'F'/F-(E')^2-E'.
```


Where $`C`$ is nowhere zero the first inequality is a linear one-sided differential inequality for $`C'`$ with smooth periodic coefficient, by dividing by $`C`$ and writing $`(C')^2/C=(C'/C)C'`$. Its sign direction is fixed. A zero of $`C'`$ and its periodic copy force $`C'\equiv0`$ by an integrating factor. The same holds for $`E`$. With both constant, $`R_{XX}=R_{YY}=0`$. Nonnegativity on null vectors then gives $`R_{Xx}=R_{Yx}=0`$ by varying each null direction tangentially toward $`\partial_x`$ (the adjustment along the other null direction is quadratic). In fact


```math
2qF^2 R_{Xx}=C[(C+E)F'+FF''-(F')^2],\qquad
 2qF^2 R_{Yx}=-E[(C+E)F'-FF''+(F')^2].
```


If either constant is nonzero the equation for $`(\log F)'`$ is homogeneous first order, and periodicity at an extremum forces $`F`$ constant. If both vanish $`F`$ can remain arbitrary for the symmetry argument.

In both cases the following are Killing fields, by substitution:


```math
P=\partial_u+\partial_v,\quad
 D_*=-u\partial_u-v\partial_v+\tfrac12(C-E)\partial_x,\quad
 K=u^2\partial_u+v^2\partial_v+(-Cu+Ev)\partial_x .
```


Indeed the variation under the quadratic base field of the connection in (4) is $`Cdu-E\,dv`$, canceled by the vertical component. The brackets are $`[D_*,P]=P,\ [P,K]=-2D_*,\ [D_*,K]=-K`$. They are single-valued and induce $`1,-t,t^2`$ on the boundary, since $`u,v\to t`$ and the angular change contributes only order $`e^{-w}`$ to $`t`$.

## 5. The marginal case

Set $`u=t+e^{-w}a(x)`$ and $`r=e^{-w}\eta(x)`$ where $`\eta>0`$ is periodic and $`\eta'/\eta=-A+a/b`$. Equation (3) gives $`g^{-1}(du,du)=g^{-1}(du,dr)=0`$. Thus the circle direction at fixed $`u,r`$ is null and orthogonal to $`\partial_r`$, since it spans the line of $`\nabla u`$. By the scale action, after changing angular coordinate to normalize the nowhere-zero $`du\,dx/r`$ coefficient (allowing either orientation and a new period), we have


```math
g=-F(x)\frac{du^2}{r^2}+2G(x)\frac{du\,dr}{r^2}
 +H(x)\frac{dr^2}{r^2}+2\frac{du\,dx}{r},\qquad F,H>0 .
```


The Ricci component $`R_{xx}=-(\sqrt H)''/\sqrt H`$ forces $`H`$ constant by periodic concavity. As in Section 4 the mixed term with the orthogonal spacelike direction vanishes, $`R(\partial_x,r\partial_r)=G''/2=0`$, hence $`G`$ is constant. On null vectors with coframe components $`(1,s,(F-2Gs-Hs^2)/2)`$ in $`(du/r,dr/r,dx)`$, the Ricci contraction is quadratic or lower in $`s`$, with quadratic coefficient $`HF''/2`$. Thus $`F''\ge0`$, forcing $`F`$ constant.

Put $`y=x+G\log r`$ to remove the mixed radial term. The conformal triple is now


```math
P=\partial_u,\quad D_*=-u\partial_u-r\partial_r,\quad
 K=u^2\partial_u+2ur\partial_r-2Hr\partial_y .
```


It obeys the same brackets and Killing equations and is single-valued on $`r>0`$. In returning to $`t=u-r a(x)/\eta(x)`$ the angular coefficients are bounded at fixed boundary time and the correction vanishes as $`r\to0`$. This completes the chronological result, including the possibility of closed null curves.

The source's Appendix D allows time-space cross terms. The static result in Section 6.1 of the null-infinity paper and results assuming an extremal horizon do not supply the sign or shooting argument for the general stationary cylinder here. The negative answer uses only the explicit assumptions of PC-12933. The additional theorem explains what changes if time is intended to be a genuine temporal coordinate on the full cylinder.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
