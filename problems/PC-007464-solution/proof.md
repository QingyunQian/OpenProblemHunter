# A two-variable representation of the full three-loop wheel

**Rigidity is at most two.** I reduce the uncut scalar integral to the holomorphic measure of a K3 surface times multiple polylogarithms (MPLs) of weight at most four on that surface. The reduction below uses all integration terms and endpoints. A residue argument alone would not justify dropping a variable in the full integral.

I use (3.8)–(3.10), equivalently (C.25)–(C.27), of [Embedding Feynman Integral (Calabi-Yau) Geometries in Weighted Projective Space](https://arxiv.org/pdf/1910.01534) for the wheel (3.7). Write its numerator as $`n_0`$ and its three denominator factors as $`f_i`$. Keep their nine $`u_i,v_i,w_i`$ generic. Begin on the positive Euclidean branch. All changes of order before partial fractioning are justified by positivity and convergence. The original graph is finite at separated Euclidean points. For instance an internal pair coincidence has a single inverse squared distance in four relative dimensions and the triple has degree six in eight relative dimensions. At an external point only one further incident singular factor is possible, with four further integration dimensions. Infinity is handled by conformal inversion around an ordinary point. The answer elsewhere is by continuation from this branch.

## 1. Removing the inhomogeneous scale

Put

```math
g=1+\gamma_2,\qquad
 (\alpha_1,\alpha_2,\beta_1,\beta_2,\gamma_1)
 =(gX,gY,gBq,gB(1-q),g^2 H).
```

Here $`g>1`$, $`0<q<1`$, and $`X,Y,B,H>0`$. Define

```math
\begin{aligned}
 k&=1+(w_3-1)q,& l&=u_3v_1v_2q(1-q),\\
 r&=v_1(q+u_2(1-q)),& b&=u_3v_1(q+u_2w_1(1-q)),\\
 c&=u_1w_2,& d&=u_1u_2v_1v_3,\\
 U&=X(1+Y+B)+Y,& V&=YBk+B^2l .
 \end{aligned}
```

The key polynomial identities are

```math
\begin{aligned}
 f_1/g &= X+Y+gXY,\\
 f_2/g^2 &= U+cV+rB+dH,\\
 f_3/g^4 &= U(V+Bk)+BV+B^2l+H(U+u_1 V+bB).
 \end{aligned}\tag{1}
```

The absolute Jacobian is $`Bg^6`$. Thus the $`g`$ integration gives

```math
\int_1^\infty\frac{dg}{g(X+Y+gXY)}
 =\frac1{X+Y}\log\frac{X+Y+XY}{XY}.
```

The other two scaled factors in (1) are independent of $`g`$.

## 2. Separating the two quadratic denominators

Change $`(X,Y)`$ to $`(U,V)`$ at fixed $`B,q`$, with Jacobian $`Bk(1+Y+B)`$ in this direction. Next set

```math
U=Bav,\qquad V=Bv,\qquad H=Bh,\qquad B=tv.
```

Thus the Jacobian from $`(a,v,h,B)`$ to $`(U,V,H,B)`$ is $`B^3v`$ before the last $`B`$ substitution. Write

```math
y=\frac{1-lt}{k},\qquad
 Y=vy,\qquad X=\frac{Bav-Y}{1+Y+B}.
```

Positivity is exactly $`a,v,h>0`$ and

```math
L=\frac1{kav+l}<t<T=\frac1l.
```

The scaled second and third factors in (1) become $`B(A+dh)`$ and $`B^2(C+Jh)`$ where

```math
A=(a+c)v+r,\qquad J=(a+u_1)v+b,\qquad
 C=av^2+(ak+1)v+l .
```

Define

```math
\begin{aligned}
 Q(t)&=k^2at+(1-lt)(1+(k-l)t),\\
 W&=\frac{ak+1+av}{l(1+av)},\qquad K=\frac{k(1+av)}{kav+l}.
 \end{aligned}
```

One has $`(X+Y)(1+Y+B)=v^2 Q(t)/k^2`$ and

```math
\frac{X+Y+XY}{XY}= K\frac{t(W-t)}{(t-L)(T-t)} .
```

Combining all Jacobians, the original integral divided by $`n_0`$ is now

```math
\int_0^1 dq\int_0^\infty da\int_0^\infty dv\
 \left[\int_L^T \frac{k\,dt}{Q(t)}
       \log\left(K\frac{t(W-t)}{(t-L)(T-t)}\right)\right]
 \left[\int_0^\infty\frac{dh}{(A+dh)(C+Jh)}\right].
 \tag{2}
```

In particular no integration domain in (2) was replaced by a residue contour.

## 3. The $`h,t,v`$ integrations are polylogarithmic

Put

```math
D=(ak+1)^2-4al,\qquad P(v)=A J-d C,\qquad E=\operatorname{disc}_v P.
```

The $`h`$ bracket is $`\log(AJ/(dC))/P(v)`$ with its removable limit at $`P=0`$. The discriminants of $`Q`$ in $`t`$ and $`C`$ in $`v`$ are respectively $`k^2 D`$ and $`D`$. Let $`t_\pm`$ be the roots ordered by $`Q'(t_\pm)=\pm k\sqrt D`$. For any $`x`$ write $`z_x=(x-L)/(T-L)`$. Let $`G(a_1,\ldots,a_j;z)`$ denote the MPL with kernels $`dw/(w-a_i)`$, integrated from zero, with $`G(0;z)=\log z`$. Define

```math
\begin{aligned}
 \Phi(\rho)={}&
 \log\big(K(-z_0) z_W\big)\,G(\rho;1)
   +G(\rho,z_0;1)+G(\rho,z_W;1)\\
   &-G(\rho,0;1)-G(\rho,1;1),\\
 M(v)={}&\Phi(z_{t_+})-\Phi(z_{t_-}).
 \end{aligned}
```

Partial fractions and the variable $`(t-L)/(T-L)`$ give the first bracket in (2) as $`M(v)/\sqrt D`$. On the positive branch $`0<L<T<W`$ and $`Q`$ has no zero in the integration interval. These formulas also prescribe the analytic branches of the logs by the original real integral.

The important remaining step is that all $`v`$ letters split over

```math
\mathcal K=\mathbb C(u_i,v_i,w_i,a,q)(\sqrt D,\sqrt E).
 \tag{3}
```

For completeness, differentiate a variable-letter MPL with fixed endpoints. The resulting lower-weight MPLs multiply logarithmic differentials of differences between letters and endpoints. This follows by moving a differentiated kernel to its two neighbors by integration by parts, with endpoint regularization for coincident letters. Thus to treat $`M`$ as a hyperlogarithm in $`v`$ one needs only zeros and poles of differences among

```math
0,\ L,\ T,\ W,\ t_+,\ t_-
```

and zeros and poles of $`K`$. The common change of scale to $`z_x`$ adds just $`T-L`$. Here only $`L,W`$ move with $`v`$, and each is fractional linear. The only potentially new quadratic is

```math
W-L=\frac{ka\,C}{l(1+av)(kav+l)} .
```

It produces the **same** $`\sqrt D`$. The $`h`$ bracket introduces $`A,J,C,P`$ and hence only $`\sqrt E`$ in addition. In particular the $`v`$ dependence of the MPLs left by the $`t`$ integration has not been ignored.

More explicitly order $`v_\pm`$ by $`P'(v_\pm)=\pm\sqrt E`$. Define the weight-at-most-four MPL $`\mathcal B(a,q)`$ by the following word operations:

1. Expand $`M(v)`$ and $`\log(AJ/(dC))`$ as hyperlogarithms based at any ordinary $`v_*>0`$. Use the differential rule above recursively, starting with their explicit MPL values at $`v_*`$. Split each $`d\log`$ of a rational function into its signed sum of simple letters. The constants at $`v_*`$ use only MPLs with arguments in (3).
2. Shuffle the two words, retaining their coefficients. Prepend $`v_+`$ to each resulting word and subtract the same word with $`v_-`$ prepended.
3. Evaluate at infinity minus zero with common endpoint limits. Equivalently take regularized constant terms of the summed primitive. If a split letter lies on the path, deform consistently and combine before taking the limit. In particular the apparent poles of the $`h`$ bracket on the positive axis cancel. Inversion $`v\mapsto1/v`$ at infinity needs no further extension of (3).

This prescription is simply the MPL primitive against $`d\log((v-v_+)/(v-v_-))=\sqrt E\,dv/P(v)`$. It leaves no unknown integration constants. Isolated degeneracies of the partial fractions can be treated by taking limits of (2). It follows that

```math
\boxed{\quad
 W^{(3)}= n_0 \int_0^1 dq\int_0^\infty da\
       \frac{\mathcal B(a,q)}{\sqrt D\,\sqrt E}.
 \quad} \tag{4}
```

Exchanging a root ordering changes the corresponding numerator and denominator signs together. The two-variable domain and sheet are the ones inherited from (2).

## 4. The common surface is a K3

Both $`D`$ and $`E`$ have bidegree $`(2,2)`$ in $`(a,q)`$ after homogenization on $`S=\mathbb P^1\times\mathbb P^1`$. Explicitly

```math
E=\big((a+c)b+(a+u_1)r-d(ak+1)\big)^2
 -4\big((a+c)(a+u_1)-da\big)(rb-dl).
```

The two curves are generically smooth and transverse. Here is an exact open-set check. At

```math
(u_1,u_2,u_3,v_1,v_2,v_3,w_1,w_2,w_3)=(2,3,5,7,11,13,17,19,23)
```

their binary quadratic discriminants in $`a`$ are squarefree of degree four in $`q`$. Thus there is no fiber on which any one quadratic vanishes identically (that would give a multiple discriminant zero). Simple branch points and no branching over $`q=\infty`$ give smooth curves, including in the $`a=\infty`$ chart. The binary resultant in $`a`$ is squarefree of degree eight in $`q`$. There are therefore eight distinct base values with intersection, exhausting intersection number eight. This proves transversality. The tests are reproduced in `check.py`, together with (1), the Jacobian factors and the letter calculation. Only genericity is being certified by this sample. The positivity argument uses the open Euclidean region.

Take the simultaneous cover

```math
\pi:\ \mathcal S=\{y_1^2=D,\ y_2^2=E\}\longrightarrow S
```

with $`y_i`$ coordinates in $`\mathcal O(1,1)`$. It is connected since the branch divisors are distinct with independent square classes. It is smooth also at crossings, where $`y_1,y_2`$ are local parameters. Adjunction gives trivial canonical bundle, since $`K_S=\mathcal O(-2,-2)`$ and the two covering line bundles add $`(2,2)`$. Moreover

```math
\pi_*\mathcal O_{\mathcal S}
 =\mathcal O\oplus\mathcal O(-1,-1)^{\oplus2}\oplus\mathcal O(-2,-2)
```

has zero first cohomology by Künneth. Hence $`\mathcal S`$ is a K3 surface, with holomorphic form $`dq\wedge da/(y_1y_2)`$. The simultaneous cover is useful because the MPLs may use the roots separately.

Thus one K3 supplies the remaining algebraic geometry in (4). This is sufficiency in the rigidity sense of the question. The full amplitude is a relative integral with MPL insertions. A formula as a constant linear combination of bare closed K3 periods is a different assertion. Nor is a lower bound ruling out every further integration required for the upper bound proved here.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
