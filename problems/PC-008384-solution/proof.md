# Two independently timed returns at a persistent contact

**Theorem.** Yes. In fact the new tangencies can be obtained arbitrarily near a regular parameter of the multiplier ratio where the primary contact has locally constant multiplicity. The saddle orbit can be kept the same. The new homoclinic orbit is different.

I use the convention in R. Dujardin, [Degenerate homoclinic bifurcations in complex dimension 2](https://arxiv.org/pdf/2306.08160), Sections 1 and 3.1. A tangency is a contact of distinct smooth curve germs of local intersection multiplicity $`k\ge 2`$. This includes all finite orders $`k-1`$. A whole coincident germ is a different condition. The proof implements a local return mechanism of the kind discussed after Corollary B.3 of that paper.

The [supplement](lattice.md) locates quadratic contacts with nonzero speed within these returns, with a local counting law for a separated selection of their parameters.

## 1. Charts and a passage estimate

Work on a small parameter disk with coordinate $`\lambda`$ centered at a point where

```math
r=-\log |u|/\log |s|
```

has nonzero differential. We can take the persistent contact to have constant multiplicity and holomorphic point there. Indeed, in a local graph representation prepare the difference by Weierstrass. On an open set where the number of distinct roots is maximal the roots separate into single distinct points of fixed multiplicities in disjoint disks. Each point is holomorphic by averaging its cluster with multiplicities. At least one multiplicity is greater than one by persistence. Nonconstancy of the real analytic ratio persists on every open set of a connected complex manifold. Choose the disk within this regular region, in a direction of variation. For a reduced complex space one may work on a regular patch of an irreducible component where the ratio varies, which exists by connectedness and continuity.

Take the local return $`F`$ of period $`p`$ at one phase of the saddle. Far enough back and forward on the original homoclinic orbit one obtains points on the local unstable and stable axes of this same phase. The finite intervening iterate $`G`$ of the original map need not have length divisible by $`p`$. This uses only a neighborhood of that finite orbit segment. Shrink all charts and parameter disks as needed.

We use the following local coordinates, with the first axis expanding,

```math
F(x,y)=(ux(1+xy A(x,y)),\,sy(1+xy B(x,y))).
```

All choices are holomorphic in the parameter. Straighten the two local invariant curves and linearize the restrictions by the one-variable Koenigs coordinates (the contracting inverse on the unstable curve). To check the rest of the normalization, write the current normal derivatives along the axes as $`u a(y)`$ and $`s b(x)`$ with $`a(0)=b(0)=1`$. Replace $`x,y`$ by $`x P(y),y Q(x)`$, where

```math
P(y)=\prod_{j\ge0} a(s^j y),\qquad
 Q(x)=\prod_{j\ge1} b(u^{-j}x)^{-1}.
```

The products converge locally uniformly and are units. The normal factors become $`a(y)P(sy)/P(y)=1`$ and $`b(x)Q(ux)/Q(x)=1`$. The axes retain their parametrizations. Each relative error therefore vanishes on both axes, as asserted.

For $`N`$ local returns prescribe $`x_N=X`$ and $`y_0=Y`$ in a small fixed bidisk. There is a holomorphic passage with

```math
x_0=U_N(X,Y)=u^{-N}(X+o(1)),\qquad
 y_N=V_N(X,Y)=s^N(Y+o(1)). \tag{1}
```

Indeed solve one step for $`(x_i,y_{i+1})`$ as a function of $`(x_{i+1},y_i)`$. At zero its derivative is diagonal with entries $`u^{-1},s`$. On a sufficiently small closed bidisk it contracts the sup norm with constant $`\rho<1`$ uniformly. Apply all these updates simultaneously on the finite string with the prescribed end data. This gives a unique fixed string and holomorphic dependence by uniform iteration. Since the first output vanishes at $`x_{i+1}=0`$ and the second at $`y_i=0`$, we get

```math
|x_i|\le \rho^{N-i}|X|,\qquad |y_i|\le \rho^i |Y|.
```

The sum of the absolute relative errors in the products for both coordinates is $`O(N\rho^N)`$. This proves (1), also with locally uniform derivative convergence of the rescaled maps by Cauchy's formula. All intermediate phases stay in the given domain by the initial choice of chart.

## 2. A transverse excursion supplied by the contact itself

Write $`G(a,0)=(0,b)`$ with $`ab\ne0`$. The expansion is

```math
G_1(a+t,y)=c t^k+O(t^{k+1})+D y+O(ty)+O(y^2),
 \quad G_2(a+t,0)=b+O(t),
```

where $`cD\ne0`$. Indeed $`G`$ is invertible and $`G_{1,x}(a,0)=0`$. All coefficients may vary holomorphically.

First fix the parameter at zero. For two applications of $`G`$ separated by $`N`$ local returns, take the exit coordinates $`a+t,a+v`$, and put $`Y(t)=G_2(a+t,0)`$. To start on the unstable axis and finish on the stable axis the equations are exactly

```math
G_1(a+t,0)-U_N(a+v,Y(t))=0,\qquad
 G_1(a+v,V_N(a+v,Y(t)))=0.
```

Set $`t=u^{-N/k}T,\ v=s^{N/k}W`$ with any choices of roots. Divide respectively by $`u^{-N}`$ and $`s^N`$. By (1) the resulting system converges locally uniformly to

```math
cT^k-a=0,\qquad cW^k+D b=0.
```

Each solution is simple. Hence for large $`N`$ there is a nearby simple solution, by persistence of a simple holomorphic zero (or contraction after applying the inverse limit derivative). The derivative of the first unscaled equation in $`v`$ is nonzero by (1). Eliminating $`v`$ makes the second equation a simple zero in $`t`$. This is precisely transversality of the returned unstable curve to the stable axis.

Fix one such finite excursion $`R=G F^N G`$ (composition from right to left). By transversality, on a smaller parameter disk it continues from $`(\alpha,0)`$ to $`(0,\beta)`$ with $`\alpha\beta\ne0`$. Thus there is a stable branch $`x=L(y)`$ with $`L(0)=\alpha`$, the preimage by $`R`$ of the stable axis, and an unstable branch $`y=M(x)`$ with $`M(0)=\beta`$, the image by $`R`$ of the unstable axis.

## 3. Bringing both branches back

Pull the stable graph back by $`n`$ local returns. Near $`y=b`$ the result has equation

```math
x=\ell_n(y)=u^{-n}(\alpha+o(1)).
```

In fact solve $`X=L(V_n(X,y))`$ near $`\alpha`$ and use $`U_n(X,y)`$. The right side tends holomorphically to a constant in $`X`$. Likewise the image of the unstable graph by $`m`$ local returns near $`x=a`$ is

```math
y=h_m(x)=s^m(\beta+o(1)),
```

by solving $`Y=M(U_m(x,Y))`$ and using $`V_m(x,Y)`$. Both estimates are uniform on fixed smaller neighborhoods including parameters.

Now pass the latter graph through $`G`$. Its intersections with the former are exactly the zeros in $`t`$ of

```math
B_{nm}(t,\lambda)
 = G_1(a+t,h_m(a+t))-\ell_n\big(G_2(a+t,h_m(a+t))\big).
```

This is a graph defining function pulled back to a regular parametrized curve, so multiple zeros are tangencies. Uniformly as $`m,n\to\infty`$ and $`t\to0`$,

```math
B_{nm}=c t^k + O(t^{k+1}) + s^m(D\beta+O(t)+o(1))-u^{-n}(\alpha+o(1)). \tag{2}
```


## 4. A zero of the discriminant

Let $`r_0=r(0)`$ and $`m`$ be a nearest integer to $`nr_0`$. The modulus of $`u(0)^n s(0)^m`$ is bounded above and away from zero. Take a subsequence on which the product converges to $`K\ne0`$. Using local holomorphic logarithms put

```math
H=(\log u)'(0)+r_0(\log s)'(0).
```

This is nonzero because the real part of the differential of $`\log u+r_0\log s`$ at zero equals $`-\log|s(0)|\,dr(0)`$. On the scale $`\lambda=z/n`$ we have

```math
u(\lambda)^n s(\lambda)^m\longrightarrow K e^{Hz}
```

uniformly for bounded $`z`$, by Taylor expansion. Put $`t=\exp(-n\log u(\lambda)/k)w`$. By (2), on compact subsets in $`(w,z)`$,

```math
u(\lambda)^n B_{nm}(t,\lambda)\longrightarrow
 c(0)w^k+D(0)\beta(0)K e^{Hz}-\alpha(0).
```

The constant term as a function of $`w`$ has a simple zero in $`z`$, say $`z_*`$. Choose a small closed parameter disk around $`z_*`$ containing no other such zero. Choose a fixed large circle in $`w`$ enclosing all $`k`$ roots of the limit for every $`z`$ in this disk, strictly. For large indices the scaled functions have exactly $`k`$ roots inside, with multiplicities, and none on that circle. The monic polynomials of those roots depend holomorphically on $`z`$ and converge uniformly in coefficients. Indeed their power sums are contour integrals of $`w^j`$ times the logarithmic derivative in $`w`$, divided by $`2\pi i`$.

The limit discriminant is a nonzero constant times

```math
(D(0)\beta(0)K e^{Hz}-\alpha(0))^{k-1}.
```

Consequently the actual discriminants have $`k-1`$ zeros counting multiplicity in the parameter disk and are nonzero on its boundary. At any such zero there is tangential contact, lost for all sufficiently close distinct disk parameters. This proves the required unfolding, including when the contact obtained has order greater than one.

Finally the curves used here really do give both infinite tails in the domain. Backwards they come from the unstable axis through $`R`$ and $`m`$ local returns, forwards they enter the stable axis through $`n`$ local returns and $`R`$. All excursions are on neighborhoods of finite orbit segments, with (1) controlling every intervening passage. At the entrance to the middle $`G`$ the new orbit has height $`s^m(\beta+o(1))\ne0`$. In a small neighborhood of $`(a,0)`$ the original orbit has only its point on the axis, uniformly after shrinking parameters, by convergence of both tails to the periodic orbit. This proves distinctness.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
