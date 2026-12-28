# Quadratic contacts with a local counting law

We strengthen the [two-return argument](proof.md). Retain a finite-order persistent homoclinic contact and the nonconstant ratio there. Restrict to a small holomorphic parameter disk where the ratio varies. Write $`U=\log u`$, $`S=\log s`$ for local holomorphic logarithms and put

```math
r=-\Re U/\Re S,\qquad H=U'+r S'.
```


**Theorem.** In every open part of this disk one can choose a smaller patch and a closed rectangle $`P`$ with nonempty interior compactly inside the patch, with the following property. For every large integer $`n`$ there is a finite set $`E_n\subset P`$ of parameters of **quadratic homoclinic contacts unfolding with nonzero speed**, for the original saddle on new orbits, such that

```math
\frac1{n^2}\sum_{\lambda\in E_n}\delta_\lambda
 \ \longrightarrow\
 {\bf1}_P\frac{|H|^2}{-2\pi\Re S}\,dA.                              \tag{1}
```

Here $`dA`$ is ordinary planar area in the disk coordinate. The density is strictly positive on $`P`$. Distinct members of $`E_n`$ have distance at least $`c/n`$. The orbit constructions have a fixed number of excursions and $`O(n)`$ local returns. Formula (1) counts the selected parameters only.

[Dujardin, Theorem A.1](https://arxiv.org/pdf/2306.08160#page=2) treats approximation by quadratic unfoldings starting with a nonpersistent tangency under a nonresonance assumption. Here the construction starts at the persistent contact. We locate the quadratic contacts within the very passages giving the count.

## 1. One extra normalization

Take a regular patch with constant contact multiplicity $`k\ge2`$ as in Section 1 of the proof. Choose a center with $`dr\ne0`$ and $`r`$ irrational. Such points exist in every open part by real analyticity and variation. We will shrink and, if needed, move the center in this patch.

In the coordinates of that section we may arrange

```math
F(x,y)=(ux(1+O(x^2y^2)),\ sy(1+O(x^2y^2))).                       \tag{2}
```

Indeed let $`a,b_1`$ be the two relative errors, divisible by $`xy`$. Conjugate by $`(x(1+C),y(1+D_1))`$ with $`C,D_1`$ also divisible by $`xy`$. Modulo $`(xy)^2`$ the new first relative error is $`a+C(ux,sy)-C(x,y)`$, and the second has the analogous expression. This follows by expansion since replacing $`x,y`$ by themselves times units $`1+O(xy)`$ changes any monomial divisible by $`xy`$ by a multiple of $`(xy)^2`$. For $`\min(i,j)=1`$ set

```math
C_{ij}=-a_{ij}/(u^is^j-1)
```

and do the same for the second coordinate, setting other coefficients to zero. These denominators are uniformly separated from zero on a small parameter disk. In one infinite strip the products tend uniformly to zero, in the other their moduli tend uniformly to infinity, and the finitely many remaining products avoid one at the chosen center. Thus the series converge locally and give a holomorphic coordinate change. No linearization of the entire saddle germ is used.

For a passage of $`N`$ local returns, (1) in the proof now has rescaled errors $`O(N\rho^{2N})`$ including their first derivatives on smaller charts, by the same endpoint argument. The contraction constant $`\rho`$ can be any fixed number slightly larger than $`\max(|s|,|u|^{-1})`$ at the center after shrinking. We choose it so that

```math
\rho^2 < \max(|s|,|u|^{-1})
```

uniformly in the patch. The entry and exit points on the primary orbit are chosen sufficiently close to the saddle for these charts.

## 2. Both slopes in the transverse excursion

Use the notation of Sections 2–3 of the proof for the transition $`G`$, the transverse excursion $`R`$ and the two graphs $`L,M`$, with $`G_1(a+t,0)=ct^k+O(t^{k+1})`$ and $`G_2(a,0)=b`$. Write

```math
D(t)=G_{1,y}(a+t,0),\qquad J(t)=G_2(a+t,0),\qquad D=D(0).
```

Primes on $`D(t),J(t)`$ refer to the variable $`t`$. Invertibility gives $`D J'(0)\ne0`$. We can ensure

```math
L'(0)M'(0)\ne0                                                     \tag{3}
```

where these are graph derivatives. Here is the check for the two-visit excursion of Section 2. Write $`(a+t,0)`$ and $`(a+v,y')`$ for the inputs to its two copies of $`G`$ at the transverse solution for large fixed $`N`$. Then

```math
|t|\asymp |u|^{-N/k},\quad |v|\asymp |s|^{N/k},\quad |y'|=O(|s|^N).
```

For a variable initial point $`(x,y)`$ denote the second input by $`(X,Y')`$, so

```math
U_N(X,G_2(x,y))=G_1(x,y),\qquad Y'=V_N(X,G_2(x,y)).
```

Differentiation at the solution gives $`X_x\sim u^N kc t^{k-1}`$ and $`X_y\sim u^ND`$. In fact the derivative of $`U_N`$ in the second variable is $`u^{-N}o(1)`$, negligible even against $`t^{k-1}`$. Also $`Y'_i=s^N(o(1) X_i+O(1))`$ for $`i=x,y`$. Consequently

```math
R_{2,x}\sim J'(0)X_x,\qquad R_{1,y}\sim kc v^{k-1}X_y
```

since $`|s|^N=o(|v|^{k-1})`$ and both $`|X_i|`$ diverge. Transversality says $`R_{1,x}\ne0`$. Now $`M'(0)=R_{2,x}/R_{1,x}`$ and $`L'(0)=-R_{1,y}/R_{1,x}`$. Fix such a finite excursion and continue it on a small patch.

Among degrees $`1,\ldots,k-1`$ let $`j`$ be the first for which the coefficient of $`t^j`$ in $`D(t)`$ is not identically zero in the parameter. Use $`j=\infty`$ if none exists. For finite $`j`$, shrink away from the isolated zeros of that coefficient. We can still choose a regular center with irrational $`r`$. Arrange $`r`$ strictly to one side of 1 and, when $`2\le j<k`$, arrange $`\min(r,1/r)`$ strictly to one side of $`(j-1)/(k-j)`$. Use strict margins on compact subpatches throughout.

## 3. Centers of the contacts

Take a local logarithm $`C_0=\log(D\beta/\alpha)`$, with $`\alpha=L(0)`$ and $`\beta=M(0)`$ as in the proof. For $`n`$ large our candidate centers satisfy

```math
nU(\lambda)+m S(\lambda)+C_0(\lambda)=2\pi i l                      \tag{4}
```

with integers $`m>0,l`$. This is a real lattice in the coordinates

```math
r_n=-\frac{\Re(U+C_0/n)}{\Re S},\qquad
 \theta_n=\frac{\Im(U+r_n S+C_0/n)}{2\pi}.
```

Precisely, $`(r_n,\theta_n)=(m/n,l/n)`$. These maps converge in $`C^1`$ to
$`\Phi=(r,\Im(U+rS)/(2\pi))`$. Its differential has first component $`-\Re(H\,d\lambda)/\Re S`$ and second component $`(\Im(H\,d\lambda)+\Im S\,dr)/(2\pi)`$. Its Jacobian is the density in (1), positive since $`dr\ne0`$. On a small convex patch the maps are uniformly bi-Lipschitz for large $`n`$, by keeping their derivatives close to one fixed invertible matrix.

For an interior rectangle $`P`$, the centers in $`P`$ therefore satisfy (1) in place of $`E_n`$ by ordinary lattice Riemann sums. Indeed the image domains have uniformly bounded boundary lengths, the inverses have a common Lipschitz bound, and the change-of-variables Jacobians converge uniformly. We may discard the centers within $`1/n`$ of the boundary of $`P`$, losing only $`O(n)`$ points by separation. It remains to associate a quadratic unfolding to each remaining center at distance $`o(1/n)`$ uniformly. In particular $`m/n=r+O(1/n)`$ at the centers.

## 4. A second scale at each center

Fix such a center $`\lambda_c`$ and write $`\lambda=\lambda_c+z/n`$ on a bounded $`z`$-disk. For varying $`\lambda`$ let

```math
d=u^{-n},\qquad e=s^m,\qquad
 W=\begin{cases}s^n & r>1,\\ u^{-m}& r<1.\end{cases}
```

Subscript $`c`$ will mean evaluation at the center. On these disks $`|e|\asymp|d|`$, $`|d|=o(|W|)`$, and $`|W|`$ is exponentially small. The unchosen one of $`s^n,u^{-m}`$ is $`o(|W|)`$. Indeed at the center $`|W_c|\asymp |d_c|^{\min(r,1/r)}`$ by (4), and parameter changes of order $`1/n`$ cost bounded factors. The passage errors $`n\rho^{2n}`$ and $`m\rho^{2m}`$ are $`o(|W|)`$ by (2) and the choice of $`\rho`$, using the shorter of the two return times.

Use the functions $`\ell_n,h_m`$ from the first proof. The more precise passage estimate and Taylor expansion of $`L,M`$ give, on the respective fixed graph domains,

```math
\ell_n(y)=d\big(\alpha+L'(0)s^n y+o(|W|)\big),\qquad
 h_m(x)=e\big(\beta+M'(0)u^{-m}x+o(|W|)\big).
```

For example solve $`X=L(V_n(X,y))`$ as there. Its linear term is $`L'(0)s^n y`$, and using $`U_n`$ afterwards has rescaled error $`o(|W|)`$. The second estimate follows from $`Y=M(U_m(x,Y))`$ in the same way.

Write $`B=B_{nm}`$ for the actual intersection function in Section 3 of the proof. Substitution gives

```math
\begin{aligned}
 B(t,\lambda)={}&G_1(a+t,0)+e\beta D(t)-d\alpha\\
 &+e u^{-m} M'(0)(a+t)D(t)-d s^n L'(0)J(t)+o(|dW|).               \tag{5}
\end{aligned}
```

The quadratic errors in $`e`$ are negligible since $`|d|=o(|W|)`$. The remainder and its derivative in $`t`$ have the stated bound on a smaller fixed disk by Cauchy's formula.

We next center at a zero of $`B(0,\lambda)`$. Dividing by $`d`$ on the $`z`$-disk gives

```math
\frac{B(0,\lambda)}d
 =\alpha(\lambda)\big(\exp(nU+mS+C_0-2\pi i l)-1\big)+O(|W_c|).
```

The exponent vanishes at $`z=0`$, has derivative $`H(\lambda_c)+O(1/n)`$ there, and bounded second derivative. The same error estimate holds for the differentiated remainder on a smaller disk. The derivative is bounded away from zero. Rouché's theorem on a circle of radius a sufficiently large constant times $`|W_c|`$ gives a zero $`z_0=O(|W_c|)`$. Put $`\lambda_0=\lambda_c+z_0/n`$.

For the last rescaling let $`d_0,W_0`$ denote values at $`\lambda_0`$. The following limit argument can be used along **any** sequence of centers, passing to a subsequence converging in the closed patch. Coefficients in limits below are evaluated at that limiting parameter. On $`z=z_0+o(1)`$ the powers $`d,e,W`$ divided by their respective values at $`z_0`$ tend to one and $`e/d\to\alpha/(D\beta)`$.

* If $`j=1`$, set $`P_1=d_0`$. By (5) the linear coefficient in $`B(t)-B(0)`$ divided by $`P_1`$ tends to $`A=\alpha D'(0)/D\ne0`$.
* Otherwise set $`P_1=d_0 W_0`$. That ratio tends to

```math
A=\begin{cases}
 -L'(0)J'(0) & r>1,\\
 \alpha M'(0)/\beta & r<1.
 \end{cases}
```

It is nonzero by (3), since $`D'(0)`$ vanishes identically in this case. If $`2\le j<k`$, the term from $`e\beta(D(t)-D)`$ starts with $`d_0(A_j+o(1))t^j`$ for $`A_j=\alpha [t^j]D(t)/D\ne0`$.

Choose a complex scale $`\tau`$ by the following rules.

* For $`j=1`$ or $`j=\infty`$, put $`\tau^{k-1}=P_1`$.
* For $`2\le j<k`$ choose the smaller in modulus of a root of $`\tau^{k-1}=P_1`$ and a root of $`\tau^{j-1}=W_0`$. Either choice of phase among the roots of the selected equation works. The two moduli have a ratio tending to zero or infinity by the strict inequality imposed at the end of Section 2.

Put $`t=\tau w`$ and $`z=z_0+(P_1\tau/d_0)Z`$. On compact subsets in $`(w,Z)`$, (5) yields

```math
\frac{B(\tau w,\lambda)}{P_1\tau}
 \ \longrightarrow\ \alpha H Z + A w + A_* w^h,                    \tag{6}
```

where $`(h,A_*)=(k,c)`$ if the first root equation was used and $`(j,A_j)`$ if the second was used. To check the small errors, subtract $`B(0,\lambda)`$ first. The remainder difference in (5) is $`o(|dW|)|t|`$. The terms carrying $`u^{-m}`$ or $`s^n`$ after their linear parts are $`O(|dW||t|^2)`$. For $`j=1`$ the higher terms of $`e\beta(D(t)-D)`$ are $`O(|d||t|^2)`$. In the two-scale case the smaller root modulus keeps its own normalized nonlinear coefficient equal to one before multiplying by $`c`$ or $`A_j`$, and sends the other power to zero. The constant term gives $`\alpha H Z`$ by the derivative estimate at $`z_0`$. This verifies (6) even when the final scale is much smaller than the error in the initial centering.

## 5. Simple critical values

In (6) the critical points in $`w`$ solve $`hA_* w^{h-1}=-A`$. All are nonzero and simple. Their critical values at $`Z=0`$ are $`(1-1/h)Aw`$, hence distinct. At each corresponding zero of the critical value as a function of $`Z`$, the limiting function and its $`w`$-derivative have a simple common zero as a two-equation system, since the $`Z`$-derivative and the second $`w`$-derivative are nonzero. Local uniform holomorphic convergence gives actual common zeros with these same two nonvanishings. They are exactly quadratic contacts with nonzero unfolding speed. All rescalings are invertible for the given finite return times.

The displacement from $`\lambda_c`$ is exponentially small divided by $`n`$. The existence within $`o(1/n)`$ is uniform, since any contrary sequence has a subsequence to which the limit argument applies. Choose one such unfolding at each retained center. They remain separated, inside $`P`$, and have the same weak limit. The tail and orbit checks at the end of the [first proof](proof.md) apply to these same passages. In particular the entrance height at the middle excursion is $`s^m(\beta+o(1))\ne0`$, so the new contact lies on a different homoclinic orbit. This proves (1).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
