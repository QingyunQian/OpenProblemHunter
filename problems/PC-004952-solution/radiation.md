# A global redshift classification in an exactly solvable expanding model

## Result

Take a radiation-only background, the linear potential and linear nonzero response of [the main solution](proof.md), with scale-invariant initial fluctuations of rms $`A=2L`$ per logarithmic interval, $`L`$ the magnitude of the homogeneous displacement to today. This is a test-field example. Long and short wavelength modes evolve under the same field equation. Use the ideal infinite-range power law in the first-order angular integrals.

* For every integer $`\ell\ge2`$ there is **exactly one** positive crossover redshift $`z_\ell`$. The fluctuation is smaller than the drift for $`0<z<z_\ell`$ and larger for $`z>z_\ell`$. Both $`z_\ell`$ and $`z_\ell/\sqrt{\ell(\ell+1)}`$ increase strictly with $`\ell`$. Moreover

```math
z_\ell=C\sqrt{\ell(\ell+1)}+O(1/\ell),\qquad
 0.64718819080380<C<0.64718819080384 .
```

* The dipole beats the drift at **both ends**, below $`z_-`$ and above $`z_+`$, and loses between them. Here $`8.76431735108\,10^{-8}<z_-<8.76431735109\,10^{-8}`$ and $`0.6005850319047<z_+<0.6005850319049`$. The extremely small crossover depends on extending the ideal fluctuation spectrum to very high wave number. It need not survive a physical cutoff.
* At a crossover the amplitudes agree. At $`z=0`$ both vanish. These redshifts are for this specified expansion history. The other two backgrounds for the scalar in the main computation use radiation **plus** matter and a cosmological constant in the Friedmann equation.

Some certified $`z_\ell`$ rounded within $`10^{-9}`$ are

| $`\ell`$ | 2 | 3 | 5 | 10 | 20 | 100 |
|---:|---:|---:|---:|---:|---:|---:|
| $`z_\ell`$ | 1.470481916 | 2.170981351 | 3.505306905 | 6.769434477 | 13.254551136 | 65.039851766 |

Here is the analytic reduction and the [short interval certificate](radiation.py) covering **all** redshifts and multipoles, with [transcript](radiation.txt).

## 1. A finite logarithmic integral

Use $`a=y`$ in the dimensionless conformal units of the main solution. Direct substitution gives the homogeneous response $`b(y)=y^4/20`$ and $`T(k,y)=\operatorname{sinc}(ky)`$ where $`\operatorname{sinc}v=\sin(v)/v`$. Since $`a=1/(1+z)`$ and $`r=1-a`$, one has $`r/y=z`$. Set $`p=\ell(\ell+1)`$ and $`u=1/z`$. In units of $`|\beta|L`$ compare $`2G_\ell`$ and $`F`$, where

```math
G_\ell^2=2p\int_0^\infty j_\ell(t)^2\operatorname{sinc}^2(ut)\,\frac{dt}{t},
 \qquad F=1-(1+z)^{-4}.
```

Define $`P(v)=P_\ell(1-2v^2)=\sum_{j=0}^\ell c_jv^{2j}`$ using the Legendre polynomial, with $`c_j=(-1)^j\binom{\ell}{j}\binom{\ell+j}{j}`$. For $`f(s)=s^3\ln |s|`$, $`f(0)=0`$, I get

```math
G_\ell^2=\frac{2p}{3u^2}
 \int_0^1 P(v)\,[2f(v)-f(v+u)-f(v-u)]\,dv. \tag{1}
```

In fact the [spherical Bessel addition formula](https://dlmf.nist.gov/10.60.E2) and Legendre orthogonality give
$`j_\ell(t)^2=\frac12\int_0^2 hP(h/2)\operatorname{sinc}(ht)\,dh`$.
Insert a factor $`t^\epsilon`$ with $`0<\epsilon<1`$. On using the product-to-sum identity the inner sines have frequencies $`h,h+2u,h-2u`$ and weights $`2,-1,-1`$, with outer factor $`p/(4u^2)`$. The linear term cancels, so use

```math
\int_0^\infty\frac{\sin(wt)-wt}{t^{4-\epsilon}}\,dt
 =\operatorname{sgn}(w)|w|^{3-\epsilon}
 \left(-\frac1{6\epsilon}+C_0+O(\epsilon)\right)
```

by substitution and expansion at the lower endpoint. This subtraction makes the individual integrals absolutely convergent. The cubic combination is $`-24hu^2`$ whose integral against $`P(h/2)`$ vanishes. Thus only $`w^3\ln|w|/6`$ remains per term. The expansion passes under the finite integral by boundedness of $`|w|^{3-\epsilon}\ln^2|w|`$ on compact intervals for small $`\epsilon`$. Substitute $`h=2v`$ to obtain (1).

## 2. The dipole

For $`0<z\le1`$, expansion of (1) in $`v/u`$ gives

```math
H(z)=G_1^2/z^2
 =\frac7{18}-\frac29\ln z-\sum_{j=2}^\infty d_j z^{2j-2},\qquad
 d_j=\frac4{(j+1)(j+2)(2j+1)(2j-1)(2j-2)}.
```

To check this, in $`f(u+v)-f(u-v)`$ the order-one term integrates to zero against $`1-2v^2`$, the cubic term is $`v^3(2\ln u+11/3)`$, and the coefficient at $`v^{2j+1}`$ for $`j\ge2`$ is $`-12u^{2-2j}/[(2j+1)(2j)(2j-1)(2j-2)]`$. Use $`\int_0^1 P(v)v^{2j+1}dv=-j/[2(j+1)(j+2)]`$ and its derivative for the log integral. The integrated series and its first derivative converge at 1 by comparison.

Put $`R(z)=F/z=\sum_{i=1}^4(1+z)^{-i}`$ and $`U=4H-R^2`$. Then

```math
zU'=-8/9-4\sum_{j\ge2}(2j-2)d_jz^{2j-2}+2zR(-R').
```

Up to $`0.01`$ this is negative by $`R\le4`$, $`-R'\le10`$. Also $`U(0+)=+\infty`$. On $`[0.01,0.03]`$, $`4(7/18+2\ln(100)/9)<R(0.03)^2`$ gives $`U<0`$. On $`[0.03,1]`$ the derivative is strictly positive. The certificate uses 256 equal intervals $`[l,h]`$ and compares $`2l R(h)(-R'(h))`$ to $`8/9+4\sum_{j\ge2}(2j-2)d_j`$. For sums through $`N=96`$, $`d_j\le4/j^5`$ bounds the omitted tail of $`H`$ by $`z^{2N}/N^4`$ and that of the weighted sum by $`8/(3N^3)`$. Bisection gives the stated two roots.

For $`z\ge1`$, restrict the positive integral to $`0\le t\le2`$. Alternating Taylor bounds give $`j_1(t)\ge t(1/3-t^2/30)`$ and $`\operatorname{sinc}(ut)\ge1-t^2/6`$. Consequently

```math
G_1^2\ge4\int_0^2 t(1/3-t^2/30)^2(1-t^2/6)^2dt
 =9784/30375>1/4 .
```

This finishes the dipole comparison.

## 3. Localizing all other crossings

For $`\ell\ge2`$ use

```math
\int_0^\infty j_\ell(t)^2\,\frac{dt}{t^3}=\frac1{3p(p-2)} .
```

This follows from [DLMF 10.22.57](https://dlmf.nist.gov/10.22.E57) with equal Bessel orders $`\ell+1/2`$, exponent $`4`$ and the spherical normalization. Hence $`4G_\ell^2\le8z^2/[3(p-2)]`$. Up to $`z=1`$ this is strictly less than $`F^2`$ by $`F/z\ge15/16`$. Above 1 use $`F\ge15/16`$ and $`p/(p-2)\le3/2`$ to exclude any crossover with $`q=\sqrt p/z\ge11/5`$. It suffices to check

```math
0<q\le 11/5,\qquad u=q/\sqrt p<1 .
```


### A series uniform in multipole

Set $`X=1/p`$, $`a_\ell=H_\ell-\tfrac12\ln p`$ with $`H_j=\sum_{i=1}^j1/i`$ and $`H_0=0`$. Define $`B_0=1,J_0=0`$ and for $`t\ge1`$

```math
b_t=\frac{1-Xt(t-1)}{t^2},\quad
 B_t=b_t B_{t-1},\qquad
 J_t=b_t J_{t-1}+\frac{(t-1/2)X}{t^2}B_{t-1}.
```

Then with $`n=2t+4`$ in each term,

```math
G_\ell^2=1+\sum_{t\ge0}
 \frac{8(-1)^t q^{2t+2}}{n(n-1)(n-2)(n-3)}
 \left[B_t\left(\ln q+a_\ell-H_t-\sum_{i=1}^4\frac1{2t+i}\right)-J_t\right]. \tag{2}
```

This form removes growing powers of $`p`$ before interval evaluation.

To derive it, for each $`v^{2j}`$ in (1) integrate against $`f(v\pm u)`$. Changing variables to $`w=v\pm u`$ and expanding $`(w\mp u)^{2j}`$ gives primitives
$`w^{i+4}(\ln|w|-1/(i+4))/(i+4)`$.
The sum of the two integrals is even. In **half** their sum the coefficient at even $`n\ge4`$ is

```math
\frac{6}{n(n-1)(n-2)(n-3)}
 \begin{cases}
 (2j+4-n)^{-1},& 2j+4\ne n,\\
 H_n-H_{n-4}-\ln u,& 2j+4=n .
 \end{cases}
```

For detail, the upper endpoint of the primitive of $`v^{2j}(v+u)^s`$ has coefficient $`\binom{s}{n}/(s+2j+1-n)`$ at $`u^n`$. This follows by differentiating the integral $`n`$ times for $`s>n`$ and continuing the finite upper-endpoint formula in $`s`$. The subtracted lower endpoint is $`u^{s+2j+1}\operatorname{Beta}(s+1,2j+1)`$. Differentiate at $`s=3`$. At $`n=2j+4`$ cancel the zero of the binomial coefficient first. The logarithmic derivative of the remaining product there is $`H_3-H_{n-4}`$ and that of the beta factor is $`H_3-H_n`$. For negative shift the real primitive above gives the same even coefficients. Constant terms cancel in (1) and the quadratic term after division by $`u^2`$ gives 1 by the frozen-mode normalization.

For the sum over $`j`$ use the partial fractions

```math
\sum_{j=0}^\ell\frac{c_j}{s+j}
 =\frac{\prod_{i=1}^\ell(i-s)}{\prod_{i=0}^\ell(i+s)}
```

by residues. At $`s=-t`$, $`0\le t\le\ell`$, the regular part is $`c_t(2H_t-H_{\ell+t}-H_{\ell-t})`$. Now

```math
\frac{H_{\ell+t}+H_{\ell-t}}2
 = H_\ell-\sum_{k=1}^t\frac{k-1/2}{p-k(k-1)},\qquad
 c_t=(-1)^t p^t B_t .
```

The sum multiplying $`B_t`$ equals $`J_t`$. For $`t>\ell`$, $`B_t=0`$ and the partial fraction sum at $`-t`$ is $`(-1)^{\ell+1}(t+\ell)!(t-\ell-1)!/(t!)^2`$. It equals $`2(-1)^t p^t J_t`$ by substituting at $`t=\ell+1`$ and applying the recurrence. Combining signs and powers gives (2).

## 4. Verification of uniqueness, strict ordering and limit

Write

```math
S(q,X)=4G_\ell^2-\left[1-\frac{q^4 X^2}{(1+q\sqrt X)^4}\right]^2
```

where the first term is evaluated using (2). The positive sign favors fluctuations. I use an interpolation of $`a_\ell`$ in $`X`$ only for $`\ell\ge8`$. Join consecutive values linearly, and set $`a_\infty=\gamma_{\rm E}`$ (Euler's constant) at $`X=0`$. For $`j=\ell+1`$,

```math
a_\ell-a_{\ell+1}=\operatorname{artanh}(1/j)-1/j,\qquad
 X_\ell-X_{\ell+1}=\frac2{j(j^2-1)}.
```

By the power series for the first expression the ratio lies between $`(1-1/j^2)/6`$ and $`1/6`$. In particular $`0\le a_\ell-\gamma_{\rm E}\le X_\ell/6`$. For $`\ell\ge8`$ it suffices to use $`0.577<a_\ell<0.581`$ and slopes in $`[0.164,0.167]`$.

**Tail bounds.** For $`0\le X\le1/6`$ and $`t\ge2`$, put $`D_t=6^{2-t}`$. On each linear segment, using subscripts $`X`$ for derivatives,

```math
|B_t|\le D_t,\quad |J_t|\le t D_t,\quad
 |B_{t,X}|\le6tD_t,\quad |J_{t,X}|\le6t^2D_t.
```

This follows by induction from $`t=2`$ since for $`t\ge3`$ the two recurrence factors have bounds $`1/6,1/(6t)`$ and their derivatives have bounds $`1,1/t`$. Also $`|B_t|,|J_t|\le1`$ for all $`t`$ by direct inspection at $`t=0,1,2`$ and these bounds thereafter. When $`q\le1/8`$ use $`q^2|\ln q|\le\ln(8)/64`$ to bound $`|G_\ell^2-1|`$ by

```math
\frac13\sum_{t\ge0}64^{-t-1}(\ln 8+t+5)<1/4 .
```

Thus $`S>0`$ here.

For $`1/8\le q\le11/5`$, the bracket in (2) is bounded by $`3tD_t`$ for $`t\ge400`$, since $`|\ln q+a_\ell-H_t-\sum_i(2t+i)^{-1}|\le t+6`$. Use the four bounds above, $`8/[n(n-1)(n-2)(n-3)]\le 1/t^4`$, $`1/q\le8`$ and $`q^2/6\le121/150`$. Each series term, its $`q`$ derivative, and its $`X`$ derivative on the interpolated segments are then bounded in absolute value by $`10^4(121/150)^t`$. Thus a single geometric tail bound from $`t=400`$ is below $`10^{-29}`$ for each quantity. For $`S`$ multiply this allowance by four. In particular the series and required derivatives converge uniformly here.

**Interval test.** [radiation.py](radiation.py) uses 192-bit Arb arithmetic and adds the full tail allowance before comparing signs. It works with the series for the constant and logarithmic parts by Horner's rule in $`q^2`$. For $`\ell=2,\ldots,7`$ use each exact size separately. For all larger multipoles and the limit divide $`[0,1/72]`$ into four equal $`X`$ intervals. Enclose $`a_\ell`$ and its slope as above, and use $`0\le\sqrt X\le0.12`$ independently in denominators. This causes no singularity since the derivative in $`X`$ of the negative squared drift is $`4Fq^4 X/(1+q\sqrt X)^5`$.

1. Check the opposite strict endpoint signs of $`S`$ on $`[1/8,11/5]`$. On this interval certify $`S_q<0`$ by bisecting any inconclusive subinterval. The certificate checks the entire subinterval at each successful leaf. The small multipoles need 10, 8, 8, 8, 7, 7 leaves respectively. The four uniform ranges need 30 leaves combined.
2. Certify $`S_X>0`$ for $`1.54\le q\le1.56`$ on every interpolated segment, using eight equal $`q`$ intervals with the four $`X`$ intervals. Check that the endpoint roots for $`X=0,1/72`$ both lie strictly inside this band. Consequently all intervening roots lie in the band and increase strictly with $`X`$. This follows directly by comparing $`S`$ at fixed $`q`$ and using its strict decrease in $`q`$. Continuity covers the interpolation knots and the endpoint $`X=0`$.
3. Enclose roots for $`\ell=2,\ldots,8`$ by bisection and check the successive strict inequalities. Thus $`q_\ell`$ decreases strictly over the whole sequence. Its limit is the root at $`X=0`$ by continuity. The uniform derivative bounds, strict negative upper bound on $`S_q`$ over a finite cover and $`a_\ell-\gamma_{\rm E}=O(X)`$ give $`q_\ell=q_\infty+O(X)`$. Therefore $`z_\ell=\sqrt p/q_\ell`$ has the asserted asymptote with $`C=1/q_\infty`$.

The comparison is global for the parameters of this example. In particular the sign test above checks more than the existence of a root between two redshifts.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
