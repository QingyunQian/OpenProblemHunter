# Infinitely many recollapses, their size, and a dust escape

Use the constrained equations and constants of [the main solution](proof.md). The results below concern this **effective** Hamiltonian, with the torus cell and parameters fixed there. Statements about the examples use the decimal inputs as specified, including the small-angle initial branch. I prove two different outcomes.

1. The displayed dust initial data give **exactly one** volume maximum after the first bounce. The volume then reaches another minimum and increases forever.
2. The radiation data and the dust variant give **infinitely many** volume maxima at unbounded proper times. The mean trend is expanding and the relative size of each late contraction tends to zero. The shallow contractions have a universal leading law and a computable first correction. This is not a periodic orbit.

The infinite-time argument is analytic. [certify.py](certify.py) proves entry from the stated initial conditions by finite interval calculations. The source describes cyclic features of scale factors and shear. Here a recollapse always means a change from increasing to decreasing **volume**.

## 1. A sufficient condition for indefinite winding

Use

```math
f=(1-w)/3,\quad 0<f\le1/3,\qquad
 A=-K_1,\quad B=-K_2,\quad c=-C_1,\quad d=-C_2,
 \quad b=b_3,\quad P=P_3 .
```

Assume $`A,B,c,d>0`$. Define

```math
H=A+B,\qquad Z=P\sin b,\qquad z=1/A+1/B,\qquad
 u=Pz,\qquad F=u(1-u\sin b)^{-1/f}.
```

Here $`Q=AB-HZ=AB(1-u\sin b)`$. My test at a **single** time is

```math
0<u< u_c=\frac f{1-f},\qquad F<F_c=f(1-f)^{(1-f)/f}. \tag{1}
```

Then $`b`$ will increase through arbitrarily many turns. It is legitimate to use $`b`$ as a clock while the inequalities hold, since

```math
b'=\frac{AB}{P}\,g,\qquad g=f+(1-f)u\sin b>0.
```

Here prime still means the derivative in $`\tau`$. Use subscripts $`b`$ for the new derivative. The exact equations give

```math
A_b=\frac{P f(1-u\sin b)c}{g},\quad
 B_b=\frac{P f(1-u\sin b)d}{g},\qquad
 (\log P)_b=-\frac{u\cos b}{g}.
```

In particular $`z`$ decreases. Also

```math
\frac{d\log P_1}{d\log A}
   =\frac{1-Z/B}{f(1-u\sin b)} >1,
```

since the numerator minus denominator is $`1-f-(P/B-fu)\sin b\ge 1-f-(1-f)u>0`$. The analogous inequality holds for $`P_2`$. Thus $`A/P_1`$ and $`B/P_2`$ decrease, so $`c,d`$ stay positive and increase. Neither branch can switch.

The oscillatory term in $`\log P`$ cancels exactly in

```math
(\log F)_b=\frac{g}{f(1-u\sin b)}(\log z)_b . \tag{2}
```

Hence $`F`$ decreases. At fixed $`u`$, the smallest possible value of $`F`$ is $`u(1+u)^{-1/f}`$, increasing up to $`u_c`$ where it equals $`F_c`$. By (1) there is a fixed $`\bar u<u_c`$ such that $`u\le\bar u`$ thereafter. In particular $`g`$ stays uniformly positive. This closes the continuation inequalities. For any bounded interval of $`b`$, $`(\log P)_b`$ is bounded, $`A_b,B_b`$ are at most a constant times $`P`$, and the equations of $`\log P_i`$ then have bounded right sides. This rules out a finite-$`b`$ end.

In every subsequent full turn $`R=c(B-Z)+d(A-Z)-H\cos b`$ is negative at even multiples of $`\pi`$ and positive at odd multiples. Indeed $`Z=0`$ there, and $`c,d<1`$ at finite $`b`$. Thus recollapse is forced regardless of how small the third sine is at the maximum.

## 2. The growing envelope

The factor multiplying $`(\log z)_b`$ in (2) is bounded below by a positive constant $`\alpha`$, so $`F\le C z^\alpha`$ and $`u\le C' z^\alpha`$. Moreover

```math
(\log(F/z))_b=\frac{u\sin b}{f(1-u\sin b)}(\log z)_b.
```

This derivative is absolutely integrable, by monotonicity of $`z`$ and integrability of $`z^{\alpha-1}`$ down to zero. Thus $`F/z`$ tends to a strictly positive finite limit. Since $`P=(F/z)(1-u\sin b)^{1/f}`$, it stays bounded above and away from zero. The equations for $`A,B`$ force both to grow at least linearly in $`b`$. Thus $`z\to0`$, $`P\to P_\infty>0`$, and $`u=O(1/b)`$.

Now $`d\log P_1/d\log A=1/f+O(1/b)`$ and $`A_b/A=O(1/b)`$. The correction is integrable with respect to $`\log A`$. Hence

```math
P_1\sim C_A A^{1/f},\qquad P_2\sim C_B B^{1/f}
```

for positive constants. It follows that $`1-c,1-d`$ are each of order $`b^{2-2/f}`$ and $`A_b,B_b\to P_\infty`$. In particular $`A,B\sim P_\infty b`$ and $`A-B`$ tends to a finite limit since $`(A-B)_b=O(b^{2-2/f})`$. For a constant $`C_V>0`$ and $`\nu=2/(3f)=2/(1-w)`$,

```math
V\sim C_V b^\nu,\qquad
 \frac{dt}{db}=\frac{VP}{\kappa ABg}
 \sim \frac{C_V}{\kappa f P_\infty} b^{\nu-2}.
```

So proper time is unbounded. The time per late turn tends to a positive constant for dust and grows linearly in the turn number for radiation. The third transverse area $`p_3=P^{2/3}`$ tends to a finite positive value even as the volume diverges. None of this asserts the physical accuracy of the effective prescription at arbitrarily small areas.

## 3. Resolution within one turn

Write

```math
M=\frac H{2P},\quad q=\frac{A-B}{2P},\qquad
 E=(B-Z)(1-c)+(A-Z)(1-d).
```

Then $`M\sim b`$, $`q=O(1)`$, $`E/P`$ is positive and of order $`b^{3-2/f}=O(b^{-3})`$, and

```math
\frac R P=2M(1-\cos b)-2\sin b-E/P. \tag{3}
```

In the turn centered at $`b_n=2\pi n`$ take $`m=M(b_n)`$, $`q_n=q(b_n)`$, $`e_n=m^3(E/P)(b_n)`$, and $`x=m(b-b_n)`$. The shift in numbering from any fixed choice of lift is immaterial. Both $`q_n,e_n`$ are bounded. All zeros in $`|b-b_n|\le\pi`$ lie in a common bounded interval of $`x`$ for large $`n`$. Indeed $`1-\cos s\ge 2s^2/\pi^2`$ there and $`|\sin s|\le |s|`$, so (3) at zero bounds $`m^2s^2`$ by a constant times $`m|s|+1`$, for $`s=b-b_n`$.

Uniformly on every bounded $`x`$ interval we have

```math
\begin{aligned}
 mR/P&=p(x)+m^{-2}h_n(x)+O(m^{-4}),\\
 p(x)&=x^2-2x,\qquad
 h_n(x)=(4/3+2/f)x^3-x^4/12-e_n,\\
 \frac{fm^2}{(M^2-q^2)g}&=1+m^{-2}(q_n^2-6x/f)+O(m^{-4}). \tag{4}
 \end{aligned}
```

To verify these expansions first use $`M_b=O(1)`$, $`q_b=O(1/b)`$, and $`(\log(E/P))_b=O(1/b)`$. The last bound follows termwise from $`1-c=(A/P_1)^2/(1+c)`$ and its counterpart, the logarithmic derivative estimates above and $`Z_b=O(1)`$. Then $`M=m+O(m^{-1})`$, $`q=q_n+O(m^{-2})`$, $`u=2M/(M^2-q^2)=2/m+O(m^{-3})`$. In the exact identity

```math
M_b=\frac{f(1-u\sin b)(c+d)}{2g}+\frac{Mu\cos b}{g}
```

this gives $`M_b=1+2/f+O(m^{-2})`$. Thus $`M=m+(1+2/f)x/m+O(m^{-3})`$ and $`mE/P=e_n/m^2+O(m^{-4})`$. Taylor expansion of (3) gives the first two lines of (4). The two factors in $`(M^2-q^2)g/(fm^2)`$ give the correction $`2(1+2/f)x-q_n^2+2(1-f)x/f`$, proving the last line. These bounds also give $`(mR/P)_x=2x-2+O(m^{-2})`$ directly by differentiation of (3).

Consequently there are exactly two zeros in every sufficiently late turn. They are simple, a maximum then a minimum. In the $`x`$ coordinate they are

```math
x_{\rm max}=-\frac{e_n}{2m^2}+O(m^{-4}),\qquad
 x_{\rm min}=2+\frac{e_n/2-14/3-8/f}{m^2}+O(m^{-4}).
```

Indeed away from small neighborhoods of the two simple roots the limiting polynomial is bounded away from zero. In the neighborhoods use the derivative and (4). Even if $`e_n`$ is tiny, $`R(0)`$ in the local phase is strictly negative. The mean value theorem gives $`b_{\rm max}-b_n\sim -(E/P)(b_n)/2`$, of order $`-b_n^{3-2/f}`$. With $`D=fQ`$ it follows that $`R'/D\to-2`$ at the maxima and $`R'/D\to+2`$ at the minima. At the maxima $`T/D\to-2`$, while $`G_0/D,J/D\to0`$ in the notation of the main solution. In particular the changing directional momenta drive the leading late slope. The third angle can be arbitrarily close to a classically small value modulo $`2\pi`$, yet its cosine has the opposite sign to the first two.

For the fractional volume loss $`d_n=1-V_{\rm min}/V_{\rm max}`$ the final result is

```math
\boxed{\frac{9f}{4}\,m^4 d_n
   =1+\frac{q_n^2+3e_n/2-18/5-12/f}{m^2}+O(m^{-4}).} \tag{5}
```

In fact $`d\log V/db=(R/P)/[3(M^2-q^2)g]`$. Integrate (4) from the maximum to the minimum and use $`db=dx/m`$. In the rescaled integral moving the endpoints to $`0,2`$ costs $`O(m^{-4})`$ because $`p`$ vanishes there. The integrals of $`p,xp`$ are both $`-4/3`$, and the integral of $`h_n`$ is $`24/5+8/f-2e_n`$. Passing from a negative log change to fractional loss changes the rescaled result by $`O(m^{-4})`$. This proves (5). In particular

```math
d_n\sim\frac{4}{9f(2\pi n)^4}.
```

A contraction takes asymptotic proper time $`2 C_V b_n^{\nu-3}/(\kappa f P_\infty)`$. It occupies a shrinking fraction of a turn for both fluids.

## 4. Validated connection with the initial data

Use $`s=100\tau`$ for this finite integration. The coordinates are

```math
X_i=K_i/100,\quad C_i=\cos b_i,\quad Y_i=100/P_i,\quad t,\quad v=V/V_0 .
```

With $`S_i^*=X_j+X_k`$, $`q^*=\sum_{i<j}X_i X_j`$, $`R^*=\sum_i C_i S_i^*`$ the right side in $`s`$ is polynomial:

```math
\left(
 f q^* C_i,\quad X_iY_i^2(X_i S_i^*-f q^*),\quad
 -Y_i C_i S_i^*,\quad
 \frac{V_0 v}{100\kappa},\quad \frac{vR^*}{3}
 \right).
```

In particular this system crosses a cosine zero without a square-root branch choice. It follows by differentiation using the constraint. Conversely $`C_i^2+(X_iY_i)^2`$ is constant, $`(q^*)_s=f q^* R^*`$ and $`v_s/v=R^*/3`$, so the initial constraint and circle identities persist. With $`Y_i>0`$ one recovers the physical trajectory, lifting each angle continuously.

[certify.py](certify.py) uses Arb real balls at 256-bit midpoint precision throughout the validation. For a starting box $`X`$, step $`h`$ and vector field $`W`$, it requires a box $`B`$ with

```math
X+[0,h]W(B)\subset\operatorname{int}(B)
```

componentwise. The integral equation and first-exit argument give existence and containment over the full step. It checks positive $`q^*,Y_i,v`$ and either a strict sign for $`R^*`$ on $`B`$ or a strict sign for its derivative there. The endpoints must have unambiguous signs. Hence every zero on that step is detected and simple.

For propagation, recursively form Taylor coefficients by taking coefficient $`j-1`$ in $`W`$ of the current series and dividing by $`j`$. Use the initial box through order 35, and for the coefficient of order 36 take the enclosure computed from the **entire tube** $`B`$. This bounds the componentwise Taylor remainder by Taylor's theorem at an intermediate point. The script also requires each such coefficient times $`h^{36}`$ to have absolute value below $`2^{-130}`$. Unsuccessful steps are bisected. The same enclosed polynomial evaluated at intermediate arguments gives certified bisection of each zero. There is no estimator based on floating-point trajectory agreement in this test. See the [interval transcript](certification.txt).

| run | final $`s`$ | accepted steps | first min, max, next min in proper time | final $`t`$ |
|---|---:|---:|---|---:|
| displayed dust | 24 | 433 | 178.820558, 321.212842, 337.747637 | 628.365298 |
| radiation | 21 | 400 | 154.945431, 222.389705, 222.947193 | 269.234607 |
| dust variant | 40 | 646 | 201.782455, 249.987838, 317.844832 | 327.572399 |

Each time in the table is within $`10^{-6}`$ of the enclosed value. In each row these are the **only** extrema before its endpoint. For the first row all $`-C_i>0.98`$ and $`1.28<-K_i/100<2.34`$. Apply the invariant expanding region in [the main argument](proof.md). The proper-time solution extends forever since $`d(-K_i)/dt=\kappa Q(-C_i)/(3V)`$ is bounded between strictly positive constants for dust inside that region. On any bounded future time interval, $`V`$ has a positive lower bound and the log rates of $`P_i`$ stay bounded. In fact $`V`$ grows quadratically in order by $`Q\propto V`$ and comparability of the three growing $`-K_i`$.

The other two rows have $`A,B,c,d>0`$. The radiation state has $`0.2060<u<0.2062`$ and $`F_c-F>0.00338`$. The dust variant has $`0.2074<u<0.2075`$ and $`F_c-F>0.00883`$. Both meet (1) strictly. All three outcomes are stable to sufficiently small perturbations of the constrained starting data within their fluid models, by continuous dependence on a compact time interval, simple zeros and strict entry inequalities.

## 5. Independent check far beyond the initial integrations

[continue_angle.py](continue_angle.py) changes the independent variable to $`b`$ after $`t=800`$ for radiation and $`t=500`$ for the dust variant. It advances $`A,B,P,\log(A/P_1),\log(B/P_2),t`$ and evaluates (3) using $`1-\cos s=2\sin^2(s/2)`$ and $`1-c=(A/P_1)^2/(1+c)`$, likewise for $`d`$. Each turn uses a local angle to resolve the neighborhood of zero. Integrate the log volume rate **only between the two roots** and recover the loss with `expm1`. Subtracting two large computed volumes is poorly conditioned. The check compares maximum angular steps $`0.4,0.24`$ with adaptive DOP853 and a separate quadrature of the loss.

Let $`S=(9f/4)m^4d_n`$, and count the first zero phase after switching clocks as turn 0. At turn 1024 the results are

| run | $`m`$ | loss | $`S`$ | prediction (5) through $`m^{-2}`$ |
|---|---:|---:|---:|---:|
| radiation | 6486.264 | $`1.12993\,10^{-15}`$ | 0.999998682069 | 0.999998682067 |
| dust variant | 6485.633 | $`7.53593\,10^{-16}`$ | 1.00001721597 | 1.00001721592 |

The signs of the finite-size corrections differ. In particular the dust deviation from unity at this point exceeds $`10^{-5}`$. The term $`e_n`$ is of order one for dust, whereas for radiation it vanishes like $`m^{-3}`$. The correction in (5) uses the state at zero phase, with no fitted loss parameters. This numerical comparison is supplementary to the proof. See [the continuation transcript](continuation.txt).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
