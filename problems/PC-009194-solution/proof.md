# Confinement at infinity for the planar oscillator

**Answer.** Yes, there are invariant barriers. For a generic type-0 wave, every sufficiently distant trajectory stays distant for all time. The squared radius even has an explicit asymptotic modulation, uniform over an unlimited number of periods. The threshold is allowed to depend on the wave. This last qualification matters if the leading angular current is nearly zero in a direction.

## Precise statement

Use oscillator length and inverse angular frequency as units. Put $`R=r^2`$, $`\theta=\arg(x+iy)`$ and $`T=2\pi`$. Strip off the real Gaussian and the phase of the highest energy. With $`D\ge1`$ the largest total oscillator degree, write

```math
\psi=e^{-R/2-i(D+1)t} r^D B(r,\theta,t),\qquad
 B=A(\theta)+\sum_{j=1}^D r^{-j}B_j(\theta,t).
```

The finite Fourier sums follow from the Hermite polynomials. In particular $`B_1=e^{it}A_1(\theta)`$ since the top shell has no term one degree lower. Let

```math
a=|A|^2,\qquad j=\operatorname{Im}(\bar A A'),\qquad v=j/a.
```

Assume $`j`$ never vanishes. For the time-$`T`$ map there are essential invariant analytic circles arbitrarily far out. More precisely, for every sufficiently large initial $`R_0`$ the orbit exists for all positive and negative times and

```math
\boxed{\displaystyle
 \sup_{t\in\mathbb R}
 \left|R(t)-R_0-\log\frac{|j(\theta(t))|}{|j(\theta_0)|}\right|
       =o(1)\qquad(R_0\to\infty).} \tag{1}
```

The estimate is uniform in the initial angle. Thus the radial excursion is $`O(1/r_0)`$ and the span of $`R`$ tends to $`\log(\max |j|/\min |j|)`$, since the continuous angular velocity has strict sign and every angle is visited. In particular no part of a sufficiently remote ensemble can reach any prescribed fixed disk. This says nothing universal about a particular finite launch radius such as ten oscillator lengths.

**Why this covers type 0 without fine tuning.** Use ordinary genericity in the complex coefficients of all states through any fixed degree $`D`$, with no imposed symmetries. The top homogeneous polynomial can be arbitrary. Generically $`A`$ has no zero and every zero of $`j`$ is simple. Here is a dimension proof. At a fixed angle the value and first derivative of $`A`$ are freely specifiable complex numbers, using rotated monomials $`x^D,x^{D-1}y`$. Thus $`A=0`$ imposes two real conditions. At $`A\ne0`$, for $`D\ge2`$, the extra monomial $`x^{D-2}y^2`$ allows free second derivative as well, so $`j=j'=0`$ imposes two independent real conditions since $`j'=\operatorname{Im}(\bar A A'')`$. Allowing the angle costs only one real dimension. The projections of these smooth incidence sets have measure zero by local charts. The good set is open by compactness. For $`D=1`$, $`j`$ is the constant imaginary cross product of the two coefficients and generically nonzero. Normalization does not affect the conclusion.

Where $`A`$ has no zeros, the angular displacement over a period is $`T v(\theta)/R+O(R^{-3/2})`$, as below. A simple zero of $`j`$ changes its sign, incompatible with a single sense of angular drift throughout the outer region. The transverse component of the displacement has the same sign as the small angle increment. Thus on the stated open full-measure set, type 0 at infinity implies the hypothesis. The theorem also applies to any special family satisfying the explicit test, without genericity. A family constrained to have zeros in its leading polynomial needs separate analysis.

## 1. The outer annulus and an exact area coordinate

Take $`s`$ large, $`y=R-s`$, $`\epsilon=s^{-1/2}`$ and work on bounded $`y`$ intervals of any fixed size. All estimates below hold on slightly smaller fixed complex neighborhoods of the real annuli, with periodic angular coordinate. For analytic continuation of real and imaginary parts use the reflected conjugate of the analytic expression. On such neighborhoods the relevant denominators stay away from zero for small $`\epsilon`$ since $`A`$ has no zeros. In polar coordinates the equations are

```math
\dot R=2r\,\operatorname{Im}(B_r/B),\qquad
 \dot\theta=R^{-1}\operatorname{Im}(B_\theta/B).
```

Hence $`\dot y=O(\epsilon)`$, $`\dot\theta=O(\epsilon^2)`$ over a period. The order-$`\epsilon`$ radial term is $`-2\operatorname{Im}(e^{it}A_1/A)`$, of mean zero. Its evaluation at the moving angle does not affect this order. Thus the return $`F`$ differs from identity by $`O(\epsilon^2)`$ in both coordinates. Its lifted angular component has the form

```math
F_\theta=\theta+\epsilon^2 f(\theta)+\epsilon^3 g(\theta)
               +\epsilon^4(k(\theta)-y f(\theta))+O(\epsilon^5),
 \qquad f=T v. \tag{2}
```

Indeed $`R^{-1}=\epsilon^2-\epsilon^4 y+O(\epsilon^6)`$ at the starting point. In the angular velocity the $`R^{-3/2}`$ and $`R^{-2}`$ coefficients are independent of $`y`$ at the orders displayed. The within-period variation of $`y`$ contributes only at order five or higher. Substituting the angle variation at order two into the leading term changes only $`k`$. Ordinary analytic ODE dependence justifies these expansions on a fixed period.

The continuity equation gives an exact invariant area. Divide the time-zero Born element by $`e^{-s}s^D/2`$. It becomes $`b_s(y,\theta)\,dy\,d\theta`$, where

```math
b_s=e^{-y}(1+y/s)^D |B(\sqrt{s+y},\theta,0)|^2.
```

Use the tail coordinate

```math
I=\int_y^\infty b_s(u,\theta)\,du=e^{-y}a(\theta)+O(\epsilon).
```

It has uniform expansions to every fixed order, also on a small complex neighborhood. For example integrate along $`u=y+x`$, $`x\ge0`$. The integrands are finite sums of $`e^{-x-y}\epsilon^j(1+\epsilon^2(y+x))^{D-j/2}`$ times bounded angular coefficients. Taylor remainder estimates with polynomial growth in $`x`$ are integrable. The inverse on compact $`I`$ intervals in $`(0,\infty)`$ starts with $`y=\log(a/I)`$ and has the same regularity.

In $`(\theta,I)`$ the map preserves $`d\theta\wedge dI`$ and is exact. Indeed the exterior of any simple essential curve sufficiently far out is carried onto the exterior of its image, by uniqueness, the inverse flow and the uniform bounds towards infinity. No nodes occur there during a period. The two exteriors have the same finite Born mass. Integrating $`I\,d\theta`$ along their boundaries computes this normalized area (take a limit at infinity). Consequently $`F^*(I\,d\theta)-I\,d\theta`$ is closed with zero period. This argument avoids any assumptions about the dynamics around interior nodes.

## 2. Computing the first twist

Use the convention $`X_H=(H_I,-H_\theta)`$. There is an autonomous Hamiltonian

```math
H=\epsilon^2 H_2+\epsilon^3 H_3+\epsilon^4 H_4
```

whose time-one map agrees with $`F`$ up to $`O(\epsilon^5)`$ on the stated compact annuli. To see this, match the map one order at a time. Compose the exact map with the inverse time-one map already matched. The leading coefficient of the difference from identity is an exact symplectic vector field by expanding the exactness identity and Cartan's formula. It therefore has a periodic Hamiltonian primitive. Adding that term matches the next order since all vector fields start at order two. This requires only finite Taylor coefficients.

At order two $`H_2=f I`$ up to an additive constant. In detail the order-two radial change in $`y`$ is independent of $`y`$, by the expansion of $`\dot y`$ and cancellation at first order. Consequently the order-two change in $`I`$ is proportional to $`I`$. The angular coefficient $`f`$ and the area identity then force the radial coefficient $`-f'I`$. At order three $`H_{3,I}=g(\theta)`$. At order four, subtract the time-one contribution $`f'f/2`$ from (2) and use $`y=\log(a/I)+O(\epsilon)`$. This gives

```math
H_{4,I}=k-f'f/2-f\log a+f\log I. \tag{3}
```

In particular the logarithm has a fixed nonzero coefficient. The leading annular flow alone is isochronous, so a direct application of a twist theorem to that flow would miss the point.

Write $`\langle\cdot\rangle`$ for angular average and $`\omega=\langle1/f\rangle^{-1}`$, signed. On any fixed compact interval $`0<J_1\le J\le J_2`$, solve

```math
H(\theta,I(\theta,J))=E(J),\qquad \langle I(\theta,J)\rangle=J.
```

Divide by $`\epsilon^2`$ and use the implicit function theorem near $`I=\omega J/f`$ (positive). The derivative of the mean with respect to scaled energy is $`\langle1/f\rangle\ne0`$ there. Choose the original annuli with sufficient margins. A generating function $`\int_0^\theta I(u,J)du`$ gives the canonical angle $`\phi=\int_0^\theta I_J(u,J)du`$. This is a degree-one diffeomorphism with derivative uniformly positive, and the coordinate change and inverse have uniform analytic neighborhoods on smaller annuli. The conjugated return is

```math
(\phi,J)\mapsto(\phi+\Omega_\epsilon(J),J)+O(\epsilon^5),
 \qquad \Omega_\epsilon=E'(J)=\left\langle 1/H_I(\theta,I(\theta,J))\right\rangle^{-1}.
```

The last identity follows by differentiating the mean constraint. In (3) substitute $`I=\omega J/f+O(\epsilon)`$. The only $`J`$ dependence through the indicated orders in $`H_I`$ is $`\epsilon^4 f\log J`$. Expanding the reciprocal and taking the mean gives

```math
\Omega_\epsilon(J)=\epsilon^2\omega+\epsilon^3 c_3+
      \epsilon^4(c_4+\omega\log J)+O(\epsilon^5), \tag{4}
```

with constants independent of $`J`$. In particular the twist is nonzero regardless of the lower shells.

## 3. From a small twist to an invariant curve for one period

Take $`m=\lfloor\epsilon^{-4}\rfloor`$. On a smaller annulus the $`m`$-fold map in these coordinates is

```math
(\phi+m\Omega_\epsilon(J),J)+O(\epsilon).
```

Indeed the action error over $`l\le m`$ steps is $`O(l\epsilon^5)`$ and the angle error is $`O(l\epsilon^5+l^2\epsilon^9)`$ by (4). These estimates hold also on a sufficiently narrow fixed complex strip. The frequency is real on the real axis and its derivative is $`O(\epsilon^4)`$, so the imaginary angular displacement from the integrable part stays bounded by a constant times the imaginary action width. Take that width small first, then use the error bounds inductively. Real angular displacements are taken modulo $`2\pi`$.

From any sequence $`s\to\infty`$ take a subsequence on which the action-independent angular shift modulo $`2\pi`$ converges to some $`\alpha`$. After subtracting integral turns the iterates converge analytically on that strip to

```math
(\phi+\alpha+\omega\log J,J).
```

For **every** open action interval compactly contained in $`(0,\infty)`$ this yields an invariant essential curve of $`F^m`$ there for all sufficiently large $`s`$. Otherwise pass to such a subsequence without curves, choose a Diophantine rotation strictly inside the limiting twist range and use the elementary analytic invariant-curve argument below. Exactness passes to iterates and the canonical change of variables, since $`I\,d\theta-J\,d\phi`$ is exact by the mean constraint. The constructed curve is a graph in $`(\phi,J)`$, is conjugate to irrational rotation under $`F^m`$, and can be taken arbitrarily close in $`C^1`$ to a constant $`J`$ in the interval along that subsequence. The same conclusion, with any fixed positive tolerance, follows for all large $`s`$ by contradiction.

This curve $`C`$ is invariant under **one** return. In the original far annulus $`F(C)`$ must meet $`C`$ because the two exterior Born masses are equal and the density is positive. The compact curves are each minimal under $`F^m`$ by commutation, so their intersection forces equality. Commutation is legitimate on a slightly larger annulus by the same iterate estimates.

## 4. Pinching all the trajectories

Uniformly on the fixed annuli, the limiting action written in the original variables is

```math
J_*=\frac{a f}{\omega}e^{-y}=\frac{T |j|}{|\omega|}e^{-y},
 \qquad J=J_*+O(\epsilon).
```

Put $`s=R_0`$ so the starting actions stay in a compact positive interval, independent of angle. Enlarge this interval a little on both sides. Given any fixed small tolerance, use finitely many disjoint thin action intervals spaced by less than the tolerance, covering the starting range between their extremes. Each contains an invariant graph by Section 3. Every starting point is between two such graphs at distance at most twice the tolerance in action, or lies on a graph. The closed regions between successive curves are invariant since the return is a locally invertible time map preserving the exterior side. Hence the change in $`\log J_*`$ at **all** return times tends uniformly to zero, by letting the tolerance go to zero after $`s\to\infty`$. The within-period displacement is $`O(\epsilon)`$ in $`y`$ and $`O(\epsilon^2)`$ in angle. This proves (1), including existence for all times by continuation in the node-free region.

## Analytic invariant-curve argument used in Section 3

Here are details so the application does not depend on any particular small-twist normalization. The setting is the classical exact twist-map problem, for comparison see [analytic invariant curves, Section 1](https://arxiv.org/abs/1310.6881). We need only the following local case.

Let an analytic exact area map $`G`$ be sufficiently close on a fixed complex neighborhood to $`(x+u(I),I)`$, where $`u'(I_0)\ne0`$ and $`u(I_0)=\beta`$ satisfies

```math
|e^{ik\beta}-1|\ge c |k|^{-\tau},\qquad k\in\mathbb Z\setminus\{0\}.
```

Such angles are dense. For example choose $`\beta/(2\pi)`$ quadratic irrational in any open interval and bound the distance to rationals below by a constant times the inverse denominator squared by evaluating its integer quadratic polynomial.

Start with $`K(x)=(x,I_0)`$ and use the subscript $`+`$ for shift by $`\beta`$. For a graph parametrization close to this in $`C^1`$ write $`K=(X,Y)`$,

```math
E=G(K)-K_+,\qquad M=[K', (0,1/X')^\top],\qquad h=M_+^{-1}E .
```

All differences are periodic in the lifted chart. The determinant of $`M`$ is one. On a strip narrowed by $`\delta`$ from the error strip,

```math
M_+^{-1}DG(K)M=\begin{pmatrix}1&S\\0&1\end{pmatrix}
             +O(\|E\|/\delta).
```

Indeed differentiate the error for the first column, use the actual top right entry for $`S`$, then use determinant one for the last entry. Here $`S`$ is close to $`u'(I_0)`$, so its average is bounded away from zero. Exactness gives

```math
0=\int (G K)^*(Y\,dX)-\int K_+^*(Y\,dX)
   =\int h_2\,dx+\int E_2 E_1'\,dx ,
```

where $`Y\,dX`$ denotes the coordinate one-form. In particular the mean of $`h_2`$ is $`O(\|E\|^2/\delta)`$.

Use $`K_{\rm new}=K+M(a,b)^\top`$ and solve

```math
b_+-b=h_2-\langle h_2\rangle,\qquad
 a_+-a=h_1+S b .
```

Choose the additive constant of $`b`$ for zero mean in the second right side and normalize $`a`$ to mean zero. Each zero-mean difference equation costs at most $`C\delta^{-(\tau+1)}`$ in sup norm after a strip loss $`\delta`$, by its Fourier series and the displayed divisor bound. Thus the correction costs $`C\delta^{-2(\tau+1)}\|E\|`$, and one more $`\delta^{-1}`$ controls its derivative. Substitution cancels the triangular linear term except for the quadratic mean already estimated. The matrix error above times the correction and the ordinary Taylor remainder bound the new error by $`C\delta^{-4(\tau+1)-2}\|E\|^2`$ after total strip loss at most $`4\delta`$.

For clarity, take $`\delta_l=\delta_0 2^{-l}`$ with $`8\delta_0`$ smaller than the initial strip width. If $`e_{l+1}\le C_0 B^l e_l^2`$ is the last estimate with $`B=2^{4(\tau+1)+2}`$, then $`C_0 B^{l+1} e_l`$ decreases at least by successive squaring for small initial error. The corrections and first derivatives sum to an arbitrarily small amount. This maintains all the chart, derivative and twist bounds and leaves a positive strip. The limit is an analytic embedded graph satisfying $`GK=K_+`$, as used above.

## A nonstationary check

[Underwood](https://arxiv.org/abs/1705.06757) discusses the possible cancellation of alternating regions of radial drift around the Born distribution. Equation (1) predicts their net effect from the leading shell alone. For an independent example, remove the Gaussian and highest phase as above and use

```math
R e^{2i\theta}+0.4(R-1)+0.35\sqrt R\,e^{i(t+\theta)}+0.2i e^{2it}.
```

The three shells have degrees 2, 1 and 0. Here $`j=2+0.8\cos(2\theta)`$ and the limiting squared-radius span is $`\log(2.8/1.2)`$. The separate executable [check.py](check.py) integrates the exact guidance equation and the divergence in $`(R,\theta)`$, with initial angle 0.42. For each $`R_0=s`$ it samples $`s`$ periods, checking the log Jacobian against the ratio of the initial to final Born densities at every return. The column `sup_defect` reports the maximum error of the logarithmic prediction on these samples only. The `twist_ratio` is the one-period displacement difference at $`s`$ and $`s+1`$, multiplied by $`s^2/f(0.42)`$, which tends to one by (2) and its smooth expansion in inverse radius. This is a local check of (2). The global twist used in the proof comes from (4). Maximum steps 0.27 and 0.17 are compared. See [output.txt](output.txt).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
