# A counterexample with a fold in the length map

It suffices to take $`s=2`$. The lower edge of the law below is positive, but the density diverges there.

## 1. Geometry and exact indexing

Use elliptic coordinates with focal length one,

```math
(x,y)=(\cosh\mu\cos\nu,\sinh\mu\sin\nu),\qquad
 S=\sinh^2\mu,\quad T=\sin^2\nu,\quad h=\sqrt{S+T}.
```

Take the open coordinate rectangle $`1<S<b=1+10^{-3}`$, $`\pi/6<\nu<\pi/3`$. Both scale factors are $`h`$. Write $`V=\int h^2\,d\mu\,d\nu`$ over this rectangle. There is no coordinate singularity. This is a bounded regular billiard with four smooth arcs and right-angle corners. In particular the ray momenta satisfy $`p_\mu^2=S-a`$, $`p_\nu^2=T+a`$ at unit speed, with conserved separation parameter $`a`$. Specular reflection reverses just one momentum and preserves $`a`$.

Dirichlet product modes at wavenumber $`k`$ solve

```math
U''+k^2(S-a)U=0,\qquad W''+k^2(T+a)W=0 .
```

For the exact indexing take the $`n`$-th and $`m`$-th Dirichlet eigenvalues, starting at one, of $`-\partial_\mu^2-k^2S`$ and $`-\partial_\nu^2-k^2T`$. Their sum decreases strictly from positive to negative as $`k`$ increases from zero to infinity, by the variational principle and the positive lower bounds on $`S,T`$. At the unique zero they equal $`-k^2a,k^2a`$. Conversely the kernel of the sum operator at fixed $`k`$ is spanned by these separate eigenproducts, by the one-dimensional spectral theorem. Distinct products in this kernel have both indices different and are orthogonal also with the weight $`S+T`$ by separation. This counts every multiplicity. Necessarily $`-3/4<a<b`$.

## 2. The limiting law, including the window error

Use $`r_+=\max(r,0)`$ and define

```math
A(a)=\frac1\pi\int\sqrt{(S-a)_+}\,d\mu,\qquad
 B(a)=\frac1\pi\int\sqrt{(T+a)_+}\,d\nu .
```

Uniformly in the separation parameter,

```math
(n,m)=k(A,B)+O(\log(2+k)).
```

Indeed for either increasing coefficient $`f=S-a,T+a`$, the zero count on **any subinterval** differs from $`k\int\sqrt{f_+}/\pi`$ by this error. Where $`f\le k^{-2}`$ there are at most a bounded number of zeros by comparison with unit frequency, and the integral contribution after multiplication by $`k`$ is bounded. On the rest set $`p=k\sqrt f`$ and take the angle of $`(u'/p,u)`$. Its derivative is $`p+(p'/2p)\sin(2\theta)`$. The error in phase is bounded by half the log ratio of the end frequencies, uniformly $`O(\log(2+k))`$. Zero crossings are upwards in this angle at multiples of $`\pi`$. Endpoints change the counts by at most a constant.

Write

```math
F(a)=\int h\left(\sqrt{(S-a)_+}+\sqrt{(T+a)_+}\right)d\mu\,d\nu,\qquad
 g(a)=F(a)/(\pi V).
```

Each zero of $`U`$ contributes the length $`\int h\,d\nu`$ at its location, and each zero of $`W`$ the corresponding $`\mu`$ integral. Intersections have length zero. Partial summation against these smooth weights in the subinterval estimate proves $`\sigma=g(a)+O(\log(2+k)/k)`$ uniformly. The positive parts matter because there need not be zeros in both directions throughout the cell.

In the first quadrant the map $`(k,a)\mapsto k(A(a),B(a))`$ sweeps all rays exactly once, since $`A`$ decreases to zero and $`B`$ increases from zero. Its Jacobian is $`kJ(a)`$, where

```math
J=AB'-A'B>0
```

in the interior. Derivatives are obtained by integrating inverse square roots over the allowed intervals, with factors $`\pm1/(2\pi)`$. All are bounded since $`S',T'`$ are bounded away from zero. The norm of $`(A,B)`$ is bounded below.

For any fixed interval of $`a`$ and $`|k-K|\le H=\sqrt{K/\ell}`$, count the positive lattice points in the corresponding action sector. The discrepancy between the actual count and its area is $`O(K\log K)`$. In detail, the two arcs and the two radial edges have total length $`O(K)`$ by monotonicity. The exact pairs are in bijection with all positive lattice points. Points classified differently by their ideal and true parameters must be within $`O(\log K)`$ of this boundary, by the preceding estimate and comparability of index norm and $`k`$ for large $`k`$. A tube of that width, enlarged by a unit square for lattice counting, has area $`O(K\log K)`$ by covering the curves in successive arcs of that length. This also bounds the usual lattice-area error. The sector area is $`2KH\int J\,da`$. Thus the limiting parameter measure has density

```math
w(a)=J(a)/Z,\qquad Z=\int_{-3/4}^b J(a)\,da=V/(2\pi).
```

For the last equality insert the integrals, obtaining the integrand $`(S+T)/(2\pi^2\sqrt{(S-a)(T+a)})`$ for $`-T<a<S`$. The inner $`a`$ integral of the inverse square root is $`\pi`$. The desired limiting law is the pushforward of $`w(a)\,da`$ by the continuous $`g`$. This derivation works also for $`H=o(K)`$ with $`H/\log K\to\infty`$.

## 3. The unique global minimum is a regular interior turning-point minimum

Always $`F\ge V`$ since the sum of the two square roots is at least $`h`$. At $`a=b`$ the excess satisfies

```math
0\le F(b)/V-1\le (b-1)/(2\min h^2)\le0.0004
```

by rationalizing the remaining square root. We first exclude all $`a\le1`$.

* For $`a\le15/16`$ put $`r=S-a`$, $`z=T+a`$. Then $`r\ge1/16`$. On more than half of the angular interval $`|z|\ge1/20`$, since $`T'\ge\sqrt3/2`$. For $`z\ge1/20`$ the excess $`\sqrt r+\sqrt z-h`$ is at least $`(2-\sqrt2)\min(\sqrt r,\sqrt z)`$. For $`z\le-1/20`$ the excess $`\sqrt r-h`$ is at least $`(1/20)/(\sqrt r+h)>1/80`$. Thus on that half the excess exceeds $`1/80`$ in either case. Using $`1<h`$ and $`h^2<2`$ yields $`F/V-1>1/320`$.
* For $`15/16\le a\le1`$, both terms are allowed. On $`S\ge1+(b-1)/2`$ the excess is at least $`(2-\sqrt2)\sqrt{(b-1)/2}`$. This set occupies more than a third of the $`\mu`$ interval since $`d\mu/dS=1/(2\sqrt{S(1+S)})`$ varies by a factor less than two. Thus $`F/V-1>(2-\sqrt2)\sqrt{(b-1)/2}/6>0.0004`$.

Now take $`1<a<b`$. Write the radial part as

```math
F_R(a)=\int_a^b W_0(s)\sqrt{s-a}\,ds,\qquad
 W_0(s)=\frac{\int\sqrt{s+T}\,d\nu}{2\sqrt{s(1+s)}} .
```

Here $`W_0'<0`$ by logarithmic differentiation of the integrand. Substituting $`s=a+x`$ in the first derivative gives

```math
F_R'=-\frac12\int_a^b\frac{W_0(s)}{\sqrt{s-a}}\,ds,\qquad
 F_R''=\frac{W_0(b)}{2\sqrt{b-a}}-\frac12\int_a^b\frac{W_0'(s)}{\sqrt{s-a}}\,ds.
```

In particular $`F_R''>1`$ using $`W_0(b)>(\pi/6)/3`$. The angular part has positive first derivative and second derivative $`-\int h(T+a)^{-3/2}d\mu\,d\nu/4`$ of absolute value below $`0.001`$, since the $`\mu`$ width is less than $`0.001`$. Consequently $`F''>0`$ throughout this interval. The left derivative at $`b`$ is positive because $`F_R'\to0`$. Together with the strict exclusion of $`a\le1`$, this proves that the global minimum is attained at a unique $`a_*\in(1,b)`$ with $`g''(a_*)>0`$.

## 4. Density at the lower edge

There is a density. The function $`F`$ is analytic on the three open pieces with endpoints $`-3/4,-1/4,1,b`$, by using $`S`$ or $`T`$ as variable and shifting the moving root to zero. On the first piece its derivative near the left endpoint is negative because the angular derivative tends to zero. On the middle piece the function is strictly concave, and on the last strictly convex. Thus no piece is constant, and off a null set one may use change of variables on monotonic subintervals.

By compactness only the two inverse branches near $`a_*`$ contribute sufficiently close to $`\sigma_{\min}=g(a_*)\ge1/\pi`$. Each contributes $`w(a)/|g'(a)|`$. Taylor expansion gives

```math
\boxed{p(\sigma)\sim w(a_*)\sqrt{\frac{2}{g''(a_*)}}\,
 (\sigma-\sigma_{\min})^{-1/2}.}
```

The coefficient is finite and positive. The two-dimensional cuboid exponent would be zero. The difference comes from a minimum inside the parameter range, where the action measure is regular and the length map has vanishing derivative.

The optional numerical check uses the substitution $`s=a+z^2`$ and two quadrature orders. It gives $`b-a_*\simeq1.67\cdot10^{-7}`$ and $`\sigma_{\min}\simeq0.318362915`$. The proof uses neither numerical root finding nor an extrapolation from finitely many eigenmodes.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
