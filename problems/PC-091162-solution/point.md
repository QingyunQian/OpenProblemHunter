# Point focusing and the limit at zero scaled width

I correct the endpoint statement at the end of [my original Section 6](https://github.com/QingyunQian/OpenProblemHunter/blob/b012c94bc280fdfd29bbd4004260cc477346e12a/problems/PC-091162-solution/proof.md). I had relied there on the point benchmark from [Zhang and Cui, Sections 6–7](https://github.com/DelicateNorman/segmented-reflector-delay/blob/742fae283bc531d1ea87f4259255319f995fd213/proof.md). There is a reversal in the rearrangement step of that note. Placing $`s`$ in increasing order makes $`e^{-s}`$ **decrease** together with the weight $`d^2`$. This maximizes the weighted integral for a given distribution. The geometric constraint $`s<S(t)`$ also prevents free reordering. The finite programs and limit proof in [Sections 1–5](proof.md) do not use the benchmark.

Use the same variables $`T=\log 2`$, $`d(t)=2e^{-t}`$, $`A(t)=1/d(t)`$, $`S(t)=\operatorname{arsinh}(6/d(t))`$. Define

```math
H_0(t)=(e^t-1)e^{-S(t)},\qquad
 C=H_0(T)+2\int_0^T d(t)^2 H_0(t)\,dt .
```

Then

```math
\boxed{\displaystyle
 \lim_{N\to\infty}J_N(0)=\lim_{\lambda\downarrow0} F(\lambda)=C
 =0.19241308970021\ldots .}
```

In fact the same limit holds for **every** $`b_N\ge0`$ with $`Nb_N\to0`$. At a point target the optimal excess above $`C`$ is of order $`1/N`$. For all $`\lambda>0`$ there is the bound

```math
C e^{-\lambda/2}\le F(\lambda)\le C. \tag{P1}
```


## 1. Simultaneous bounds on all prefixes

At a point target $`s'=-1`$ on each facet and a reflected ray has constant viewing coordinate. The $`s`$ intervals of all the facets are disjoint in their interiors, since an interior overlap would force a contact. For any prefix $`[0,t]`$, they therefore occupy length $`t`$ below $`S(t)`$. Thus

```math
H(t):=\int_0^t e^{-s(v)}\,dv
 \ \ge\ \int_{S(t)-t}^{S(t)}e^{-z}\,dz=H_0(t).
```

Since $`d^2`$ decreases with derivative $`-2d^2`$, integration by parts gives

```math
J=H(T)+2\int_0^T d(t)^2H(t)\,dt\ \ge C. \tag{P2}
```


For a finite budget there is a definite loss. When $`t`$ lies inside a facet starting at $`a`$, the entire prefix lies below $`S(a)`$ in viewing coordinate. This follows from the earlier height constraints and the decrease on the current facet. Hence

```math
H(t)\ge e^{S(t)-S(a)}H_0(t).
```

Now $`0<S'(0)\le S'(v)<1`$ and $`H_0`$ is increasing. On the second half of the aperture in $`t`$, the difference $`H-H_0`$ is at least $`S'(0)H_0(T/2)(t-a)`$. Integrate in (P2). The lengths of the pieces on that half sum to $`T/2`$, so their squared lengths sum to at least $`T^2/(4N)`$. It follows that

```math
J_N(0)\ge C+\frac{S'(0)H_0(T/2)T^2}{4N}. \tag{P3}
```


## 2. Two facets in each bin

The prefix-optimal intervals $`[S(t)-t,S(t)]`$ are nested. This is the reason the lower bound can be attained in the limit. For $`m\ge1`$ use bins $`[a,b]`$ of equal length $`h=T/m`$, and put $`r=S(b)-S(a)\in(0,h)`$. In this paragraph $`b`$ denotes a bin endpoint. Use two facets in chronological order, both decreasing in $`s`$ at unit rate.

1. Start at $`S(b)-h`$ and run for $`r`$.
2. Start at $`S(a)-a-h`$ and run for $`h-r`$.

Their ranges are the new upper and lower parts of the nested interval, shifted down by $`h`$. They have disjoint interiors across **all** bins. Their tops are strictly below the allowed ceilings at their starting times, since $`r<h`$. The lowest coordinate is $`S(T)-T-h>0`$. The formula $`f=6-d\sinh s`$ gives smooth graphs up to the endpoints. Every interior launch has a coordinate strictly inside its own interval and outside all other closed intervals. Thus no ray hits even the endpoint of a later facet. Only partition points are disregarded.

At each bin endpoint $`H(t)=e^h H_0(t)`$ by the occupied interval. On a bin the ratio of the largest to smallest $`d^2`$ is $`e^{2h}`$. Comparing with the positive increments of $`H_0`$ gives

```math
J_{2m}(0)\le e^{3h}C. \tag{P4}
```

One may use $`m=\lfloor N/2\rfloor`$ for $`N\ge2`$. Together with (P3) this proves the stated order.

## 3. Stability for a positive receiver width

Return to the width notation $`0\le b\le1/4`$. The exact ray coordinate from Section 1 of the main proof satisfies

```math
0\le \sigma'(v)=\frac{u}{d(v)+u}\tanh \sigma(v)\le b A(v).
```

In a prefix ending at $`t`$, the drift is bounded by $`\Delta=b(A(t)-A(0))`$. Use the side observation of Zhang and Cui on that prefix. If an earlier ray bundle stays below a later facet in the coordinate $`s`$, its emission interval lies entirely below the later one, since rays drift upwards in $`s`$. Otherwise the later top is at most the earlier bottom plus $`\Delta`$. In either case trimming length $`\Delta`$ from the top of every interval, discarding shorter ones, leaves disjoint interiors.

The same reasoning applies to the parts with $`s>z`$. Since $`|s'|\ge 1-2b`$ on each facet, the lengths before trimming are at least the selected measure minus $`2bt`$. Thus for $`0\le z\le S(t)`$,

```math
|\{v\in[0,t]:s(v)>z\}|\le S(t)-z+L(t),
 \qquad L(t)=2bt+Nb(A(t)-A(0)).
```

Put $`\ell=\min(t,L(t))`$. Among distributions of mass $`t`$ satisfying this bound, a maximal one in the order of upper tails consists of mass $`\ell`$ at the ceiling and unit density on the interval of length $`t-\ell`$ directly below. Its upper tail saturates the smaller of the bound and $`t`$ at every strict sub-ceiling level. Consequently

```math
H(t)\ge e^{-S(t)}(e^{t-\ell}-1+\ell)
 \ \ge\ e^{-L(t)} H_0(t),
```

where $`\ell\ge 1-e^{-\ell}`$. The physical cost is at least $`\int d^2 e^{-s}`$, so (P2) with this comparison gives

```math
e^{-2bT-Nb/2}C \le J_N(b)\le J_N(0).
```

This proves both the joint small-width limit and (P1). One can also use the stronger prefix expression inside (P2) directly.

## 4. Check against the earlier benchmark

Let $`c=S(T)-T`$. The increasing assignment $`s=c+t`$ has prefix integral $`e^{-c}(1-e^{-t})`$. It strictly exceeds $`H_0(t)`$ for $`0<t<T`$, since $`S(t)>c+t`$, and agrees at $`T`$. Its cost $`7/(3(\sqrt{37}+6))`$ is therefore **strictly above** $`C`$ by (P2), independently of numerical evaluation.

For reproducibility, put $`p=\sqrt{37}`$ and $`q=\sqrt{40}`$. Substituting $`d=2e^{-t}`$ gives

```math
\begin{aligned}
 C&=p-6+2\int_1^2(2-d)\,\frac{\sqrt{36+d^2}-6}{d}\,dd\\
 &=6+2(q-p)-24\log\frac{q+6}{p+6}
 -36\left(\operatorname{arsinh}\frac13-\operatorname{arsinh}\frac16\right).
 \end{aligned}
```

For the first factor $`(\sqrt{36+d^2}-6)/d`$ a primitive is $`\sqrt{36+d^2}-6\log(\sqrt{36+d^2}+6)`$. For a facet starting at time $`a`$ and coordinate $`y`$ of duration $`l`$, the physical graph is the parabola $`f(x)=6+e^{-a-y}-e^{a+y}(2-x)^2/4`$. The delay density in $`x`$ is the constant $`2e^{-a-y}`$. The exact contribution is $`4e^{-2a-y}(1-e^{-l})`$. The [Arb calculation](point.py) checks the constants and several layouts. Already **512 facets** give a delay below $`0.192931`$, whereas the earlier benchmark is above $`0.193112`$.

The later [submission by Denis Titov](https://github.com/OpenRSI-Foundation/physics-commons/issues/10727) also uses the prior point estimate in its endpoint discussion. The correction here does not challenge the convexity conclusion. For clarity I give a short proof in the notation of the main program.

## 5. A Lipschitz bound from the prefix estimates

Convexity by a variable count constraint is due to [Titov, Section 9](https://github.com/DTitovAI/physics-commons-research/blob/8bbdb0beb23e7f17f202d6a4d0d06493bdf59de6/pc-91162/proof.md). It can be seen here directly at extraction. Put $`F(0)=C`$ and let $`\lambda=\sum_i p_i\lambda_i>0`$ be a convex combination of two nonnegative arguments. Fix the program for $`\lambda`$. For each $`i`$ take a near-optimal layout for width $`\lambda_i/N_i`$ and count $`N_i=\lceil N\lambda_i/\lambda\rceil`$ if $`\lambda_i>0`$. If $`\lambda_i=0`$ take $`N_i=\lceil\sqrt N\rceil`$ point-aimed facets as a budget. In all cases the permitted widths are at most $`\lambda/N`$, and the costs tend to $`F(\lambda_i)`$.

Apply Section 3 of the main proof to each layout with the **same** scale $`N`$, thus with $`W/N`$ cells, and take the weighted mean with weights $`p_i`$ of the resulting pattern multiplicities divided by $`N`$. All the geometric, row and time estimates there hold separately, before use of the total count. For the count and discarded length estimates use the weighted number of cut pieces, bounded by

```math
\sum_i p_i N_i+K+NT/W=N+o(N)+K+NT/W.
```

Here $`K`$ is the fixed number of time bins. This gives the same limiting constraints (6), including the lower bound on retained length. Taking a convergent subsequence in the finite menu yields $`P_m(\lambda)\le \sum p_iF(\lambda_i)+15h`$. Letting $`m\to\infty`$ proves convexity including the endpoint.

Put $`B(t)=A(t)-A(0)`$. For $`b=\lambda/N`$ the pointwise lower bound in Section 3 gives

```math
F(\lambda)\ge e^{-\lambda/2}H_0(T)+2\int_0^T d(t)^2 e^{-\lambda B(t)}H_0(t)\,dt.
```

Using $`e^{-z}\ge1-z`$ gives $`F(\lambda)\ge C-\lambda M`$ with

```math
M=\tfrac12 H_0(T)+2\int_0^T d(t)^2 B(t)H_0(t)\,dt<C/2.
```

Secant slopes of a convex function are bounded below by its right slope at zero. Receiver inclusion gives the other side. Hence $`0\le F(x)-F(y)\le M(y-x)`$ for $`0\le x\le y`$.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
