# How to audit the interval proof of (2)

This guide uses the notation of [Sections 4 and 5](README.md). Only the scalar inequality depends on the C++ computation. The input is an entire compact parameter domain, fixed in the source. There is no table of test rings.

## Arithmetic and trust assumptions

Use IEEE 754 binary64 with correctly rounded elementary operations and square root, round-to-nearest, gradual underflow and no reassociation or fused contraction. The runs here used GCC 13.3 on x86-64 Linux. [check.sh](check.sh) disables fast math and contraction. Assertions are compulsory. The source rejects a build with `NDEBUG`. No trigonometric functions are called in the interval search.

[box.h](box.h) widens each arithmetic endpoint to the next representable number outwards. Multiplication takes all four products. Reciprocals require positive lower endpoint. The default uses adjacent bit patterns and treats zero separately. The alternative uses `std::nextafter`. [constants.py](constants.py) checks the two binary64 numbers enclosing $\pi$ by the alternating series for Machin's identity and bounds exponential tails by a geometric series. All search cuts except the upper $k$ endpoint are dyadic. That endpoint is the upper enclosure of $\sqrt{1/2}$.

`I` is a closed interval. `D` carries a value and three first derivatives. `J2` carries the coefficients through degree two in a formal increment. In particular its last entry is half the second derivative. Products are truncated convolutions. For a reciprocal the coefficients after the constant $w=1/f_0$ are $-w^2 f_1$ and $w^2(w f_1^2-f_2)$. For a square root they are $z=f_1/(2\sqrt{f_0})$ and $(f_2-z^2)/(2\sqrt{f_0})$.

`nn` intersects enclosures of known nonnegative quantities with the nonnegative half-line, returning zero if the whole range is negative. The latter case can only contribute for boxes with no feasible value of that quantity. Uses include $1-x^2$, the factors $G$ and $2B-U$ in range-only bounds, and $H(q)-H(l)$. Derivative bounds involving a square root require strictly positive lower bounds on the factors. No derivative of a clipped function is taken.

## Panel integration

[core.h](core.h) builds panels $x\in[\cos\beta,\cos\alpha]$ with $\alpha=i\pi/n$, $\beta=(i+1)\pi/n$. All orders are powers of two. Starting from the cardinal angles we use half-angle square roots and reflections. Under $x=\cos\theta$ the measure becomes $(2/\pi)\sin^2\theta\,d\theta$ with the endpoints reversed. The mass and first two unnormalized moments are

$$
M=\frac1n+\frac{\sin(2\alpha)-\sin(2\beta)}{2\pi},
\quad M_1=\frac{2(\sin^3\beta-\sin^3\alpha)}{3\pi},
\quad M_2=\frac1{4n}+\frac{\sin(4\alpha)-\sin(4\beta)}{16\pi}.
$$

The panel centroid is $y=M_1/M$ and the unnormalized central moment is $V=M_2-M_1 y$. Positivity and centroid inclusion are checked. The larger range-only meshes need only the mass and interval.

On a smooth panel with $x$ in interval $X$, the enclosure used is

$$
\int_X \mathcal J(q(x))\,d\omega
\ \in\ M\mathcal J(q(y))+V t^2\,\left[\tfrac12\mathcal J''(q(X))\right].
$$

This follows by Taylor expansion at the centroid. The first-order term integrates to zero. `Range::curve` differentiates in $q$ at fixed parameters. For the value component alone of $(q-l)(h-q)$ we can tighten using $t^2(1-x^2)$. The derivative components still use the original polynomial in $q$. The interval for $q(X)$ uses monotonicity in $x$ at fixed $l,h$. For the gradient implementation the expression is affine interpolation of both endpoints.

If a panel includes a possible square-root singularity, or the curvature bound is expensive in precision, use $M$ times a range enclosure on that entire panel. In particular zero lower bounds are allowed there. The threshold used to select the two methods has no role in validity.

## Parameter boxes and stopping conditions

[verify.cpp](verify.cpp) uses overlapping short and long charts, with the common boundary $h-l=1/8$. It loops over five contiguous $k$ strips. Each has one short-chart box and three long-chart boxes. In the short chart $q=k+t(v+x)$, so $k$ lies between the endpoints for all $|v|\le1$. In the long chart intersect using $l\le k\le h$ and $h-l\ge1/8$. Refine further if the interval subtraction cannot certify $h-l\ge1/16$ before division.

The recursion can discard an empty domain, or prove one of the following tests.

1. The box is inside the coalescing-endpoint corner proved by `near`. That proof is always run before starting the search.
2. The box contradicts one of the necessary conditions on $2kh(1+kh)+h^2$, $0<l\le h<1$, $G(l)$ or $600(1-h^2)\ge1-l^2$ from the main proof.
3. It is a short interval with $k\ge3/8$ and upper bound $G(k)\le1/4096$. Section 5 handles this case analytically.
4. A direct range bound, centred enclosure or rescaled positive lower sum proves (2) strictly.

Otherwise the box is bisected. The children are closed and share the computed splitting point. Heuristics choose only which axis to split and which valid enclosure to try. Exceeding the depth or node budget terminates with failure. The leaf count reported as `quadrature_or_sum` counts successes of test 4 alone.

### Centred enclosure

In `direct` collect all smooth centroid terms minus $2(1-v^2)G(k)$ in $W$. For a box $P$ with centre $p_0$, the mean value theorem gives

$$
W(P)\subset W(p_0)+\sum_j (P_j-p_{0,j})[\partial_j W(P)].
$$

Centroid terms are used only for panels certified smooth over the full box. Their remainder bounds and all range-only panel bounds are added separately, without differentiating them. The other enclosure in the same routine uses ordinary interval evaluation. Either strictly positive lower endpoint suffices. Orders 8, 16, 32 and 64 are tried as needed.

### Large upper endpoint

[far.h](far.h) divides (2) by $p>0$. With $P=1/p$, cancellation is avoided by evaluating

$$
P(2B-U)=P B(q)+P B(l)+P\,\frac{2(q-l)(q+l)}{(1-q^2)(1-l^2)} .
$$

This is exactly (1). On the right use $1-v^2\le1$ and, where helpful, the identity $1-v^2=4(k-l)(h-k)/(h-l)^2$. Orders 128 and 512 use direct range enclosures over each entire panel. This chart needs no derivatives.

### Small corner

[near.h](near.h) uses $t$ as the formal variable of `J2`. At $t=0$ the endpoint factors in $G$ and $B$ are symmetric. Terms from differentiating $q$ proportional to $x$ are odd, leaving precisely $v$ times the common-shift derivative described in Section 5. For the second coefficient, the argument $t$ ranges over the entire small interval including zero. The code sums mass times an interval enclosure of the second coefficient on each of 8192 panels and subtracts the corresponding coefficient of the right side of (2). This is a Taylor remainder bound about the limiting configuration, uniform even for arbitrarily small nonzero $t$. The determinant check uses interval endpoints at full precision. Printed decimals are diagnostics.
