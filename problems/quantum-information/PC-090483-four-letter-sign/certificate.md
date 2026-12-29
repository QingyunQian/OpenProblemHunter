# Verification of the four-letter comparison

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This is the numerical part of the [proof](proof.md), including the bounds needed between grid points. Run **sh reproduce.sh** on one CPU with g++ supporting 128-bit integers and Python 3. The [wrapper](reproduce.sh) generates the 424 controls from scratch, checks their prior inequalities, feeds those exact values to the terminal computation and compares results with [checked.txt](checked.txt). No external schedule or package is needed. Earlier analytical inequalities for the two low-region controls and the syndrome comparison are cited in the proof.

## 1. High-region controls

[strong.cpp](strong.cpp) uses scale $S=10^{12}$. Its cells are $[i/1000,(i+5)/1000]$ for $i=1950,1955,\dots,4065$. Only the portion above $1.9559$ and below $V$ is used. The two-column array **knots** gives $1000v$ and a price in millionths. Interpolate this price at each cell midpoint at scale $S$, truncating the linear increment toward zero. At the **left** endpoint interpolate the other array **choices** in its first coordinate $i$, rounding each of the three remaining columns to the nearest integer, ties upward. Call these integers $a_1,a_2,a_3$. Use the following controls.

* $\beta=a_1/100$. The verifier checks $.15\le\beta\le.70$.
* Multiply the interpolated midpoint price by $a_2/100$, truncating to scale $S$. Take as $c$ in (4) exactly the value computed by **check**. This is the quotient of the rounded midpoint $z$ plus two scaled units by the adjusted price, rounded down with one scaled unit added. Only the checks of $c\ge20$ and (6) are material since we choose $\theta(v)=z(v)/c$.
* $\delta=(a_3-\ell)/100000$. Use $\ell=30$ for $i=2525,2530,2535,2545$ and $10$ otherwise.

These rules define a single schedule. No optimization or function inversion in floating point is needed to define it.

## 2. The entropy term

Write $q$ for smaller divided by larger prior mass in one pair, $\xi=(1-q)/(1+q)$. The formula for $h_v$ in the proof is twice the average over $t\in[\xi,1]$ of
$$
        B(t)=g\operatorname{atanh}(gt)-\operatorname{atanh}(bt).
$$
In particular $h_v(0)=2\delta$. The derivative of $B$ has the sign of
$$
            g^2-b+g^2b(1-b)t^2.
$$
Hence $B$ decreases then increases, allowing either part to be empty. Its average over $[\xi,1]$ has no strict interior maximum. Indeed its derivative in $\xi$ has the sign of $\int_\xi^1(B(t)-B(\xi))\,dt$. This integral is nonnegative on the increasing part and nondecreasing in $\xi$ on the decreasing part. Thus the maximum of $h_v$ on a $q$ interval is attained at an endpoint.

We also need interpolation between values of $a=\ln v$ at cell endpoints, with constant $\delta$. Write $T(g)=g\operatorname{atanh}g=a+\delta$ and $B_1(g)=g\operatorname{atanh}(gt)$. Then $0\le B_1'\le T'$ and $0\le B_1''\le T''$ by the power series. Hence
$$
 \left|\frac{d^2}{da^2}B_1(g(a))\right|
 \le\frac{T''}{(T')^2}\le\frac{2}{g^2},
$$
using $T''=2/(1-g^2)^2$. The same argument for $\operatorname{atanh}(bt)$ against $\operatorname{atanh}b=a$ gives a bound $2b\le2$. The certificate checks $g>.7$ at the left endpoints and $g$ increases within a cell. Thus for **the average before doubling**, the second derivative has absolute value at most $7$. Linear interpolation of $h_v$ needs at most
$$
              \frac{14}{8}(a_{\rm hi}-a_{\rm lo})^2
$$
added to the maximum of the two endpoint values. This estimate accounts for the factor two.

The code uses 1024 subintervals of the pair ratio with knots
$$
 Q_j=S^{-1}\left\lfloor S j(1024+7j)/(8\cdot1024^2)\right\rfloor .
$$
At their endpoints **Edge.val** takes a lower $b$ and upper $g$. Both $d(g)-d(g\xi)$ and $(d(b)-d(b\xi))/b$ increase in their respective arguments by their nonnegative power series. This is the direction needed for an upper bound.

## 3. Live binary observations

Use $h_0(w)=(w^2+3)/\sqrt w$ and write $[v_-,v_+]$ for the current cell. At a birth parameter $w\ge v$ let $u_w\tanh u_w=\ln w+\delta(w)$ and $\rho=u_w/\ln w$. The current half log odds are $\rho\ln v$. During this entire region the intact hazard is $3z(w)/(2w)=h_0'(w)/h_0(w)$. The part of the measure in (4) from births in $dw$ is therefore
$$
 dM=2\rho\,\frac{h_0(w)}{h_0(v)}
 \frac{z(w)}{2w}
 \frac{\cosh(\rho\ln v)}{\cosh(\rho\ln w)}\,dw .
$$
Here $2\rho=u/y$, the ratio of intact probabilities supplies $h_0(w)/h_0(v)$, and the hyperbolic cosine ratio is binary survival. The exposure to a **specified** line is $z(w)/(2w)$.

Divide $[v_-,4.07]$ into intervals $[j,k]$ of length at most $.01$. The function $\rho$ increases with $\delta$ and decreases with $w$ at fixed $\delta$. For the latter use $\rho=(1+\delta/\ln w)/\tanh u_w$. Thus **bins** bounds $\rho$ below using $(k,.012)$ and above using $(j,.035)$. The live odds $t=v^{2\rho}$ use the corresponding $v_-,v_+$. The survival ratio decreases in $\rho$ since $v\le w$. For upper mass take the whole interval, upper $\rho$ in the prefactor, $h_0(k)/h_0(v_-)$, $z(k)/(2j)$, and upper survival at $v_+,j$ with lower $\rho$ when $j>v_+$, otherwise one. For lower mass use only the mandatory portion $[u,w_1]=[\max(j,v_+),\min(k,4.06)]$ when nonempty. Take lower $\rho$ in the prefactor, $h_0(u)/h_0(v_+)$, $z(u)/(2w_1)$, and lower survival at $v_-,w_1$ with upper $\rho$. The integration verifies $4.06<V<4.07$.

## 4. Rational terms and prior coverage

The function $f$ of (4)–(5) decreases through $t=2$. Put $C=1+4\beta\in[1.6,3.8]$. Its derivative has the sign of
$$
 t^3+(2C-3)t^2-5Ct+C-4\le -(C+2)t+C-4<0\quad(0\le t\le2).
$$
Here $2C-3\ge0$. For $t\ge1$ we have
$$
 0\ge f(t)=-\frac{4(t-1)}{(1+t)^2}\left(1+\frac{4\beta t}{(1+t)^2}\right)
 \ge-\frac{1+\beta}{2},
$$
since $(1+t)^2-8(t-1)=(t-3)^2$. The verifier can thus use $-\max(3/4,(1+\beta)/2)$ when the upper argument bound is at least two. Thus **fu** given a lower argument bound provides a nonnegative upper bound, and **fl** given an upper argument bound provides a lower bound. For (4) the code bounds $f(q/t)/(1+t)$ from above and $-tf(tq)/(1+t)$ from above using both endpoints for the factor $t/(1+t)$. Multiply by the upper bin mass for a nonnegative upper bound, the lower mass for a negative one. This procedure treats an interval containing the initial parameter or the current cell without assuming the entire interval had earlier births.

The resulting 1024 upper bounds for $H$ are stored in a binary tree of interval maxima. **sup** queries every interval needed to cover the supplied closed range. At a shared knot either adjacent bound holds. Function **area** evaluates an upper bound for (5) for each of eight intervals of the omitted letter and takes the maximum. It uses the same interval in the denominators of the positive and subtracted terms. Sign-sensitive multiplication is done by **signprod**. For the final division by $r_1+3$, a negative upper numerator uses the upper denominator.

Starting with the closed unit square in $x,y$, **box** verifies (6) using range bounds at $x,xy,y$. If the upper bound is positive it subdivides one coordinate and requires both children to pass. Depth exhaustion is failure. The production schedule passes all 424 cells, visiting 2,598,766 boxes. The count includes internal nodes. As a negative control we raise $\delta$ by $0.00020$ on the cell starting at $2.525$, keeping the same price and $\beta$. This must fail the same sufficient certificate. Failure here says nothing about the true inequality at that control.

## 5. Integer arithmetic for the signed comparison

The C++ verifier uses fixed-point products and quotients with signed 128-bit intermediates. The plain functions truncate toward zero. The directed variants add or subtract one scaled unit after truncation. The wrapper enables trapping of signed integer overflow. The assignments of the parameters and the grid points define exact rational values.

* **ln** has absolute error below 100 units. Binary scaling puts the argument in $[1,2]$ with less than one unit of error. Use twice the first 15 odd terms of $\operatorname{atanh}t$ where $0\le t\le1/3$. Flooring $t$ costs at most one unit, and its square at most two units including truncation. In the power recurrence an error of two units propagates to at most $2/9+2/3+1<2$ units. Each divided term costs at most three units, hence at most 90 after doubling and summation. The tail is bounded by $18/(8\cdot31\cdot3^{31})$, below one unit. At most six copies of the rounded $\ln 2$ cost at most six more units. The Python program checks that constant by exact fractions.
* **ex**, **root** and the square root in **h** start with floating-point guesses. Integer tests enclose the accepted values with the logarithm bound or by squaring. The root bracket is for $g\operatorname{atanh}g$, with width 1000 units. For the hyperbolic cosine of a positive argument use $(x+1/x)/2$ with $x=\exp(t)>1$. The arguments in the square-root routine lie in $[1.95,4.07]$ and the square root is enclosed within two units. The resulting ratio $h_0$ is padded by 100 units, more than enough since its numerator is at most 20 and the denominator exceeds one.
* The routine **d** on $[0,.95]$ has error at most 103 units by the logarithm bound and truncation. Its derivative has magnitude below two. In **Edge.val** the computed $\xi$ and the two products with $\xi$ cost at most two argument units each. With $b>1/2$, padding the bracket by 2000 units covers all four deficit errors and divisions. The final multiplier $(1+q)/q$ is rounded up. Even for a negative bracket its excess costs at most one output unit, since the exact bracket is at least $-\ln2$ by $d(b)/b\le\ln 2$. Two units cover this and the last truncation. The case $q=0$ uses the exact limit.
* **f** is evaluated only through $t=2$. For the denominator $(1+t)^4$, forming the square then squaring it costs at most 19 units. The denominator remains at least one. In the numerator $4(1-t)((1+t)^2+4\beta t)$ the two inner truncations and final multiplication cost at most nine units, since $|4(1-t)|\le4$. As $|f|\le4$ in that range, 1000 units safely cover both errors and the division. Arguments are first bounded in the required direction using monotonicity.
* The endpoints for $v$ and all bin limits are multiples of $.001$, so their squares are exactly representable. Plain truncated multiplications at the lower end of the $xy$ range are safe because $x,y$ are nonnegative. The upper range adds one unit and is capped at one.

## 6. Terminal arithmetic

[integrate.py](integrate.py) uses arbitrary-precision integers at scale $10^{17}$, mesh denominator $400000$. Its lower-region calculation follows [Shi, round 27](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0027/integrated-prior/report.md), [round 30](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0030/jump-integral/report.md) and [the previous implementation](https://github.com/OpenRSI-Foundation/physics-commons/issues/12754). The high-region increments come directly from the C++ program. Each signed cell coincides with a union of integration cells before restriction to the cutoff $1.9559$ and initial $V$.

The 21-term atanh series and up to seven powers of two give a lower log bound with error under 10000 units by the same power recurrence and the tested geometric tail. For a lower target $t$ of $u\tanh u$, the survival upper bound uses a positive rational $j/S\ge1$ certified to have $\ln(j/S)\tanh(\ln(j/S))\le t$. Floating point proposes $j$ only. At zero target use survival one.

For each integration cell use endpoints to bound $a,b,z$ and $\ln\cosh a$. The finite jump takes the ratio in §3 of the proof with its positive denominator bounded in both directions. Below $1.94$ the value **high** bounds $C_0$ above and **X0** bounds $X_0$ below. Choose exactly the computed lower $F$ constant on that cell. In $T+hF/(z-F)$ use lower $T$ and upper $z$. At $h=0$ use $2v/(1+v^2)$ at the left endpoint for upper survival.

Starting with plane and line bounds $1,0$ at $v=1$, integrate toward increasing initial parameter. A full cell multiplies both previous bounds by at most $1/(1+\ell)$ for the lower integrated hazard $\ell$, and adds to the line bound the undiscounted upper source. Indeed over an added segment a site either survives intact into the previous interval or jumps in the new segment. Lower hazard uses $(3z-F)/(2v)$ and upper source uses $(z-F)\operatorname{sech}u/(2v)$ with the indicated roundings. The last partial cell takes no discount and a full upper source. Terminal entropy targets are rounded down. The final integer assertions verify both margins and the constants for the local penalty in (1).
