# Audit of the finite inequalities

Read alongside [proof.md](proof.md). This file explains the arithmetic and the continuous-time implications of the four programs. The analytic bounds on differences use the same equations, metric and projected Hessian as the [proposers' exit lemma](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/2fe614c1f0059af36caa598201d97cc07961708c/rotor/exit.md). I implemented a new outward interval Taylor integrator in $x,y$. The finite programs do not search approximately for roots and then assume the desired itinerary.

## A. Interval operations and a flow step

See [flow.hpp](flow.hpp) and [constants.py](constants.py). Real endpoints are signed integers in units of $2^{-46}$. Multiplication takes all four endpoint products in signed 128-bit width and uses floor and ceiling, with the arithmetic signed shift of GCC on the tested platform. Positive integral divisors use the corresponding quotient bounds. All square roots are rounded down by checking both adjacent integer squares. The floating-point initial guess cannot decide a comparison. We run with nonrecovering undefined-behavior sanitization, including signed overflow. Displays of nonintegral values are diagnostics only. Machin's formula with alternating rational enclosures checks the two dyadics for $\pi$.

For sines and cosines the argument is divided by 16 and checked to have magnitude at most one after scaling. Degree 17 Taylor polynomials with one extra grid unit for the remainder ($1/18!$ suffices) are followed by four interval doublings. The operations on polynomial coefficients are also outward.

A step has length $h=1/8$. Use powers of time divided by $h$. The Taylor coefficients of $x,y$ through degree 13 follow by equating coefficients in the two second-order equations. For each of $2x,y-x,y+x$, with series $Z$, use $k S_k=\sum_{j=1}^k j Z_j C_{k-j}$ and the negative counterpart for cosine. The denominator $128(k+1)(k+2)$ includes both $h^2$ and the half in the forces. Horner evaluation of the differentiated polynomials includes the factor eight.

To bound the remainders, write $P=I-\mathbf1\mathbf1^T/3$. Then $z''=-3P\sin z$ with row absolute sum four in $3P$. At any expansion or remainder point of energy at most 5.51 every $|z_i'|\le2\sqrt{5.51}<5$. Define $A_1=5h,B_0=1$ and recursively
$$
 B_k=\frac1k\sum_{j=1}^k j A_j B_{k-j}\quad(k\ge1),\qquad
 A_{k+2}=\frac{4h^2 B_k}{(k+1)(k+2)}.
$$
These dominate the absolute scaled derivatives divided by factorials for the differences (positive orders) and their sines and cosines, respectively. The same $A_k$ suffice for $x,y$ by taking half of one difference or half the difference of two. Taylor's theorem gives errors at most $A_{14}$ for position and $14 A_{14}/h$ for velocity on any part of the step. These fit 8000 and 800000 grid units respectively. Only the actual center solution being enclosed needs the energy bound. It has exact energy 5.5 in the box-flight and fixed-seed checks. Each numerical restart in the exclusion separately checks energy at most 5.51.

## B. Transporting a set of starting states

For two solutions compare with the norm
$$
 r^2=(3\|\Delta z\|^2+\|\Delta z'\|^2)/6
 =3\Delta x^2+\Delta y^2+\Delta p^2+\Delta q^2/3 .
$$
Each difference position has uncertainty at most $2r/\sqrt3\le7r/6$ and the same bound suffices for $y$. Subtraction gives $\Delta z''=-M\Delta z$, where $M$ is the straight-segment average of $3P\operatorname{diag}(\cos z_i)P$ on the sum-zero plane. Its eigenvalues belong to $[-3,3]$. Differentiating the norm and using $2\sqrt3\|\Delta z\|\|\Delta z'\|\le 3\|\Delta z\|^2+\|\Delta z'\|^2$ gives
$$
 r'\le \frac{3-\lambda_{\min}(M)}{2\sqrt3}r .
$$
Consequently a factor $5/4$ covers growth throughout one step. The following tighter bound is used in [reject.cpp](reject.cpp).

For a point $z$ with cosines $c_i$, the minimum eigenvalue on that plane is
$$
 L(c)=\sum_i c_i-\sqrt{\tfrac12\sum_{i<j}(c_i-c_j)^2},
$$
by restricting to the orthonormal directions parallel to $(1,-1,0),(1,1,-2)$. It is concave in $c$ and $3$-Lipschitz in the maximum norm by the Rayleigh quotient. For the exact restarted center, cosine interpolation between step endpoints has component error at most $(4\cdot5.51+4)h^2/8<0.051$. The endpoint of the center integration is replaced by the midpoint of its interval enclosure. Let $\epsilon$ be the radius in the displayed norm computed from that enclosure. There is at most $7\epsilon/6$ additional cosine error. Averaging from the center to the true solution along each segment adds at most $(7/6)(5/4)r/2\le3r/4$ for initial radius $r$. Thus the time average of the minimum eigenvalue has lower bound
$$
 \tfrac12(L(c_{\rm start})+L(c_{\rm rounded\ end}))
 -3(0.051+7\epsilon/6+3r/4).
$$
This uses concavity first for the interpolated matrix and the Rayleigh bound for deviations. The code rounds the endpoint average down with spare grid units and may use the universal lower bound $-3$. For the resulting lower bound $L$, take $u$ rounded up from $(3-L)/27.71$, since $27.71<16\sqrt3$. For $0\le u\le0.22$, the exponential series tail after $1+u$ is at most $u^2/[2(1-u/3)]\le3u^2/5$. The next radius is bounded by $(1+u+3u^2/5)r+\epsilon$. This endpoint bound also dominates the error along the step relative to the exact center since the instantaneous rate bound is nonnegative.

## C. Exclusion over the half-section

Parameterize the velocity by $(p,q/\sqrt3)=v(y)(\cos A,\sin A)$ with $v(y)=\sqrt{3.5+2\cos y}$. The start domain is covered by $[0,2\pi]\times[0,\pi/2]$. The launch box at its midpoint has initial radius bounded by the Euclidean norm of the position half-width and $0.83\Delta y+v_{\rm mid}\Delta A$, with widths measured from the chosen dyadic midpoint. Indeed $|v'|\le1/\sqrt{1.5}<0.83$ and the unit circle has unit speed. The tiny intervals evaluating the initial center are retained through its first step.

The coarse strips have width $\pi/32$ in $y$. Strip 23 (zero-based) is replaced by 64 strips of width $\pi/2048$. The 127 jobs use outward-rounded endpoints, and every rejected box is bisected into two closed intervals sharing a midpoint. Depth exhaustion is fatal. The test includes boundary points as enclosures, with the conclusions needed only for transverse nonvertex launches.

* For 3123 the target $x=0,y\le0$ cannot be reached through time $14/8$ by zero spacing. Later, on each active step, either $2x$ or $y$ has both endpoint lower bounds greater than $1/128$ after subtracting the position uncertainty. The linear interpolation error is at most $4h^2/8=1/128$, so at least one stays positive. The first test is discharged upon a certified strict exit from the hexagon.
* For 31212 the same interpolation argument keeps $x+y>-2\pi$ up to the exit test. An endpoint with $2x<0$ or $y-x<-4\pi$ discharges this second test. Either test still active is discharged by $2x>2\pi$, $y-x>2\pi$ or $y+x>2\pi$.
* Every comparison accounts for the radius and uses the conservative side of the interval for $\pi$. Each leaf must discharge both tests. The [strip output](trace/strips.txt) records job ID, cells, maximum depth and last step in eighths. There are 475580 accepted leaves, maximum depth 27, and latest test time $48/8$. A previous run with the original 64 strips gave 483498 leaves.

## D. The section map and shooting

In [cover.cpp](cover.cpp) the full rectangle check is side $-1$. Sides 0 and 1 are left and right. Sides 2 and 3 are bottom and top. For each starting box take the exact center launch from its dyadic $u,s$ midpoint. The bound on the change in $p^2$ is $2|\Delta y|+|(2q+\Delta q)\Delta q|/3$ with interval maxima. A strictly positive lower bound permits division by a lower bound on the sum of the two speeds to enclose $|\Delta p|$. The radius from Section B grows by $5/4$ per step about the interval-enclosed true center, without midpoint restarts.

In Path::flight the distance $2\pi-y-x$ is positive by endpoint interpolation, and $2x$ is positive by zero spacing for the first unit of time and then by interpolation. For $y-x$, two strictly positive tests separated by at most one cannot hide a crossing: a second zero would be needed and tangencies are impossible. The first strictly negative endpoint must be within one of the last strict positive test. Hence there is exactly one hit, on the correct open side. All input rectangles used have $0<y<2\pi$ initially, also immediate from the listed bounds (the intermediate shooting charts have $|u|,|s|\le1$). No unresolved cell can pass.

Path::out narrows the hitting time by two bisections. Only a proven positive test can advance the lower endpoint and only a proven negative test can lower the upper endpoint. At the resulting midpoint the position error in $Y=x+y$ is at most $7r/6$ and the velocity error in $Q=(3p+q)/2$ at most $\sqrt3r\le7r/4$. Across the time bracket use $|Y'|\le\sqrt{22}<4.7$ and $|Q'|=3|\sin(2x)+\sin(y+x)|/2\le3$. Thus every hit belongs to the returned box. [extra.cpp](extra.cpp) uses this same procedure twice and checks the sign of the final $u+s$ at the two prescribed endpoints. Its continuous parameter interval took 32 cells.

## E. Individual finite witnesses

In [seeds.txt](seeds.txt) the four columns are length, $10^5 y$, $10^5 q$ and claimed word, with $x=0$ and the positive $p$ from the energy. For convenience [finite.cpp](finite.cpp) uses symbols 1,2,3 for $z_1,z_2,z_3$ in that order, a fixed relabeling. The central event is at zero-based index $\lfloor(n-1)/2\rfloor$. Integration in both time directions reverses both velocities for the backward part. The initial open angle sectors are fixed by the signs and every endpoint sector is established by strict interval comparisons. No component can traverse two distinct levels in one step by speed, or visit a level twice by zero spacing. A step changing more than one component is rejected. There is no uncertainty about the ordering or absence of extra events on the accepted arcs.
