# Continuous certificate for a binary ultrasound aperture

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

The instance, propagation model, reference and threshold are due to Yue Ma in [PC-90116, proposal #890](https://github.com/OpenRSI-Foundation/physics-commons/issues/890). The [frozen comparison](https://github.com/yuema137/physics-commons-tasks/blob/efb478415d162954a8fbad08c9180fbb94e68978/tasks/broadband-acoustic-lens/comparison.json) requires a strict lower bound above $5484789/10^6$. I give a new binary geometry and an independent certificate
$$
5.558843\ \le\ J(A)\ \le\ 5.559267 .
$$
The lower bound exceeds even the upper bound 5.556881 in [#1700](https://github.com/OpenRSI-Foundation/physics-commons/issues/1700). This is a statement about the full specified model. It does not determine the optimum over apertures. The original worker returned [a wider enclosure](check_output.txt) and no automated pass. The strict bound here uses its own independent proof.

## 1. Geometry and normalization

The [input](submission/aperture.json) consists of integer unit squares with disjoint interiors. [nodes.py](nodes.py) checks the exact JSON representation, uniqueness, both reflections and the farthest corner of each square against the radius $N=220$. There are $N^2=48400$ squares, so the prescribed area normalization divides coordinates by $N$ in the unit disk. Physical area is exactly $900\ \mathrm{mm}^2$. Taking open interiors at shared edges has no effect on the integral.

Use the dimensionless variables of [the model](https://github.com/yuema137/physics-commons-tasks/blob/efb478415d162954a8fbad08c9180fbb94e68978/tasks/broadband-acoustic-lens/MATHEMATICAL-MODEL.md). For $f$ in kHz, $z/\pi=1.8 f/(345\cdot0.133)$. In the following expectations $u$ is uniform on the normalized opening, $v$ is independent and uniform on the unit disk, and $\epsilon=1/12$. Define
$$
q=|u|^2-s\cdot u+\epsilon^2|v|^2/2-\epsilon u\cdot v,\quad
S=\mathbb E e^{izq},\qquad B=(z/\pi)^2 |S|^2 .
$$
The exact gain is $B/\operatorname{sinc}^2(z/1152)$, with $\operatorname{sinc}(x)=\sin(x)/x$. Thus $B$ suffices for a lower bound. The frequency range is $360\le f\le440$. The two independent reflections let us restrict to $0\le s_x\le3/20,\ 0\le s_y\le1/60$. The transformation also reflects $v$ and preserves its measure.

## 2. Quadrature and its uniform error

Replace each aperture coordinate inside each square by the three-node Gauss rule. Let $S_Q,B_Q$ be the corresponding quantities with the receiver disk still integrated exactly. These are based on a positive probability measure. In particular $|S|,|S_Q|\le1$.

In one coordinate, the linear and quadratic coefficients of the expansion of $zq$ are bounded by 140 and 60. Indeed $z\le60$ and $2+0.15+1/12<140/60$. Therefore the absolute sixth derivative of the complex exponential is at most
$$
M_6=6!\sum_{j=0}^3\frac{140^{6-2j}60^j}{(6-2j)!\,j!}.
$$
The error of the normalized one-dimensional rule on an interval of length $h$ is bounded by $M_6h^6(3!)^4/(7(6!)^3)$. For example, integrate the remainder of Hermite interpolation in the three Gauss nodes, using the integral of the squared monic shifted Legendre polynomial, $1/2800$, on the unit interval. This also bounds complex errors by projecting onto their direction. Positivity and telescoping the two coordinate rules give
$$
|S-S_Q|\le E=2M_6(3!)^4/(N^6\,7(6!)^3),\qquad |B-B_Q|\le 800E.
$$
Here $(z/\pi)^2<400$. This quadrature estimate uses the same type of majorant as the [proposer's verification note](https://github.com/yuema137/physics-commons-tasks/blob/efb478415d162954a8fbad08c9180fbb94e68978/tasks/broadband-acoustic-lens/VERIFICATION.md).

## 3. An enclosure between parameter samples

Split the positive parameter box into $48\times64\times8$ equal cells in $z,s_x,s_y$. Include three extra nodes beyond each end of every grid. The padded box satisfies $40\le z\le60$ and $|s|\le0.17$, checked by rational inequalities. On this box $|q-3/5|\le3/4$. For the upper bound use $1+0.17+1/12+1/288$. For the lower bound complete the square in $u$ to get $q\ge-(0.17+1/12)^2/4$.

The function being interpolated is the real squared amplitude $B_Q$. Take two independent copies of the quadrature and receiver variables. Then
$$
B_Q=(z/\pi)^2\mathbb E\cos(z(q-q')) .
$$
Consequently the pure eighth derivatives are bounded in absolute value by
$$
M_z=\frac{3600(3/2)^8+16\cdot60(3/2)^7+56(3/2)^6}{9},
\qquad M_x=M_y=400\cdot120^8 .
$$
For the spatial derivatives use $|u_i-u'_i|\le2$. For $z$ differentiate $z^2$ as well as the cosine. This argument keeps the rapid common phase out of the bounds.

For each interval use coordinates $0\le t\le1$ and interpolate at the eight integers $-3,-2,\ldots,4$. For mesh spacing $h$, the one-dimensional error is at most $CM h^8$ where
$$
 C=\frac{105^2}{2^8\,8!}.
$$
Indeed the nodal product pairs into the four terms $(t+j)(1+j-t)\le(j+1/2)^2$ for $j=0,1,2,3$. Use absolute values in the interpolation remainder.

[bounds.py](bounds.py) converts each Lagrange cardinal polynomial to degree-seven Bernstein coefficients. For the monomial $t^j$ the coefficient at $k$ is $\binom{k}{j}/\binom{7}{j}$ for $k\ge j$ and zero otherwise, by the binomial theorem. The resulting matrix has common denominator 529200 and maximum absolute row sum $L=493/315$. The nonnegative Bernstein basis sums to one, so $L$ also bounds the interpolation operator norm. Writing the tensor interpolant as $I_zI_xI_y$, telescope
$$
1-I_zI_xI_y=(1-I_z)+I_z(1-I_x)+I_zI_x(1-I_y).
$$
The three spacings are at most $10/48,(3/20)/64,(1/60)/8$. Hence the total interpolation error is at most
$$
E_I=C\left[M_z(10/48)^8+L M_x((3/20)/64)^8+L^2 M_y((1/60)/8)^8\right].
$$
No assumption on the location of a stationary point enters this argument. Rounding the node values to within $2\cdot10^{-9}$ adds at most $E_R=2\cdot10^{-9}L^3$. The tensor product of the three Bernstein bases is again nonnegative and sums to one. The least coefficient across all cells therefore bounds the rounded interpolant from below.

## 4. Certified integer node evaluation

The following error budget details the implementation in [nodes.py](nodes.py). Use $P=10^{24}$ as an integer scale. Each fixed-point floor costs less than $1/P$ in physical units.

* **Constants and coordinates.** The program checks the integer for $\lfloor P\pi\rfloor$ by Machin's formula with 32 alternating terms and the next term. Integer square root gives $\lfloor P\sqrt{3/5}\rfloor$. The exact one-dimensional nodes are $(2i+1+g\sqrt{3/5})/(2N)$ for $g=-1,0,1$, with weights $(5,8,5)/18$. Their errors are below $2/P$, that of $z$ below $21/P$, and that of the squared radius below $10/P$. The exact nodes have a margin greater than $1/(10N)$ to the sides of their squares. Hence the approximations stay inside those same squares, which lie in the unit disk. Both approximate coordinates and the downward-rounded squared radius are in $[0,1]$.
* **Trigonometric values.** Arguments $zu_i^2$ and $zs_i u_i$ differ by less than $300/P$ from the true ones. Reduction to $[-\pi,\pi]$ with the fixed-point constant adds less than $24/P$ in the argument modulo the true period. For the exponential series, each integer recurrence for $t^k/k!$ introduces at most $1/P$. Its contribution to the sum of all later errors, including itself, is at most $e^4/P<55/P$ since the successive denominators dominate the factorials. Through order 60 this costs at most $3300/P$. The absolute Taylor remainder is bounded by $4^{61}/61!<1/P$ on the real axis. Each sine and cosine error is below $5000/P$.
* **Receiver.** Averaging the disk phase first over angle and then over squared radius gives
$$
H_z(r)=\sum_{j,m\ge0}
\frac{(-B_0)^j (i\alpha)^m r^{2j}}{j!^2\,m!\,(j+m+1)},\qquad B_0=z^2/576,\quad\alpha=z/288 .
$$
This follows by the angular exponential series and $\int_0^1 t^{j+m}\,dt=1/(j+m+1)$. Absolute convergence permits integration. Here $B_0\le25/4$ and $\alpha\le5/24$. Cut at $j=22,m=16$. The two tails combined are below $10^{-20}$, as checked by the two geometric bounds in the code. The absolute sums in the other variable are bounded by $e^{5/24}<2$ and $e^{25/4}<600$. For the truncated polynomial the derivative in $r^2$ is bounded by $B_0e^{B_0+\alpha}$ and the one in $z$ by $(2B_0/z+1/288)e^{B_0+\alpha}$, with $e^{B_0+\alpha}<700$. Coordinate errors thus contribute less than $60000/P$. Coefficients are computed as exact fractions at the integer approximation of $z$ before flooring. The 23 coefficient floors and 23 Horner floors per component cost less than $100/P$ in complex norm, since the argument is in $[0,1]$. The total receiver error is below $10^{-18}$.
* **Assembly.** The two reflected pairs replace the source phases by a product of cosines. Multiply two unit phases, the receiver and the two cosines. Each exact factor has norm at most one and each error is below $10^{-18}$. The two complex fixed-point products add at most $2/P$ each. By telescoping, the error of the product is below $10^{-16}$. The remaining weighted sums and the factor $4/(N^2\,18^2)$ use integer arithmetic without rounding. The weights including the four reflections sum to one. The code uses the exact rational $z/\pi$ in the prefactor. Squaring changes power by less than $400(2+10^{-16})10^{-16}$. Flooring to units of $10^{-9}$ therefore gives a total node error smaller than $2\cdot10^{-9}$.

## 5. Normalization within each frequency slab

The [verifier](verify_all.py) evaluates 58,575 nodes. The integer transforms group all $48\cdot64\cdot8\cdot8^3=12{,}582{,}912$ Bernstein coefficients by frequency slab. Let $b_k$ be the least coefficient in slab $k$. Let $x_k$ be $z/1152$ at its left endpoint rounded down by replacing $\pi$ with $\lfloor P\pi\rfloor/P$. On the range in question, sinc is positive and decreasing. This follows by differentiating $\sin x-x\cos x$, whose derivative is $x\sin x$. The alternating series therefore gives
$$
0<\operatorname{sinc}(z/1152)\le 1-x_k^2/6+x_k^4/120.
$$
As a result,
$$
 J(A)\ge \min_{0\le k<48}
 \frac{\max(0,b_k-E_I-E_R-800E)}{(1-x_k^2/6+x_k^4/120)^2}.
$$
The three subtractions are respectively below $0.000088183$, $0.000000008$ and $0.000057636$. The minimizing *bound* occurs in zero-based slab 15 with $b_{15}=2000938294418429/360150000000000$. This does not locate a minimizer of the true gain. The [exact rational output](certificate.json) rounds down to **5.558843** at six decimal places.

For the upper bound, the corner at 440 kHz and $(4.5,0.5)$ mm is a grid node. There $z<55$, so the squared denominator is at least $(1-(55/1152)^2/6)^2$. Add $2\cdot10^{-9}+800E$ to its pre-normalization power sample before dividing by this quantity. Rounding up gives **5.559267**.

## 6. Comparison at a single point

[Issue #1700](https://github.com/OpenRSI-Foundation/physics-commons/issues/1700) reports $5.556<J(A_{1700})<5.556881$. Only its upper witness is needed. The optional [comparison program](compare.py) binds the [pinned geometry](https://github.com/DelicateNorman/pc-90116/blob/bce8d5dbe545e163cdb0c03c4c6b317f7d8f0359/submission/aperture.json) by SHA-256, checks the geometry with $N=216$, and splits each square three ways along each axis. At the same corner as above, use the quadrature and arithmetic estimates of Sections 2 and 4 with $N$ replaced by $648$ for the subcells. The degree-four upper and degree-six lower alternating sums for sinc use the two directed endpoints for $\pi$ respectively. The [result](point1700.json) is
$$
5.556880378\le G_{A_{1700}}(440\text{ kHz},(4.5,0.5)\text{ mm})\le5.556880559 .
$$
The minimum of that aperture cannot exceed this point value. Thus the separation is strict even without relying on the other submission's lower certificate. No claim about optimality, physical tolerances or equipment performance is made.
