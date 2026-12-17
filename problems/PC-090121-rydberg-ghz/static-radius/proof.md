# Robustness of the 64-segment eight-atom pulse

All controls are the exact decimals in [submission.json](submission/submission.json). The system, target and units are those of [Belenky's benchmark](https://github.com/radiatus-generis/rydberg-ghz-transfer/tree/f4895731b565c6f23c56ad9e67653943107b577e). Let $F(x)$ be the eight-atom Néel GHZ fidelity when the drive is multiplied by $1+x$ in every segment. Define
$$
r_*=\sup\{r\ge0:\ F(x)\ge 0.995\text{ for every }|x|\le r\}.
$$

**Results for this pulse.** Its symmetric radius satisfies
$$
\frac{2271747143}{107374182400}\le r_* <
\frac{4543494287}{214748364800}.
$$
The interval width is less than $4.66\cdot 10^{-12}$. For every $|x|\le 0.02$, we also allow an arbitrary additional amplitude error $e_k$ in each segment. With multiplier $1+x+e_k$ and $|e_k|\le 2\cdot10^{-5}$ the fidelity stays above $0.995$. No distributional hypothesis or cancellation of the errors is needed.

## Pointwise certificate

I use the full-space integer propagator and rational interpolation routines of [Zhang and Cui, #1782](https://github.com/OpenRSI-Foundation/physics-commons/issues/1782), [code](https://github.com/DelicateNorman/pc-90121/blob/695eb7915bb097dd98e32fe476e604f5aaf51019/rigor.py) and [error analysis, §§2–4](https://github.com/DelicateNorman/pc-90121/blob/695eb7915bb097dd98e32fe476e604f5aaf51019/proof.md). The input, parameter interval and task of locating the limiting radius change. I call their pointwise evaluation directly with the rational sample points below. Their test that locates the minimum of their own schedule is unnecessary here.

The same pointwise error bound $\eta=2^{-88}$ applies. In detail, the code subtracts a scalar phase, encloses the rotated coefficients and checks the scaled one-segment generator bound $B\le128$ at each new sample. At scale $S=2^{320}$, diagonal errors are less than $1/S$, and each of at most eight off-diagonal entries has complex error less than $4/S$. The Hermitian perturbation is bounded in operator norm by $33/S$, which bounds the exponential error by unitarity and Duhamel's formula. The Taylor truncation has error below $2^{-100}$ by the checked factorial test. Directed rounding in Horner's rule adds less than $23e^{128}/S$ in vector norm since each update has error below $\sqrt{512}/S$ and its later factors sum to at most $e^{128}$. The computed input at each segment has norm at most two, as checked. Thus a segment costs less than $2(33/S+2^{-100})+23e^{128}/S<2^{-98}$. After at most 64 segments the norm error is below $2^{-92}$. Taking the squared overlap with the unit target changes this by at most a factor of three. All sample checks run with assertions enabled.

## Whole-interval certificate

Write $a=1/40$, $x=a(2y-1)$ and $f(y)=F(x)$ for $0\le y\le1$. For each $j\ge1$,
$$
|f^{(j)}(y)|\le R^j,\qquad R=16a\sum_k d_k\Omega_k .
$$
Indeed the derivative of the Hamiltonian with respect to $y$ has norm at most $8a\Omega_k$ from the eight rotated single-spin flips. The derivative of the commutator generator has induced trace norm at most twice that. Differentiating the density evolution $j$ times gives the same homogeneous evolution and $j$ times the derivative of the generator acting on the preceding derivative. Unitary trace-norm preservation and induction give the asserted power of the integrated norm, also bounding the target probability derivative.

For degree $m=28$, take samples at $y_i=i/m$. Let $P$ interpolate the returned rational values. At $z=my\in[k,k+1]$, bound the node distances by $k+1-i$ to the left and by $i-k$ to the right. These integer bounds have product $(k+1)!(m-k)!\le m!$ and still give at most $m!$ after omitting any one factor. Hence the interpolation remainder using exact values is bounded by $(R/m)^{m+1}/(m+1)$. The absolute Lagrange weight for node $i$ is bounded by $\binom mi$. Adding the effect of sample errors gives
$$
\|P-f\|_\infty\le E=(R/m)^{m+1}/(m+1)+2^m\eta<1.78\cdot10^{-13}.
$$

The [radius code](radius.py) recovers the Bernstein coefficients with exact rational arithmetic and restricts them to the desired subinterval by two de Casteljau splits. Bernstein basis functions are nonnegative and sum to one, and the two extreme coefficients equal the endpoint values. For a trial radius $s$, restrict to $[(a-s)/(2a),(a+s)/(2a)]$. A minimum coefficient greater than $0.995+E$ certifies the whole interval. An endpoint coefficient below $0.995-E$ disproves feasibility, also excluding larger radii. This bisection uses nested intervals, with no assumption about the shape of $F$.

The [output](radius.txt) gives a uniform lower bound above $0.99500000000050$ at the lower radius and an upper bound below $0.99499999999921$ at the negative endpoint of the upper radius. Continuity gives strict separation from that upper radius. The same interval test gives $F(x)>0.99540304$ for all $|x|\le 0.02$.

## Independent segment errors

The Hamiltonian perturbation on segment $k$ has operator norm at most $4\Omega_k|e_k|$. Comparing the two unitary propagators by Duhamel's formula and telescoping gives a final state error bounded by $4\sum_k d_k\Omega_k |e_k|$. Project onto the orthogonal complement of the target. Its norm before this perturbation is $\sqrt{1-F(x)}$. Since $\sum d_k<30$ and $\Omega_k\le1$, its norm afterwards is less than
$$
\sqrt{1-0.99540304}+4\cdot30\cdot0.00002 < 0.06781+0.0024=0.07021.
$$
Its square is below $0.005$. This proves the claimed uniform guarantee for the stated additive change of the drive multiplier. It does not bound detuning, timing, motion, loss, or other hardware errors.
