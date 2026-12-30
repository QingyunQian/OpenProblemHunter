# PC-6821 · Conditional Bose interpolation and a finite-sample obstruction to torque certification

**Partial result.** Interpolation on a previously solved device only. The required absolute spectral norm for the specific gear is unknown. No certified prediction from geometry is claimed.

The review proposed the polynomial comparison. I reproduce it, separate the conditional bound from the data and prove an obstruction to inferring its premise in the unrestricted signed-kernel class.

## Reduction

Take the cold coaxial gear with the warm six-blade pinwheel in Fig. 8 of Reid et al., $d=3\,\mu$m, environment and gear at zero temperature. Use the plotted torque per moment of inertia $A=\mathcal T_z/I_z$ in rad s$^{-2}$. Multiplying every ordinate and bound by the same positive $I_z$ gives torque. The stated approximate outer radius and thickness alone would not specify $I_z$ of a perforated gear.

In linear fluctuational electrodynamics with temperature-independent optical response and fixed geometry, the thermal excess is
$$
 A(\beta)=\int_{0}^{\infty}n(\beta u)\,d\Gamma(u),\qquad
 n(x)=(e^x-1)^{-1},\quad \beta=1/T,\quad u=\hbar\omega/k_B .
$$
This follows from thermal source covariance proportional to $\hbar\omega n$, field propagation linear in sources and the quadratic torque observable. Put all temperature-independent factors, including scattering by both objects, in the **signed** spectral measure. No self-torque of an isolated emitter or plane-wave absorption spectrum is silently used for this two-body kernel. A change of sign is possible because competing spectral contributions reweight with temperature. A static or zero-point torque, if present, must be subtracted from the thermal excess.

Here is a separable approximation of the Bose kernel itself. Specify a hot envelope $T_H$ larger than the calibration and target temperatures. Write $\beta_H=1/T_H$, $b=1/T_c-\beta_H>0$ and
$$
 z(T)=\frac{\beta-\beta_H-b}{\beta-\beta_H+b},\qquad
 z_j=z(T_j),\quad D(z)=\prod_j(1-z_j z).
$$
For distinct calibration points define
$$
 w_j(z)=\frac{D(z_j)}{D(z)}\prod_{k\ne j}\frac{z-z_k}{z_j-z_k}.
$$
Replace $n(\beta u)$ by $\sum_j w_j(z)n(\beta_j u)$. Thus the reduced response uses only $\sum_j w_j A_j$. The same weights apply to any geometry, force or torque component. Only the $A_j$ are geometry-specific. They can be integrated offline against a spectral solver, measured, or taken from available full-wave calculations. There is no new electromagnetic solve for a new source temperature.

## A bound conditional on an absolute spectral integral

Assume the finite absolute hot response $M=\int n(\beta_H u)\,d|\Gamma|(u)$. The normalized spectral kernel as a function of complex $z$ has modulus at most one in the disk, since $\Re\beta>\beta_H$ there and $|e^{\beta u}-1|\ge e^{\Re\beta u}-1$. Therefore the transformed response $f(z)$ is analytic and bounded by $M$ there. Its Hardy $H^2$ norm, the square root of the sum of squared Taylor coefficients, is at most $M$ by circle averages.

The approximation is the orthogonal projection on the span of the evaluation kernels $(1-z_j z)^{-1}$. These span all polynomials of degree below the node count divided by $D$, as is seen by multiplying by $D$ and evaluating at its simple roots (a zero node adds the constant kernel). The residual vanishes at all nodes by interpolation, hence is orthogonal to the span by the Taylor coefficient inner product. Its norm is at most $M$. Divide out the zeros by
$$
 B(z)=\prod_j\frac{z-z_j}{1-z_j z}.
$$
Division preserves this norm since $|B|=1$ on the circle, with uniform convergence of its modulus to one as the circle approaches the boundary. Evaluation of the quotient by Cauchy–Schwarz gives the bound below, including arbitrary calibration errors of size at most $\delta$.
$$
 |A-\widehat A|\le M\eta+\delta\Lambda,\qquad
 \eta=\frac{|B(z)|}{\sqrt{1-z^2}},\quad \Lambda=\sum_j|w_j|.
$$
For real temperatures inside a compact subinterval of the disk, $\eta$ decays geometrically as one adds distinct nodes confined to a compact interior interval. Ill-conditioned calibration can instead increase $\Lambda$. These two effects must be balanced. Near a zero one controls **absolute** torque, and sign is certified wherever $|\widehat A|>M\eta+\delta\Lambda$. The net signed response at $T_H$ is a lower bound on $M$, not an upper bound.

A sharper factor in place of $\eta$ is the maximum absolute normalized kernel residual on $s=\beta_Hu\ge0$. Set $r=T_H/T$. The normalized kernel is
$$
 Q_r(s)=\frac{e^s-1}{e^{rs}-1}=e^{-(r-1)s}\frac{1-e^{-s}}{1-e^{-rs}},\quad Q_r(0)=1/r.
$$
In the verifier $Q_r-\sum w_j Q_{r_j}$ is sampled up to $s=120$ with spacing .0002. Beyond 120 bound each term by $e^{-120(r-1)}$. In between, use linear interpolation remainder $h^2\sup|F''|/8$. Indeed $Q_r$ is the ratio of $\int_0^1e^{ts}dt$ to $\int_0^r e^{ts}dt$. Its logarithmic derivative is a difference of means bounded in absolute value by $r$, and the second log derivative is a difference of variances bounded by $(1+r^2)/4$. Since $Q_r\le1$, the sum of these latter bounds and $r^2$ controls $|Q_r''|$. Apply the triangle inequality with absolute weights. This second computation includes mesh and tail corrections in ordinary double precision, with no interval treatment of rounding. The analytic disk bound needs no frequency grid.

## Test against Fig. 8

Use $T_H=300$ K, $T_c=170$ K and only the six red-curve values at 100, 120, 140, 200, 230 and 260 K as inputs. The comparison points below are excluded from calibration. These are retrospective withheld-point checks on a published figure. No blind experimental trial is claimed.

| $T$ (K) | reduced $10^3 A$ | full-wave plot $10^3 A$ | $\eta$ | $\Lambda$ |
|---:|---:|---:|---:|---:|
|150|−1.0680|−1.0684|.000585|2.115|
|160|−.6967|−.6945|.001267|2.871|
|170|−.1909|−.1917|.001724|3.113|
|180|+.4553|+.4551|.001690|2.810|
|190|+1.2463|+1.2459|.001065|2.044|

The reduced zero is about 173.2 K, versus 173.0 K from the straight segment connecting the 170 and 180 K plot values. Other eight-node sets in the verifier shift the estimate by less than 0.1 K. The graphical data support a bracket of 170–180 K. The caption's approximate 160 K describes a family of spacings. At 3 μm the red curve is still negative there.

For reproducibility the verifier records the plotted path coordinates. With Poppler's SVG conversion of PDF page 15, take the connecting stroke with RGB percentages approximately (90.19,12.16,5.88). The first coordinate before the axis-exchanging transform is the ordinate. Use ticks 471.569657 and 54.165563 for 0 and .020. The temperature index is in 10 K steps starting at zero. Path quantization of about 0.1 coordinate corresponds to about $5\times10^{-6}$ rad s$^{-2}$. Digits above allow arithmetic checks. The largest discrepancy, $2.3\times10^{-6}$ or less, is within plausible graphical uncertainty.

As an example of a sufficient operating regime, $\delta\le10^{-5}$ and $M\le0.09$ in angular-acceleration units suffice at all five test points by the disk bound. With the numerical spectral factor the tightest allowed $M$ is about 0.249, at 170 K. The paper does not supply the absolute spectral integral needed to verify such a premise directly. The comparison is empirical while the bound is conditional. Near-complete spectral cancellation, temperature-dependent gold response, or changes in separation or pattern require new checks or recalibration. This is a reduced temperature-sweep method for a fixed device, with no claim of predicting an uncalibrated geometry from a local proximity law.

## Direct baseline and what the samples cannot certify

At exactly the same six temperatures a degree-five polynomial has maximum discrepancy $1.874\,10^{-6}$ over the five held-out points and a zero at 173.185 K. This slightly beats the Bose rule in sampled error. The advantage of the latter is an explicit sensitivity bound conditional on $M$. There is no demonstrated accuracy or computational advantage over the polynomial on this data set.

In fact **no finite set of exact temperature samples supplies the required upper bound** within the signed spectral class used above. For distinct inverse temperatures the functions $u\mapsto n(\beta_j u)$ are linearly independent on $u>0$. In a vanishing linear combination multiply by $e^{\beta_{\min}u}$ and send $u$ to infinity to kill all but the slowest term, then repeat. Add any distinct query temperature. The evaluation vectors span the full enlarged space, since a proper span would give a linear dependence. Choose as many positive frequencies as there are enlarged rows so the evaluation matrix is invertible. Solving against the unit vector of the query yields a signed atomic spectrum invisible at every original temperature and giving one at the query. Its absolute hot norm is positive and finite. Adding arbitrary multiples preserves every input, varies the query without bound and makes $M$ unbounded by the reverse triangle inequality. The same construction works against all finitely many plotted values if the query is off-grid.

This argument concerns the interpolation class. It does not show that all such signed spectra are achievable for the actual gear. A geometry-specific bound would need an independent electrodynamic constraint or spectral calculation. I withdraw any certification of the Fig. 8 reversal by the conditional error inequality. The figure supplies the empirical bracket directly.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006821/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13726#issuecomment-8206187096) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/7a7a28be9943c550be7dc913930059796e1b6171/problems/optics-photonics/PC-006821-thermal-reversal) · [Sources and checks](README.md)
