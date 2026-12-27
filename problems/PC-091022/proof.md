# Comparing two scales of a stationary half-turn

## Bounds and dependencies

For the unit-radius rolling problem of [#9028](https://github.com/OpenRSI-Foundation/physics-commons/issues/9028) I obtain

$$
 12.002<L_{\rm all}\le L_{\rm sym}<14.590748 .
$$

The lower number uses the ordinary (non-robust) angle comparison of [Zhang and Cui, sections 2–8](https://github.com/DelicateNorman/robust-rolling-loops/blob/15c21309465667dee336e3c44b4e471ab057e67a/proof.pdf) as a lemma. Their proof of that input is separate from this certificate. The new two-scale inequality and the exact feasible upper construction are independent of that lemma. The upper bound holds even with a smooth periodic direction. This reduces both sides of the uncertainty interval in the proposal (11.55969, 15.24868) and goes below the reported 32-segment numerical value of about 14.6791. The equality of the two infima remains open.

## 1. A half-turn drift on the quaternion sphere

Let \(Q_b(s)\) be the lift at length parameter \(b\), so \(Q_b'=Q_b b u/2\) with \(u\) a horizontal pure imaginary quaternion of unit norm. Write \(f(b)=\operatorname{Re}Q_b(1)\). For a robust track of length \(T\), \(f(T)=f'(T)=0\), since the scale in the question is \(b=\rho T\). Put \(k=Q_T(1)\), a unit imaginary quaternion. It can point in any direction.

**Two-scale inequality.** For every real \(z\),

$$
 2\arccos(-f(z))\ \le\ \sqrt{(T-z)^2+\pi^2}.
$$

In fact, with \(V(s)=Q_T(s)u(s)Q_T(s)^{-1}\) and \(W(s)=Q_z(s)Q_T(s)^{-1}\), direct differentiation gives

$$
 W'=W(z-T)V/2,\qquad W(0)=1 .
$$

Differentiating in \(z\) at \(T\) gives \(f'(T)=-\tfrac12\int_0^1 V\cdot k\,ds\). These differentiations are valid for measurable bounded controls by the iterated integral expansion. Consider the auxiliary curve

$$
 Y(s)=W(s)\exp(-\pi s k/2).
$$

It starts at 1 and ends at \(-Q_z(1)\), because \(Q_T(1)^{-1}=-k\) and \((-k)^2=-1\). Translation by unit quaternions preserves speed. Its integrated squared speed is

$$
 \int_0^1 |Y'|^2 ds
 =\tfrac14\int_0^1 |(z-T)V-\pi k|^2 ds
 =\tfrac14((z-T)^2+\pi^2).
$$

Here the added drift commutes with \(k\), and stationarity kills exactly the cross term. Spherical distance on the unit three-sphere is bounded by length, in turn bounded by the root mean square speed. This proves the inequality. Using the opposite drift gives the companion bound for \(2\arccos f(z)\). In particular as \(z\to T\), \(|f(z)|\le (T-z)^2/(4\pi)+O((T-z)^4)\). The global inequality avoids a Taylor remainder over a finite interval.

## 2. Ordinary comparison and rigorous evaluation

The specific input from Zhang and Cui is that for closed zero-area shapes at \(0\le z\le T_0\),

$$
 2\arccos f(z)\le\beta(z)=\int_0^z
 \frac{a^2\,da}{\sqrt{a^4+Ua^2+B}},\qquad \beta(T_0)=\pi .
$$

Here \(K,E\) are the complete elliptic integrals with parameter \(m\), \(K(m)=2E(m)\), \(\omega=4K(m)\), \(U=2(2m-1)\omega^2\), \(B=\omega^4\). Thus \(T\ge T_0\). For \(0<z<T_0\), taking the complementary spherical angle gives

$$
 T\ge z+\sqrt{(2\pi-\beta(z))^2-\pi^2}.
$$

For reproducibility [verify.py](verify.py) uses the following rational estimates.

* A lower bound for \(\pi\) follows from the alternating sums for \(16\arctan(1/5)-4\arctan(1/239)\). At \(m_0=0.82611476\) put \(a_j=m_0^j(\binom{2j}{j}/4^j)^2\). Binomial expansion and integration of even powers of sine give \(2K/\pi=\sum a_j\) and \(2(K-2E)/\pi=-1+\sum_{j\ge1}a_j(2j+1)/(2j-1)\) at \(m_0\). The latter is negative using 160 terms and the tail bound \(3m_0^{161}/(1-m_0)\). Strict monotonicity gives \(m>m_0\). The lower sum for \(K\) yields \(U>112.439,\ B>7429.8\).
* Decrease the constants in the integrand to those lower bounds and use a right sum with 500000 equal subintervals at \(z=9.775\). The integrand is increasing by division through by \(a^2\) for \(a>0\). The square root in each denominator is rounded down after clearing the common grid denominator, and each quotient up. This gives \(\beta(z)<608072613/250000000<\pi\), verifying the chosen scale is admissible. The squared comparison at that scale proves the lower bound. The expression under the radical is increasing in \(\pi\) and decreasing in \(\beta\) on this range.

## 3. Symmetric closed track of circular pieces

Split the first half of the unit time into \(N=48\) equal pieces. On piece \(j\), in local time \(0\le v\le1\), take

$$
 \theta(v)=\theta_j+(2v-1)b_j,\qquad
 u=(\cos\theta,\sin\theta).
$$

Run these velocities in reverse chronological order on the second half, **without changing their signs**. Write \(W_j=\operatorname{sinc} b_j\) with \(\operatorname{sinc} x=\sin(x)/x\) and continuous value one at zero. The full endpoint displacement in normalized coordinates is

$$
 D=\frac1N\sum_j W_j(\cos\theta_j,\sin\theta_j).
$$

If \(D=0\), then \(x(1-s)=-x(s)\), so signed area vanishes exactly. Physical positions are \(TJx\) in the problem's convention.

Let \(i,j_0,k_0\) be the fixed Cartesian quaternion units and \(Z(\alpha)=\exp(k_0\alpha)\). For one piece set \(t=\rho T/(4N)\), \(\theta=\theta_j\), \(b=b_j\). Multiplying the moving solution on the right by \(Z(\theta(v)/2)\) gives a constant generator \(ti+bk_0\) in local time. The increment is therefore

$$
 Z((\theta-b)/2)\exp(ti+bk_0)Z(-(\theta+b)/2).
$$

With \(H^2=t^2+b^2,\ c=\cos b,\ W=\operatorname{sinc} b,\ p=\cos H,\ q=\operatorname{sinc}H\), its four components are

$$
 (pc+b^2 q W,\ tq\cos\theta,\ tq\sin\theta,\ b(qc-pW)).
$$

Reversing the piece replaces \(b\) by \(-b\), changing only the last component. The verifier multiplies all 96 increments in chronological order. No time-stepping accuracy assumption is involved.

## 4. Certifying a true zero

The block `data` in [verify.py](verify.py) lists the length, 48 midpoint angles and 48 half-increments as exact decimal rationals. Allow only \(X=(T,\theta_{48},\theta_{14},\theta_1)\) to vary in a closed max-norm cube of radius \(r=10^{-10}\) about this center \(X_0\). Let

$$
 F(X)=(D_1,D_2,c(X,1),\partial_\rho c(X,1))
$$

where \(c(X,\rho)\) is the final scalar. The decimal center is a seed. The following argument gives a zero inside the cube.

**Derivative bounds.** Throughout the cube extended by the forward-difference steps below, every mixed partial of orders one through three of the ODE generator \(\rho Tu/2\) in \(X,\rho\) has norm at most 8 almost everywhere, since \(T<15,\ \rho\le1+10^{-18}\), angular derivatives are supported on the corresponding fixed pieces and their norm is at most one. Differentiate the integral evolution by inserting differentiated generators between unitary propagators. For \(k\) labeled derivatives, a set partition into \(l\) nonempty blocks accounts for one insertion for each block. The \(l!\) time orderings cancel the simplex volume \(1/l!\) in the bound. This gives \(8,\ 8+8^2,\ 8+3\cdot8^2+8^3\), all below 1000. Direct integration gives the same coarse bound for displacement. In particular all second derivatives of \(F\) are bounded entrywise by 1000.

**Intervals.** The rational step is \(h=10^{-18}\). Evaluate a forward difference of \(c\) in \(\rho\) for the fourth component. The residual error in that component is bounded by \(1000h\). Take forward differences of all components for the matrix. Each mixed difference is the average mixed derivative on a square of side \(h\). Thus every matrix entry differs from the true Jacobian anywhere in the cube by at most \(1000(2h+4r)\) in addition to interval rounding. All elementary intervals in `raw` are outward integer multiples of \(10^{-78}\). For cosine and sinc the Horner series ends with power 116 of the real argument. On \([-7,7]\) the alternating remainder is at most \(7^{118}/118!<10^{-78}\). The program checks the argument range and the remainder comparison.

**Contraction.** Invert the rational midpoint matrix of differences exactly, obtaining \(A\). Denote by \(\tilde F,\tilde J\) the interval differences before truncation error. Each row \(a_i\) passes

$$
 \sup |a_i\tilde F|+1000h|A_{i4}|<10^{-12},\qquad
 \sum_j\sup|\delta_{ij}-(A\tilde J)_{ij}|
 +4\|a_i\|_1\,1000(2h+4r)<0.001 .
$$

Consequently \(X\mapsto X-AF(X)\) maps the cube strictly inside itself and contracts there. Its fixed point satisfies all four exact requirements, and the length throughout the cube is below \(14.590748\).

**Smooth version.** Extend the piecewise angle periodically and convolve the angle with a smooth even approximate identity on the time circle. Exponentiate to define the unit direction. The even time symmetry persists. The angles and their first parameter derivatives converge in \(L^1\) uniformly on the cube since they are finite affine combinations of fixed piecewise functions with bounded coefficients. The bounded directions and first parameter derivatives therefore converge in \(L^1\) as well. The propagator and its parameter and mixed scale derivatives converge uniformly in the parameters by the same insertion formulas. Hence the smoothed \(F\) converges in \(C^1\) on the cube. Both strict contraction inequalities with the fixed matrix \(A\) persist with slack sufficient for the self-map, giving a smooth feasible track below the same length ceiling.

## Limitations

The control comparison applies with no point symmetry and uses scalar stationarity only. The upper construction lies inside the symmetric class. Neither step identifies a global minimizer or excludes a shorter asymmetric loop. The [verification output](trace/check.txt) checks arithmetic and feasibility conditions, leaving the cited ordinary comparison and the analytic arguments for mathematical review.
