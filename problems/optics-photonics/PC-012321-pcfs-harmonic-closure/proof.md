# What can be learned about frequency paths without resolving a jump?

**Partial result.** The two early 1 mW PCFS columns admit both a stationary single-rate Poisson redraw law and continuous OU diffusion within 3s+0.02, even integrating over finite bins. The 0.68 s column fails a necessary positive-semidefiniteness test for every increment law with common positive weights, exponential homogeneous coherence and T₂ ≤ 3.8 ns. I withdraw the exclusions inferred from that column. A matched-contrast harmonic test can discriminate the specified models with independent calibration.

## 1. Test the reference before comparing clocks

For the [Fig. 5b data](https://zenodo.org/records/18771837), write $d$ for optical delay in ns and $t$ for photon separation. Under the slow-line approximation of [Delteil et al.](https://arxiv.org/abs/2511.11428), suppose that for a given lag bin,
$$C(d)=e^{-2|d|/T_2}\mathop{\rm Re}\mathbb E\exp(i d X),$$
where $X$ is the angular frequency increment with the same probability weighting for every optical delay. Use $T_1=1.9$ ns and $T_2\le2T_1$ as in the review. Then $u(d)=e^{|d|/1.9}C(d)$ must be positive definite. Indeed the real part symmetrizes the increment law and the remaining exponential is the characteristic function of an independent centered Cauchy variable (zero if its scale vanishes). Equivalently the quadratic form in any finite set of delays is an expected squared modulus.

The reviewer supplied the six-point witness $v=(1,-3,4,-4,3,-1)$ with spacing .10 ns. Set $u(0)=1$ exactly by normalization. The Toeplitz form is
$$
 Q=\|v\|^2+\sum_{j=1}^5 c_j C(.1j),\qquad
 c_j=2e^{.1j/1.9}\sum_{i=0}^{5-j}v_i v_{i+j}.
$$
With archived central values $y_j$ and tabulated errors $s_j$ from the 0.68 s column, $Q(y)=-6.078168$. Independent interval variation of each ordinate by $3s_j+f$ gives the exact box maximum $Q(y)+\sum |c_j|(3s_j+f)$. Even at $f=.02$ this is $-0.5873975$. The extra floor must reach **at least 0.0226071** to pass this one test. Passing would be necessary only. A non-Gaussian increment law would still fail. Delay-dependent normalization, the homogeneous response, weights and calibration must be rechecked before interpreting this column. The reduced table alone cannot resolve which assumption fails.

The older three-column clock and mixture calculations in the verifier are retained as historical algebra diagnostics. Neither discriminates mechanisms once the common observation model fails. The fitted weights in Fig. 9b are likewise model dependent.

## 2. Both early columns admit one process across the bins

Use time in units of $10^{-4.5}$ s. Average uniformly over $[10^{-1/6},10^{1/6}]$ for the first bin and ten times those endpoints for the second. This is one admissible positive weighting. Set $H(d)=e^{-a|d|}$, $q(t)=e^{-Lt}$ and $z(d)=e^{-Bd^2}$. The table reports conservative upper bounds on the largest absolute residual divided by $3s+.02$ over all 27 settings per column.

|process|$a$|$B$|$L$|first|second|
|---|---:|---:|---:|---:|---:|
|stationary Poisson redraw|.811|2.89|2.153|.796|.784|
|stationary OU|.850|2.86|.955|.612|.754|

For the first law draw independent centered Gaussian frequencies of variance $B$ at each Poisson event. Given at least one event the endpoints are independent, giving $H[q+(1-q)z]$. The continuous Ornstein–Uhlenbeck law with stationary covariance $Bq(|t|)$ gives $H z^{1-q}$. Both $a$ values satisfy the lifetime bound. These are separate nuisance fits. The same parameters are used at every delay and both lags within each model. The verifier averages over 10,000 equal midpoint panels per bin. Both normalized contrasts are monotone in $t$ in $[0,1]$, so the mean quadrature error is bounded by the difference of upper and lower endpoint sums, at most $10^{-4}$. The tabulated residual fractions already include this allowance. The boxes are sensitivity tests without simultaneous coverage claims.

There is a general finite-resolution limitation. Smooth a finite-rate reset trajectory by causal interpolation over the preceding $\epsilon$ seconds, for example with a moving average. The new trajectory is continuous and agrees with the original at both endpoints except with probability at most $2\lambda\epsilon$. Every contrast changes by at most $4\lambda\epsilon$, uniformly in $d,t$. Conversely a continuous process sampled on a fine time mesh and held between updates approximates all these bounded characteristic functions by dominated convergence. Randomizing the mesh origin restores stationarity. This proves the limitation for broad path classes. The smoothed paths need not be Gaussian and the held paths need not be independent resets.

## 3. A harmonic closure at the same photon lag

Measure $C(d)$ and $C(2d)$ at the same narrow lag. Independently calibrate the homogeneous visibility factors $H$ using rapid pairs well past antibunching but before appreciable wandering, with a short-lag extrapolation and a laser transfer calibration. Interleave optical settings and monitor the orthogonal channel. With $h=H(d)$ and $H(2d)=h^2$, form
\[
 D=C(2d)-C(d)^4/h^2 .
\]
For a general calibrated envelope use $H(2d)[C(d)/H(d)]^4$ as the subtraction. For Gaussian increments $D=0$ at each lag, regardless of correlation time. For Gaussian-envelope jumps put $z=e^{-Bd^2}$ with stationary angular variance $B$. Then
\[
 D/h^2=q+(1-q)z^4-[q+(1-q)z]^4>0
\]
by strict convexity for $0<q,z<1$. A positive result detects a nontrivial variance mixture. Other non-Gaussian mechanisms can also produce it.

Use $T_2=2.57564$ ns from Fig. 6 and a planning point $q=.54$ near Fig. 9b at 32 μs. Take $B=3$ rad²/ns² as a design value on the observed broadening scale, **as a prospective contrast comparison independent of the early feasibility fits**. Choose $d=.50$ ns, within the existing 1.30 ns delay range. Match the Gaussian width by requiring identical first contrast .51362. The second contrasts are .15129 and .25894. The predicted gap .10765 remains useful even with a 3% relative error in $h$, shifting the Gaussian subtraction by at most .00951 here.

Binning can itself make a positive residual. For OU motion, $u(t)=\exp[-Bd^2(1-e^{-t/T})]$ has $|u'|\le Bd^2/(et)$ uniformly in $T$. Taylor's bound on the Jensen gap of $u^4$ is $6\,\mathrm{Var}(u)$. In 31–33 μs this bounds the residual by .000219 after multiplication by $h^2$. For a wider uniform 22–42 μs bin, directly integrating the matched OU and reset curves gives .00145 and .10770 respectively. Both rates in that calculation are fixed by their values at 32 μs.

## 4. Statistical feasibility

Randomize the common interferometer phase uniformly across trials while keeping it effectively constant within a pair. For output-port labels $\pm1$ and single-photon fringe visibility $V$, the product has mean $V^2 C/2$ from averaging two cosines. Thus the probability of equal labels is $(1+V^2 C/2)/2$. Use both same-port and opposite-port pairs with dead-time correction. Randomization or stratified phase cycling, background calibration and independent pairs matter.

At $V=.8$ assumed and $10^5$ independent pairs **per setting**, 30,000 synthetic two-setting experiments give standard deviations .0151 for $D$ in either case. The Gaussian 99th percentile is .0343 and the jump 1st percentile is .0716. Direct simulation of the frequency increments separately checks the analytic contrasts. These are planning distributions under stated assumptions.

At total detected rate $R$ and bin width $w$, the ideal available positive-lag pair rate is $R^2 w$ for flat intensity correlation. Taking the Fig. S4a parallel-channel rates literally as labeled gives $R=153.3$ Hz, a scale estimate rather than a measured 1 mW rate for the proposed run. At 20 μs width this implies about 118 hours for both settings, versus 2.78 hours at 1,000 counts/s. The narrow 2 μs bin costs ten times as long. These are optimistic exposure times. Use block uncertainties over phase cycles, discard reused photons or correct the effective sample size, and allow extra acquisition for calibration. If the instrument drifts by a substantial fraction of the predicted gap, the result is inconclusive.

[Verifier](verify.py) · [Numerical output](check.txt) · [Data provenance](README.md)
