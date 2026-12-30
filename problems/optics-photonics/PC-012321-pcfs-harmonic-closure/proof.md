# What can be learned about frequency paths without resolving a jump?

**Partial result.** The old pair forecast is withdrawn. The 32 μs column excludes both design points under my own tolerance. A common limiting curve fits all 54 early ordinates with slack exceeding 0.0018. Two distinct finite-rate path laws, continuous OU and Poisson redraw, then fit simultaneously with a common linewidth and variance, yet admit arbitrarily small separation away from zero lag. A uniform finite independent-pair budget cannot be inferred under these assumptions. The late-column PSD obstruction remains.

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

The earlier three-column clock and mixture calculations cannot discriminate mechanisms once the common observation model fails. The fitted weights in Fig. 9b are likewise model dependent.

## 2. Both early columns admit one process across the bins

Use time in units of $10^{-4.5}$ s. Average uniformly over $[10^{-1/6},10^{1/6}]$ for the first bin and ten times those endpoints for the second. This is one admissible positive weighting. Set $H(d)=e^{-a|d|}$, $q(t)=e^{-Lt}$ and $z(d)=e^{-Bd^2}$. The table reports conservative upper bounds on the largest absolute residual divided by $3s+.02$ over all 27 settings per column.

|process|$a$|$B$|$L$|first|second|
|---|---:|---:|---:|---:|---:|
|stationary Poisson redraw|.811|2.89|2.153|.796|.784|
|stationary OU|.850|2.86|.955|.612|.754|

For the first law draw independent centered Gaussian frequencies of variance $B$ at each Poisson event. Given at least one event the endpoints are independent, giving $H[q+(1-q)z]$. The continuous Ornstein–Uhlenbeck law with stationary covariance $Bq(|t|)$ gives $H z^{1-q}$. Both $a$ values satisfy the lifetime bound. These are separate nuisance fits. The same parameters are used at every delay and both lags within each model. The verifier averages over 10,000 equal midpoint panels per bin. Both normalized contrasts are monotone in $t$ in $[0,1]$, so the mean quadrature error is bounded by the difference of upper and lower endpoint sums, at most $10^{-4}$. The tabulated residual fractions already include this allowance. The boxes are sensitivity tests without simultaneous coverage claims.

There is a general finite-resolution limitation. Smooth a finite-rate reset trajectory by causal interpolation over the preceding $\epsilon$ seconds, for example with a moving average. The new trajectory is continuous and agrees with the original at both endpoints except with probability at most $2\lambda\epsilon$. Every contrast changes by at most $4\lambda\epsilon$, uniformly in $d,t$. Conversely a continuous process sampled on a fine time mesh and held between updates approximates all these bounded characteristic functions by dominated convergence. Randomizing the mesh origin restores stationarity. This proves the limitation for broad path classes. The smoothed paths need not be Gaussian and the held paths need not be independent resets.

## 3. A common interior witness, including finite bins

The old matched design fails before any power calculation. Against the 32 μs column the Gaussian and redraw curves violate respectively 6 and 14 of 27 boxes. At 1 ns the predictions are 0.151291 and 0.258941, with observed 0.012515 and error bar 0.036991. I withdraw both the proposed discrimination claim for this emitter and the acquisition times.

In fact the two mechanisms need not be separated at all in the closure of the allowed predictions. Take **the same** $a=0.80552$, $B=2.75143$ in both laws. For the limiting contrast
$$
 C_*(d)=\exp(-a|d|-Bd^2)
$$
the smallest absolute slack $3s+.02-|C_*-y|$ is 0.00483229 in column one (0.45 ns) and 0.00181309 in column two (0.70 ns). These are minima over all 27 archived settings in each column. To find an interior point, intersect the strips in $(a,B)$ obtained by taking logs of the positive endpoints and omit lower endpoints at or below zero. A rational rounding of an interior solution suffices. The verifier uses the original decimal strings with 60-digit arithmetic. Even an error of $10^{-8}$ would leave both minima above 0.0018.

Set $q=\exp(-Lt)$, $z=\exp(-Bd^2)$. Since $z^s$ is convex in $s$,
$$
 z\le z^{1-q}\le (1-q)z+q\le z+q.
$$
Multiplication by the homogeneous factor cannot increase the width of this interval. Thus both the inter-model gap and the error from the common limit are bounded by $q$, uniformly over every optical delay. For both early lag bins, $t\ge10^{-1/6}$, so every $L\ge12$ gives width below 0.00029. This survives any common positive normalized bin weights. It supplies finite-rate data witnesses without a center-bin approximation. The fitted $T_2=2/a$ respects the lifetime bound.

## 4. Statistical consequence

Suppose the experiment has $N$ independent pairs and a minimum positive accessible lag $t_0$ in the same time units. Settings may depend on past binary outcomes. In the phase-averaged model the equal-port probability is $1/2+V^2 C/4$, with calibrated $0\le V\le1$. Couple the setting choices and the uniform random number for each binary draw up to the first mismatch. At any common history the mismatch probability is at most $e^{-Lt_0}/4$. A union bound then controls the total variation distance of the transcript laws by $N e^{-Lt_0}/4$. Every equal-prior classifier has error at least
$$
 \tfrac12\max\{0,1-N e^{-Lt_0}/4\}.
$$
Indeed its excess success over a coin toss is at most half the difference in probabilities of the event that it selects redraw. Given any finite budget and any positive tolerance, increase $L$ within the passing family to bring this lower bound within that tolerance of one half. Consequently even adaptive designs have minimax error one half over these two unbounded-rate classes under the stated observation model.

This is a conditional impossibility statement. Sending the rate to infinity is a formal limit and can violate slow spectral wandering. A measured rate ceiling, access to shorter lags, a separately fixed homogeneous envelope, or observations of correlated photon sequences would require a new analysis. The box witness alone implies no acquisition time. None of this makes the late column consistent.

[Reproduction and attribution](README.md)
