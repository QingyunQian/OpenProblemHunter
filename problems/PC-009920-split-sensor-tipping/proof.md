# Synthetic recovery of tipping thresholds, response times and signed links

Partial identification and recovery benchmark with synthetic reduced-model records. It does not calibrate a physical cascade or its model discrepancy.

## Revision and scope

### What is identified and how error enters

Let $G\theta=h$ denote the clean moment system, with smallest singular value $s>0$. For the empirical system let $\|\widehat G-G\|\le u<s$, $\|\widehat h-h\|\le v$. For the full-column-rank least-squares estimate,
$$
\|\widehat\theta-\theta\|\le e=(v+u\|\theta\|)/(s-u).
$$
Apply the empirical pseudoinverse to $\widehat h-\widehat G\theta$ and use the singular-value perturbation bound. For $e<a_i$ the isolated threshold shifts by at most $2e/[3\sqrt3\,a_i(a_i-e)]$. A link larger than $e$ in magnitude retains its sign. If the clean equation has a residual, its norm must enter the numerator as well. This is an error propagation inequality, not a measured discrepancy bound or a confidence interval.

Independent instruments and polynomial measurement corrections are established, including Kuang and Lin (4, Example 2) and PSI-SINDy (7, B.1). Shahrabi et al. study data-driven stability with higher-order interactions and Lohmann et al. compare causal inference methods for tipping systems. Our benchmark fixes the normal form and units, estimates an isolated forcing threshold jointly with an unknown time column and all signed incoming links, and tests rank failure, reused readouts and omitted shared forcing against planted coefficients. It does not infer the physical validity of the normal form from that recovery.

Qingyun Qian and Huai-Ming Yu

## What the records can identify

Use the Earth-system tipping process of Wunderling et al., Eq. 2. Fix state units by the two unforced stable isolated roots $-1,1$, take a known temperature anomaly $T$, and use one time unit across runs. For element i,

$$\tau_i\dot x_i=x_i-x_i^3+a_iT+\tfrac12\sum_{j\ne i}d_{ij}(x_j+1).$$

All off-diagonal entries, including negative and zero entries, are free. In isolation the low branch ends at $-1/\sqrt3$ by differentiation, so $T_{\rm cri}=2/(3\sqrt3\,a_i)$ for positive a. The data must constrain the coefficient of T separately from the couplings. A time of crossing zero in a driven experiment estimates neither this fold nor its instantaneous coupled shift.

For each window use a vanishing-endpoint test function f, and brackets for integration in time. Construct a row of X and a response b

$$X=(\langle fT\rangle,\ (\langle f(x_j+1)/2\rangle)_{j\ne i},\ \langle f'x_i\rangle),\qquad b=\langle f(x_i^3-x_i)\rangle.$$

Integration by parts gives $X\theta=b$ with $\theta=(a_i,d_{i,\cdot},\tau_i)$. For exact weak data full column rank is necessary and sufficient for unique recovery at interior parameters. Indeed a null direction gives a segment of indistinguishable fits preserving both strict positivities. For full time records apply the same test to the span over **all** smooth windows. A null direction then kills the continuous residual distributionally and leaves the actual trajectories solutions of the perturbed ODE with the same starts. Conversely finitely many basis rows suffice if that span is full. A failure for one small window set alone need not imply failure for the full records. At constant equilibria the last column vanishes. If two sources track identically only their sum enters. Exciting one source from the high branch while others start low helps remove that confounding.

## Independent readouts

Each history has two synchronized readouts with additive conditionally independent, centered Gaussian errors of known variance $\sigma^2$, with the same latent trajectory. In the response replace $x^3-x$ by $y^3-(1+3\sigma^2)y$. This is unbiased by the Gaussian third moment. All columns are affine in measurements. Form $X_A,X_B,b_B$ and solve

$$M\hat\theta=v,\qquad M=X_A^t X_B,\quad v=X_A^t b_B.$$

Conditionally, the expectations equal the clean Gram and right side at the same quadrature nodes. In contrast, reusing one record introduces cross-noise moments including the variance in the derivative column. Unbiased moments do not imply an unbiased inverse. Averaging M and v over independent readout pairs gives almost sure consistency at fixed design for the clean quadrature fit by the strong law and continuity at a nonsingular Gram. Refining the mesh then gives the exact parameters when rank persists. Mixed or unobserved drivers, latent dynamics changing between readouts, or correlated sensor biases invalidate this argument.

A useful deterministic uncertainty rule is to average moments, compare with the exact integrated system and bound the two perturbations in spectral and Euclidean norm by e and g. If $s_{\min}(M)>e$ and the exact moment is consistent, then

$$\|\hat\theta-\theta\|\le (g+e\|\hat\theta\|)/(s_{\min}(M)-e).$$

Apply the exact inverse to the residual of the fitted vector to see this. Each link lies in the resulting coordinate interval. Invert the a interval in reverse order for the threshold, allowing an infinite upper bound if it reaches zero. This rule needs independent uncertainty bounds, not estimated here. In practice near singular records should elicit intervals or more experiments. The solver stops on tiny pivots. The following errors are directly against known truth.

## Controlled process records

Use Greenland, West Antarctica, Atlantic overturning and Amazon as the four reduced nodes, in that order. Parameters are synthetic test values chosen for signs, zeros and disparate speeds. No literature point estimates enter the fit. The time scales are (32,16,4,1), thresholds (1.8,2.3,3.8,4.2), and rows of the planted matrix are

~~~text
 0     0    -.11   0
 .13   0     .07   0
 .24  -.08   0     0
 0     0     .22   0
~~~

For each run ramp a common anomaly from zero to P over 40 units, hold to 120, decrease at the original speed to 0.1 P and hold to 160. Five all-low histories use P of 1.5, 2.4, 3.2, 4.6 and 5.4. Four single-high starts use 2, 2.45, 2.9 and 3.35. Integrate with RK4 step .05. For each two-unit window of width H take $f=30z^2(1-z)^2/H$ for relative position z in [0,1] and integrate with composite Simpson on 40 intervals. The identification routine sees the driver and noisy histories, with no prior signs, topology or time scales. The known equation class and state normalization are strong information.

For each noise level report the mean of 12 **per-run maxima** over nodes or edges. Columns give absolute threshold and link error, then relative time-scale error.

|SD|estimator|threshold|link|time|
|---:|---|---:|---:|---:|
|0|clean|<.00001|<.00001|.00001|
|.01|split|.02171|.01415|.01690|
|.01|reuse|.22569|.04720|.17517|
|.04|split|.17147|.06618|.10862|
|.04|reuse|1.84566|.19465|.77330|

Even the clean fit excluding T gives maximum link error .24756. Dropping all links gives maximum threshold error 1.22532. Evaluate an unseen all-low P of 4.05, using half-step reference integration and checking the first sampled positive state. The last .04 split fit gives (81.20,60.15,66.40,48.85) against (81.15,61.55,64.15,48.80). The clean no-links refit gives (84.90,55.30,51.35,36.95), even reversing the second and third nodes' order. The split example also falsely assigns about .058 to a zero link. This is an inverse test in a specified simulated process, including a failure mode. It does not establish the adequacy of the four-node approximation to field observations.

## Sources

- [PC-9920](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9920)
- [Wunderling et al., equations 1 and 2](https://esd.copernicus.org/articles/12/601/2021/)
- [Review of interaction evidence](https://esd.copernicus.org/articles/15/41/2024/), [methods overview](https://arxiv.org/abs/2511.01168)
- [Weak-form parameter estimation and identifiability](https://link.springer.com/article/10.1007/s11538-026-01639-x)

### Additional sources for the revision

[Kuang and Lin](https://proceedings.mlr.press/v331/kuang26a.html) · [PSI-SINDy](https://arxiv.org/pdf/2610.11486v1) · [Shahrabi et al.](https://www.nature.com/articles/s42005-025-02147-5) · [Lohmann et al.](https://npg.copernicus.org/articles/33/313/2026/)
