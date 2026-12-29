# Matched plasmoid size windows distinguish exponential tails from pooling bias

## Finding

The large apparent power-law preference of the multi-instrument solar sample is **not identified as an intrinsic size law**. A change of sampling window can account for it. Using the published summaries, every compatible assignment of widths in the stated ranges gives a pooled power-versus-exponential log-likelihood advantage above 47.7 if the intervening gaps are treated as observable. Conditioning on instrument and comparing equal fivefold dynamic ranges gives a score difference between −3.13 and +2.74, with both signs attainable. On two fivefold windows the independent Cluster flux-transfer-event size histogram instead favors an exponential, even under an adverse one-count error in every retained bin. These finite-window results use sizes only. A flux distribution would require a separate conversion and selection model.

There is an exact degeneracy between growth and removal, the available range in units of plasma and system scales, and size-dependent detection. Below I quantify it and give conditions for breaking it. In particular, these data do not uniquely require a different reconnection regime in the Sun and magnetosphere.

## Same statistic, controlled windows

The most direct comparison is **within** the single post-CME event of Patel et al. (2020), sections on size and speed distributions and Figures 6–7. Use the average of the two measured axes at first identification in each instrument's field of view. Units are Mm. The published inputs are

| instrument | number | window | mean | median | additional count |
|---|---:|---:|---:|---:|---|
| AIA up |16|4–8|5.65|5.28|10 in 4–6|
| AIA down |20|2–10|5.92|5.65|14 in 4–6|
| K-Cor |24|30–150|64|54| |
| LASCO/C2 |17|320–750|510|456| |

Use 2–10 for the combined AIA window. This and K-Cor have *exactly* the same dynamic range, \(x=w/a\in[1,5]\), where \(a\) is the lower window edge. Thus a common slope in \(x\) compares shape with the trivial change of units removed. A common exponential in \(x\) allows its physical scale to follow the window. Also test common physical parameters and separately fitted instrument parameters. The endpoints are analysis cuts from the reported ranges, **not** independently calibrated completeness thresholds. Some structures evolve between fields of view. The likelihood is therefore a descriptive product score for detections, without assuming 77 independent births or interpreting the score as a model probability.

For a density on \([a,b]\) use
\[
 Z_P(p)=\frac{b^{1-p}-a^{1-p}}{1-p},\qquad
 Z_E(q)=\frac{e^{-qa}-e^{-qb}}q,\qquad p,q\ge0
\]
with the continuous limits. The competing densities are \(w^{-p}/Z_P\) and \(e^{-qw}/Z_E\). For several windows, the fitted log score is the maximum of
\[
 -pL-\sum_j n_j\log Z_{P,j}(p)
 \quad\text{or}\quad
 -qT-\sum_j n_j\log Z_{E,j}(q),
 \qquad L=\sum_i\log w_i,\quad T=\sum_i w_i .
\]
Let \(\Delta\) be the first maximum minus the second, in natural logarithms. Both objectives are concave because their second derivatives are negative sums of model variances of the sufficient statistics. They are monotone decreasing in their respective data sums after maximization.

### Bounding the likelihood without inventing individual widths

For each sample sort the unknown widths. Window limits, bin membership and the reported median give nondecreasing rank bounds \(\ell_i\le w_i\le h_i\). For even \(n\) only require the lower middle order statistic to be at most the upper median bound and the upper middle order statistic to be at least the lower bound. This relaxation can only enlarge the final interval. For the downward sample enumerate all splits of the six noncentral detections between the outer bins. Roundoff allowances are ±0.005 Mm for the two AIA means and medians, ±0.5 Mm for the others. The sums lie in \([T_-,T_+]\) from these means intersected with the rank boxes.

At the minimum feasible total start from all lower bounds and put the remaining mass into the largest ranks first, up to their upper bounds. Every upper tail is then as large as permitted by both its own upper bounds and the remaining lower bounds. The resulting vector majorizes every other feasible vector of that total. Concavity of the logarithm gives a lower bound \(L_-\). At the maximum feasible total the largest log sum \(L_+\) is obtained by clipping a common level into each rank interval, by equal marginal log derivatives on the free ranks. Monotonicity justifies the use of the total endpoints. These arguments also follow by transferring mass between any two unsaturated ranks. Evaluate the power score at \(L_+\) and the exponential score at \(T_-\) to bound \(\Delta\) from below, and reverse endpoints for the upper bound. The enclosure ignores correlation between the two sums and is conservative.

| Solar test | outer bounds on \(\Delta\), rounded out |
|---|---:|
| AIA only | −0.142 to −0.082 |
| K-Cor only | −3.576 to +6.751 |
| C2 only | −0.272 to +1.042 |
| Single window 2–750, ignoring instrument | **+47.74 to +58.12** |
| Condition on the three windows, common physical parameters | −1.15 to +5.66 |
| Condition on the three windows, separate parameters | −3.99 to +7.71 |
| AIA and K-Cor, common shape on 1–5 | **−3.13 to +2.74** |

The verifier constructs two *synthetic witnesses* with the exact reported means, medians, AIA central counts and stated support constraints. At the matched range their differences are −2.293 and +0.412. Treating all three windows as continuous coverage gives +49.75 and +55.34 respectively. Thus the sign ambiguity is real even without rounding. The witnesses test information in the published summaries and are not reconstructions of the individual detections. The fitted pooled exponents are bounded approximately by 1.056–1.099 for this two-sided truncation. Patel et al.'s reported 1.12 uses their own fit. I have not imposed their exponent in the new fits.

Two diagnostics explain the sensitivity.

* Under a fixed \(p=1.12\) density on 2–750, about 30.18% of the mass falls in the two gaps 10–30 and 150–320. The probability of no such detections in 77 independent draws with these cuts fixed in advance would be \(9.72\times10^{-13}\). This is a coverage diagnostic only. The ranges were inferred from the sample, the detections can be related and the study itself notes an SNR gap.
* In AIA, 24 of 36 widths fall in 4–6 Mm. Any decreasing density with uniform completeness on 2–10 puts at most half its mass there, by comparison with 2–4. Maximizing the integrated central probability within each family gives approximately 0.2572 for the power law and 0.2770 for the exponential. The corresponding independent-binomial upper-tail benchmarks are about \(3.0\times10^{-7}\) and \(1.3\times10^{-6}\). Even the better of two fits can be poor. A turnover, threshold or mixture is needed to model that concentration reliably.

## Independent space histogram

Use the *scale-size* proxy \(r\) in Fermo et al. (2011), as reproduced by Ji et al. (2023), Figure 15c. I digitized the histogram rather than the dashed fit. A constant diameter-to-radius conversion cancels on normalizing by the lower endpoint. A spacecraft size estimate is not literally an image average of two axes, so the statistic is analyzed separately, never pooled with the solar detections. In particular I exclude magnetic-flux histograms and counts mixing current sheets with plasmoids.

The verifier uses 500 km bins and two overlapping fivefold ranges in the same normalization \(x=r/r_{\rm min}\). It integrates the densities over the original bins for the multinomial scores.

| \(r\) range, \(10^3\) km | digitized total | \(p\) | normalized \(q\) | \(\Delta\) | adverse-count upper bound |
|---|---:|---:|---:|---:|---:|
|3–15|529|1.515|0.685|−10.767|−6.64|
|3.5–17.5|492|1.788|0.822|−9.951|−4.04|

These are alternative cuts of the same survey. The sign is robust even allowing each count to move by one. Here is the check. Let \(P_i(p),E_i(q)\) be integrated bin probabilities and \(\hat q\) the exponential fit to printed counts \(c_i\). Holding that exponential fixed can only increase an upper bound on the optimized power advantage. For all perturbations \(|\delta_i|\le1\) it suffices to bound
\[
 \sup_{p\ge0}\sum_i[c_i d_i(p)+|d_i(p)|],\qquad
 d_i=\ln[P_i(p)/E_i(\hat q)].
\]
Since \(d_i'\) is a difference of two expectations of \(\ln x\), the Lipschitz constant is at most \(\ln5\sum(c_i+1)\). Add half a grid step times this constant to the largest grid value over \(0\le p\le15\). Above 15, \(E_p\ln x\le1/14\) by comparison with an untruncated exponential in \(\ln x\), and the bin-conditional expectation is at least \(\ln x_i\) for left endpoint \(x_i\). The derivative upper bound \(\sum(c_i+1)/14-\sum(c_i-1)\ln x_i\) is negative in both cases. This also avoids reliance on a particular local optimum for the sign test. All data come from one published graphic. The largest residual relative to the nearest count after vertical tick calibration was 0.201 count or less.

## What sets the shape and its cutoffs?

A general size-space balance for a growing population with positive growth rate \(g(w)\), loss hazard \(\mu(w)\) and source \(s(w)\) is
\[
 \partial_w(gn)+\mu n=s
\]
in steady state. The source may include merger products. Where it is negligible, a survey with effective selection \(S(w)>0\) samples
\[
 n_{\rm obs}(w)\propto \frac{S(w)}{g(w)}
     \exp\left[-\int^w\frac{\mu(v)}{g(v)}\,dv\right].
\]
Consequently the measured negative log slope is
\(w\mu/g+d\ln g/d\ln w-d\ln S/d\ln w\).
With an active distributed source subtract \(ws/(gn)\). A constant slope gives a power law. A slope proportional to \(w\) gives an exponential. A low-size birth or resolution limit and an upper size or residence-time limit must be specified separately. Different exposure times, varying projection and merging can enter a more general response kernel. Pure thinning alone already yields non-identifiability.

To test scale dependence in a controlled family take constant \(g\) and \(\mu/g=\alpha/(w+w_i)+1/w_c\). The first term is a removal probability per logarithmic growth interval softened below \(w_i\), which may track the ion scale. Escape over length \(L_{\rm sys}\) at speed \(v_{\rm out}\) gives \(w_c=gL_{\rm sys}/v_{\rm out}\). Then
\[
 n\propto (w+w_i)^{-\alpha}e^{-w/w_c}.
\]
At \(w\ll w_i\) the effective inverse exponential scale is \(\alpha/w_i+1/w_c\) to first order. The interval \(w_i\ll w\ll w_c\) can support a power law, and at sufficiently large \(w/w_c\) escape dominates. This is a conditional mechanism test, not a measurement of \(d_i\) for any event. It does not assert a universal growth law for MHD or kinetic reconnection.

On the identical interval \(x\in[1,5]\), set \(\alpha=1.5\) and measure \(w_i,w_c\) in lower-cut units. Fit both normalized laws by maximizing their population log scores. For \((w_i,w_c)=(0.01,100)\) the power advantage is \(+0.00940\) per detection. It becomes \(−0.00098\) at \((10,10)\) and \(−0.01853\) at \((10,1)\). Keeping the first physical law fixed but applying \(S=\exp[-2(x-1)]\) alone yields \(−0.00939\). More generally a power law of exponent 1.12 can be converted *exactly* to a truncated exponential of rate 0.65 by detection probability
\[
 S(x)=x^{1.12}e^{-0.65 x}/\max_{1\le t\le5}(t^{1.12}e^{-0.65t}).
\]
The reverse transformation uses the normalized reciprocal. Selection here includes survival or trackability of large features, not just missing small ones. Both functions are positive and bounded by one. This exact construction works for any positive continuous pair of densities on a compact interval. It proves that a fitted shape alone cannot distinguish selection from a change in the growth-to-removal law.

Thus a real preference for the exponential on the stated magnetospheric windows coexists with strong solar pooling bias. The available solar summaries do not require a scale-free intrinsic population. The physical discriminator would be calibrated detection by injected features, unique tracks with controlled residence weighting, and per-event \(w/d_i\), \(w/L_{\rm sys}\), \(g\) and \(v_{\rm out}\). Compare at common dimensionless supports *and* common response, stratifying the reconnection regime. These measurements are needed for unique causal attribution. The observed fivefold range comparison controls dynamic range, without claiming unavailable equality of ion scales, system fractions or sampling geometry.
