# Matched plasmoid size windows distinguish exponential tails from pooling bias

**Claim:** Partial result. This analysis bounds finite-window power-law versus exponential likelihoods from published solar summaries and width histograms, checks an independent magnetospheric histogram under adverse count perturbations, and establishes a conditional size-space selection degeneracy. It does **not** test with observational data whether sampled size relative to ion ($d_i$) and system ($L_{\rm sys}$) scales, reconnection regime, or instrument selection explains the solar-versus-magnetospheric differences, and the growth/loss model in the final section uses assumed functional forms and parameters rather than fitted data.

## Finding

The large apparent power-law preference of the multi-instrument solar sample is **not identified as an intrinsic size law** from the published summaries and histograms alone; a change of sampling window can account for it. Imposing both the reported solar means/medians and the published width histograms of Patel et al. (2020, Figs. 6 and 7), every compatible width assignment gives a pooled power-versus-exponential log-likelihood advantage above **+48.23** (for the Fig. 7 K-Cor bar sum \(N_{\rm K\text{-}Cor}=25\), total \(N=78\); above **+48.51** for the text count \(N_{\rm K\text{-}Cor}=24\), total \(N=77\)) if the intervening gaps are treated as observable. Conditioning on instrument and comparing the equal fivefold dynamic ranges of AIA and K-Cor gives a score difference in **[−2.95, +1.55]** (exact Fig. 7 \(N_{\rm K\text{-}Cor}=25\); **[−2.95, +1.56]** for \(N_{\rm K\text{-}Cor}=24\)), with explicit histogram-compatible samples attaining both signs (**−2.637** and **+0.891** for \(N_{\rm K\text{-}Cor}=25\); **−2.514** and **+0.713** for \(N_{\rm K\text{-}Cor}=24\)). On two fivefold windows the independent Cluster flux-transfer-event size histogram instead favors an exponential, even under an adverse one-count error in every retained bin. These finite-window results use sizes only. A flux distribution would require a separate conversion and selection model.

In an idealized steady size-space balance with assumed growth and removal parameters, there is an exact degeneracy between growth/removal, available range relative to turnover and escape scales, and size-dependent detection. Below I quantify these bounds and conditional degeneracies and state what additional calibrated measurements would be needed to test physical mechanisms on data.

## Same statistic, controlled windows

The most direct comparison is **within** the single post-CME event of Patel et al. (2020, `arXiv:2010.03326`, A&A 644, A158), Section 3.3.1 and Figures 6–7. Use the average of the two measured axes at first identification in each instrument's field of view. Units are Mm. Extracting the vector bar heights directly from Figures 6 and 7 alongside the text summaries yields the published constraints:

| instrument | text \(n\) | Fig. 6/7 \(n\) | window (Mm) | mean | median | published histogram counts (Figs. 6 and 7) |
|---|---:|---:|---:|---:|---:|---|
| AIA up | 16 | 16 | 4–8 | 5.65 | 5.28 | Fig. 6 (2 Mm bins, 2–10): `[0, 10, 6, 0]` |
| AIA down | 20 | 20 | 2–10 | 5.92 | 5.65 | Fig. 6 (2 Mm bins, 2–10): `[1, 14, 3, 2]` |
| K-Cor | 24 | 25 | 30–150 | 64 | 54 | Fig. 7 (30 Mm bins, 30–150): `[16, 4, 3, 2]` (bar sum 25; text states 24) |
| LASCO/C2 | 17 | 17 | 320–750 | 510 | 456 | Fig. 7 (30 Mm bins, 330–750): `[1, 1, 3, 3, 1, 0, 3, 1, 0, 0, 0, 1, 2, 1]` |

Two minor text-versus-figure discrepancies in Patel et al. are handled explicitly rather than glossed over: (i) Figure 7 shows 16, 4, 3, 2 K-Cor events across `[30,60), [60,90), [90,120), [120,150]` (sum 25), whereas the text reports 24 K-Cor events; we compute primary bounds for the exact Figure 7 counts (\(N_{\rm K\text{-}Cor}=25\), total \(N=78\)) and sensitivity bounds for \(N_{\rm K\text{-}Cor}=24\) (total \(N=77\)) taking the union over removing one event from any of the four K-Cor bins. (ii) In Figure 7 the `[300,330)` LASCO/C2 bin is empty and all 17 C2 bars lie in 330–750 Mm, whereas the text quotes the range as 320–750 Mm; we use the reported 320–750 Mm support window for the C2 truncated densities while imposing the exact Figure 7 bins 330–750 Mm on the sample widths, and also verify a sensitivity variant widening the lowest C2 bin to 320–360 Mm (which changes the C2 upper bound by only +0.007 and the pooled upper bound by +0.009).

Use 2–10 for the combined AIA window. This and K-Cor have *exactly* the same dynamic range, \(x=w/a\in[1,5]\), where \(a\) is the lower window edge. Thus a common slope in \(x\) compares shape with the trivial change of units removed. A common exponential in \(x\) allows its physical scale to follow the window. Also test common physical parameters and separately fitted instrument parameters. The endpoints are analysis cuts from the reported ranges, **not** independently calibrated completeness thresholds. Some structures evolve between fields of view. The likelihood is therefore a descriptive product score for detections, without assuming independent births or interpreting the score as a model probability.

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

### Bounding the likelihood under the summary and histogram constraints

For each sample sort the unknown widths. Window limits, the exact Figures 6–7 bin counts and the reported median give nondecreasing rank bounds \(\ell_i\le w_i\le h_i\). For even \(n\) only require the lower middle order statistic to be at most the upper median bound and the upper middle order statistic to be at least the lower bound. This relaxation can only enlarge the final interval. Roundoff allowances are ±0.005 Mm for the two AIA means and medians, ±0.5 Mm for K-Cor and LASCO/C2. The sums lie in \([T_-,T_+]\) from these means intersected with the rank boxes.

At the minimum feasible total start from all lower bounds and put the remaining mass into the largest ranks first, up to their upper bounds. Every upper tail is then as large as permitted by both its own upper bounds and the remaining lower bounds. The resulting vector majorizes every other feasible vector of that total. Concavity of the logarithm gives a lower bound \(L_-\). At the maximum feasible total the largest log sum \(L_+\) is obtained by clipping a common level into each rank interval, by equal marginal log derivatives on the free ranks. Monotonicity justifies the use of the total endpoints. These arguments also follow by transferring mass between any two unsaturated ranks. Evaluate the power score at \(L_+\) and the exponential score at \(T_-\) to bound \(\Delta\) from below, and reverse endpoints for the upper bound. The enclosure ignores correlation between the two sums and is conservative.

| Solar test | Fig. 6+7 exact (\(N_{\rm K\text{-}Cor}=25\), rounded out) | Text-count union (\(N_{\rm K\text{-}Cor}=24\), rounded out) |
|---|---:|---:|
| AIA only | −0.142 to −0.125 | −0.142 to −0.125 |
| K-Cor only | −2.928 to +5.117 | −3.187 to +5.235 |
| C2 only (330–750 bins; 320–360 sensitivity) | −0.123 to +0.086 (+0.093) | −0.123 to +0.086 (+0.093) |
| Single window 2–750, ignoring instrument | **+48.23 to +55.37** | **+48.51 to +55.94** |
| Condition on the three windows, common physical parameters | −0.72 to +3.82 | −0.86 to +3.71 |
| Condition on the three windows, separate parameters | −3.20 to +5.08 | −3.46 to +5.20 |
| AIA and K-Cor, common shape on 1–5 | **−2.95 to +1.55** | **−2.95 to +1.56** |

Enforcing Figures 6 and 7 tightens every single-instrument and combined interval compared with summary-only bounds (for instance C2 shrinks from \([-0.272,+1.042]\) to \([-0.123,+0.086]\), and matched AIA+K-Cor narrows from \([-3.13,+2.74]\) to \([-2.95,+1.55]\)), while preserving both conclusions: the pooled score stays above **+48.23**, and matched AIA+K-Cor still admits both signs. Without rounding (`tol=0`), the exact Fig. 6+7 matched interval is \([-2.659,+1.194]\) (\(N_{\rm K\text{-}Cor}=25\)) or \([-2.695,+1.229]\) (\(N_{\rm K\text{-}Cor}=24\)).

The verifier constructs explicit *synthetic witnesses* with the exact reported means (`5.65, 5.92, 64, 510`), exact reported medians (`5.28, 5.65, 54, 456`), and every single element lying strictly inside its Figure 6 or Figure 7 histogram bin (verified under both `[a,b)` and `(a,b]` binning conventions):

* **Exponential-favoring witness (\(N_{\rm K\text{-}Cor}=25\), exact Fig. 7 `[16,4,3,2]`):**
  * AIA up (16): \(9\times 5.28,\ 1\times 5.95,\ 6\times 6.155\) (`[0,10,6,0]`)
  * AIA down (20): \(1\times 3.95,\ 10\times 5.65,\ 4\times 5.925,\ 3\times 6.05,\ 2\times 8.05\) (`[1,14,3,2]`)
  * K-Cor (25): \(12\times \frac{629.5}{12},\ 4\times 54,\ 4\times 60.5,\ 3\times 90.5,\ 2\times 120.5\) (`[16,4,3,2]`)
  * C2 (17): \(359, 389, 3\times 419, 3\times 449, 456, 3\times 519, 541, 661, 2\times 691, 721\) (`[1,1,3,3,1,0,3,1,0,0,0,1,2,1]`)
  * Scores: pooled **+48.742**, matched AIA+K-Cor **−2.637**, conditional common **−0.479**, AIA **−0.135**, K-Cor **−2.255**, C2 **−0.093**.
* **Power-favoring witness (\(N_{\rm K\text{-}Cor}=25\), exact Fig. 7 `[16,4,3,2]`):**
  * AIA up (16): \(7\times 4.05,\ 3\times 5.28,\ 1\times 6.46,\ 5\times 7.95\) (`[0,10,6,0]`)
  * AIA down (20): \(1\times 2.05,\ 4\times 4.05,\ 1\times 4.35,\ 5\times 5.65,\ 4\times 5.95,\ 3\times 7.95,\ 2\times 9.95\) (`[1,14,3,2]`)
  * K-Cor (25): \(12\times 30.5,\ 3\times 54,\ 1\times 56.5,\ 4\times 89.5,\ 3\times 119.5,\ 2\times 149.5\) (`[16,4,3,2]`)
  * C2 (17): \(331, 361, 3\times 391, 2\times 421, 445, 456, 3\times 539, 569, 689, 2\times 719, 749\) (`[1,1,3,3,1,0,3,1,0,0,0,1,2,1]`)
  * Scores: pooled **+54.578**, matched AIA+K-Cor **+0.891**, conditional common **+3.217**, AIA **−0.135**, K-Cor **+4.132**, C2 **+0.048**.
* **Text-count sensitivity witnesses (\(N_{\rm K\text{-}Cor}=24\), `[15,4,3,2]`):** replacing K-Cor with \(11\times \frac{565.5}{11}, 4\times 54, 4\times 60.5, 3\times 90.5, 2\times 120.5\) (exp-favoring) and \(11\times 30.5, 4\times 54, 60.5, 87.5, 2\times 89.5, 3\times 119.5, 2\times 149.5\) (pow-favoring) gives pooled **+49.378 / +54.900**, matched AIA+K-Cor **−2.514 / +0.713**, conditional common **−0.476 / +2.921**, and K-Cor **−2.076 / +3.761**.

Thus the sign ambiguity persists even with zero rounding and full Figure 6–7 histogram compliance. The witnesses test information in the published summaries and histograms and are not reconstructions of the individual detections. The fitted pooled exponents are bounded approximately by 1.058–1.087 (\(N=78\); 1.059–1.090 for \(N=77\)) for this two-sided truncation. Patel et al.'s reported 1.12 uses their own fit. I have not imposed their exponent in the new fits.

Two diagnostics explain the sensitivity.

* Under a fixed \(p=1.12\) density on 2–750, about 30.18% of the mass falls in the two gaps 10–30 and 150–320. The probability of no such detections in independent draws with these cuts fixed in advance would be \(6.79\times10^{-13}\) (\(N=78\)) or \(9.72\times10^{-13}\) (\(N=77\)). This is a coverage diagnostic only. The ranges were inferred from the sample, the detections can be related and the study itself notes an SNR gap.
* In AIA, 24 of 36 widths fall in 4–6 Mm. Any decreasing density with uniform completeness on 2–10 puts at most half its mass there, by comparison with 2–4. Maximizing the integrated central probability within each family gives approximately 0.2572 for the power law and 0.2770 for the exponential. The corresponding independent-binomial upper-tail benchmarks are about \(3.0\times10^{-7}\) and \(1.3\times10^{-6}\). Even the better of two fits can be poor. A turnover, threshold or mixture is needed to model that concentration reliably.

## Independent space histogram

Use the *scale-size* proxy \(r\) in Fermo et al. (2011), as reproduced by Ji et al. (2023), Figure 15c. I digitized the histogram rather than the dashed fit. A constant diameter-to-radius conversion cancels on normalizing by the lower endpoint. A spacecraft size estimate is not literally an image average of two axes, so the statistic is analyzed separately, never pooled with the solar detections. In particular I exclude magnetic-flux histograms and counts mixing current sheets with plasmoids.

The verifier uses 500 km bins and two overlapping fivefold ranges in the same normalization \(x=r/r_{\rm min}\). It integrates the densities over the original bins for the multinomial scores.

| \(r\) range, \(10^3\) km | digitized total | \(p\) | normalized \(q\) | \(\Delta\) | adverse-count upper bound |
|---|---:|---:|---:|---:|---:|
| 3–15 | 529 | 1.515 | 0.685 | −10.767 | −6.64 |
| 3.5–17.5 | 492 | 1.788 | 0.822 | −9.951 | −4.04 |

These are alternative cuts of the same survey. The sign is robust even allowing each count to move by one. Here is the check. Let \(P_i(p),E_i(q)\) be integrated bin probabilities and \(\hat q\) the exponential fit to printed counts \(c_i\). Holding that exponential fixed can only increase an upper bound on the optimized power advantage. For all perturbations \(|\delta_i|\le1\) it suffices to bound
\[
 \sup_{p\ge0}\sum_i[c_i d_i(p)+|d_i(p)|],\qquad
 d_i=\ln[P_i(p)/E_i(\hat q)].
\]
Since \(d_i'\) is a difference of two expectations of \(\ln x\), the Lipschitz constant is at most \(\ln5\sum(c_i+1)\). Add half a grid step times this constant to the largest grid value over \(0\le p\le15\). Above 15, \(E_p\ln x\le1/14\) by comparison with an untruncated exponential in \(\ln x\), and the bin-conditional expectation is at least \(\ln x_i\) for left endpoint \(x_i\). The derivative upper bound \(\sum(c_i+1)/14-\sum(c_i-1)\ln x_i\) is negative in both cases. This also avoids reliance on a particular local optimum for the sign test. All data come from one published graphic. The largest residual relative to the nearest count after vertical tick calibration was 0.201 count or less.

## Conditional mechanism model and limits of this partial result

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

To illustrate scale dependence with assumed parameters (not fitted to data), take constant \(g\) and \(\mu/g=\alpha/(w+w_i)+1/w_c\). The first term is a removal probability per logarithmic growth interval softened below \(w_i\), which could track a microscopic scale such as \(d_i\). Escape over length \(L_{\rm sys}\) at speed \(v_{\rm out}\) gives \(w_c=gL_{\rm sys}/v_{\rm out}\). Then
\[
 n\propto (w+w_i)^{-\alpha}e^{-w/w_c}.
\]
At \(w\ll w_i\) the effective inverse exponential scale is \(\alpha/w_i+1/w_c\) to first order. The interval \(w_i\ll w\ll w_c\) can support a power law, and at sufficiently large \(w/w_c\) escape dominates. This is a conditional mechanism illustration with assumed parameters, **not** an observational measurement of \(d_i\), \(L_{\rm sys}\), or reconnection regime for any event.

On the identical interval \(x\in[1,5]\), setting assumed \(\alpha=1.5\) and measuring \(w_i,w_c\) in lower-cut units, maximizing the population log scores gives a power advantage of \(+0.00940\) per detection for \((w_i,w_c)=(0.01,100)\), becoming \(−0.00098\) at \((10,10)\) and \(−0.01853\) at \((10,1)\). Keeping the first latent law fixed but applying \(S=\exp[-2(x-1)]\) alone yields \(−0.00939\). More generally a power law of exponent 1.12 can be converted *exactly* to a truncated exponential of rate 0.65 by detection probability
\[
 S(x)=x^{1.12}e^{-0.65 x}/\max_{1\le t\le5}(t^{1.12}e^{-0.65t}).
\]
The reverse transformation uses the normalized reciprocal. Selection here includes survival or trackability of large features, not just missing small ones. Both functions are positive and bounded by one. This exact construction works for any positive continuous pair of densities on a compact interval and proves that a fitted shape alone cannot distinguish selection from a change in the growth-to-removal law.

### Scope of this partial result

This work establishes (i) tight histogram- and summary-constrained likelihood bounds and explicit witnesses showing that the solar pooling preference (> +48.23) masks matched-window sign ambiguity ([−2.95, +1.55] for exact Fig. 7 \(N_{\rm K\text{-}Cor}=25\)), (ii) a count-perturbation-robust exponential preference on two fivefold windows of the Cluster FTE histogram, and (iii) an exact thinning degeneracy plus a parametric size-balance illustration. It remains a **partial result** on PC-3166 because it does **not** test with observational data whether sampled size relative to ion (\(d_i\)) and system (\(L_{\rm sys}\)) scales, reconnection regime, or instrument selection accounts for the observed solar-versus-magnetospheric differences, and its growth/loss example relies on assumed parameters. Settling the physical cause empirically would require calibrated detection by injected features, unique tracks with controlled residence weighting, and per-event \(w/d_i\), \(w/L_{\rm sys}\), \(g\), and \(v_{\rm out}\) across stratified reconnection regimes.
