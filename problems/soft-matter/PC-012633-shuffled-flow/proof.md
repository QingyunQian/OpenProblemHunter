# Mechanical noise replay captures the shuffled flow curve but misses the thermal exponent contrast

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Matched experiment

I test a concrete, reproducible two-dimensional EPM pair. The answer is **yes** to different effective noise and **no** to a quantitative explanation across both temperatures by unconditional single-site replay. All fitted exponents refer to the window below. The problem leaves the threshold distribution and short-distance elastic prescription free. I specify these and the time discretization explicitly.

Take a periodic square, shear modulus and plastic duration $\tau$ both one. The Fourier propagator is $-4q_x^2q_y^2/(q_x^2+q_y^2)^2$ at nonzero principal grid wavevectors, $-1$ at zero. Divide its real-space inverse by the absolute on-site coefficient so $G_0=-1$. At onset stress $s$, use the field $sG$ translated to the failing cell, or keep its on-site value and uniformly permute the other entries **once per onset**. It then remains fixed throughout the episode.

Set $\Delta t=1/M$. At step start each solid cell with independent uniform threshold on $[.8,1.2]$ and $x=h-|\sigma|$ starts immediately if $x\le0$, otherwise with probability $1-\exp[-\Delta t\exp(-x^{3/2}/T)]$ at positive $T$, zero at $T=0$. Decisions use the pre-step stresses. For ages $a=0,\ldots,M-1$ inject
$$
 (1-e^{-\Delta t})e^{-a\Delta t}sG
$$
along with uniform loading $\dot\gamma\Delta t$ every step. Re-arm with a fresh threshold after $M$ steps, retaining accumulated stress. A cell alone would retain $s/e$ from its original stress. These are piecewise exponential releases. They superpose; a circular buffer removes each field's tail exactly when it expires. Every step checks total stress change against loading plus the row sum times the active release amplitudes.

After 12 strain units discard the transient and record 64 more, for seven rates $.025\,2^{j/2}$, $0\le j\le6$. There are ten independent simulations per combination for each of $L=12,16$ at $M=8$, and eight for $L=12,M=16$. Both temperatures and both kernels are run. At $L=16$ even at the lowest rate the fraction of steps with at least two active cells exceeds .95 in the four ensembles. The output column labelled overlap measures precisely this fraction. This is the continuous-flow regime.

## Noise and an intervention

For every cell record the signed total increment from **all other** cells. Neither self release nor applied strain enters the tape. For each run compute standardized fourth moment, correlation after one plastic time and
$$
 H_{\rm eff}=\tfrac12\,\mathrm{slope}_{\log b}\log
 \left\langle\left(\sum_{t=1}^{bM}(\xi_t-\bar\xi)\right)^2\right\rangle,
 \qquad b=1,2,4,8 .
$$
The average uses sliding windows and sites. This is an effective integrated-noise slope, not an asymptotic Hurst exponent. At $L=16,M=8,\dot\gamma=.05$ the results are

|T|kernel|fourth moment|correlation|$H_{\rm eff}$|
|---:|---|---:|---:|---:|
|0|spatial|5.117|.0951|.665|
|0|permuted|4.591|.0006|.580|
|.025|spatial|4.360|.0230|.608|
|.025|permuted|4.512|.0005|.580|

Each tape drives a fresh **decoupled** site, with independent thresholds and random decisions, unchanged loading, on-site release and refractory rule. Do not remove the tape's mean. Discard the first quarter for replay. A second replay time-permutes each tape, preserving its complete marginal. No exponent or additive offset is supplied to either replay. The true site helped generate the surrounding activity. Its replacement cannot feed back on the tape. This distinction tests whether the marginal path law alone suffices for that decoupling.

## Exponent test

For each pooled stress curve fit $\Sigma_c+A\dot\gamma^n$ by least squares in stress, profiling the intercept and slope by maximizing squared correlation with $\dot\gamma^n$ for $.001<n<2$. The data have positive trend. For the difference $g=n_{\rm permuted}-n_{\rm spatial}$ and the discrepancy $g_{\rm replay}-g_{\rm measured}$ use a delete-one-run-index jackknife, deleting the same index throughout and refitting. Individual cells are not independent replicas.

|$L,M,T$|measured $g$|replay $g$|time-permuted $g$|replay discrepancy ± one SE|
|---|---:|---:|---:|---:|
|12,8,0|.0673|.0782|−.0249|.0109 ± .0455|
|16,8,0|.1113|.1432|−.0685|.0319 ± .0643|
|12,16,0|.1489|.0261|.0177|−.1228 ± .1023|
|12,8,.025|.0843|−.0051|−.0200|−.0894 ± .0374|
|16,8,.025|.0937|.0116|−.0263|−.0821 ± .0242|
|12,16,.025|.0651|.0042|.0192|−.0609 ± .0275|

At $L=16,M=8,T=.025$ the actual two slopes are .3263 and .4200. Replay gives .4086 and .4202. At rate .05 the spatial stress changes from .67315 to .57216 while the shuffled stress changes only from .57065 to .56967. Thus there is a failure at the level of the raw curve as well as of its shape. All three thermal comparisons miss most of the positive contrast, with discrepancies exceeding two estimated SEs. The athermal slope discrepancy alone is inconclusive. Removing time order performs poorly even there at the larger size.

## Interpretation and limitations

The measured path statistics differ despite matching the one-event field histogram. A site with spatial neighbours can be correlated with its future incoming increments through those neighbours. The observed failure motivates conditional noise or retarded feedback, but the comparison does not identify a unique closure. These data answer the finite-window fitted-exponent question for the specified discretizations. They do not establish a thermodynamic or zero-rate exponent, rule out a more general single-site description, or replicate a particular finite-element solver. The run lengths, sizes and time-step comparison are explicit so these effects can be revisited. See [all rates and uncertainty output](checks.md).
