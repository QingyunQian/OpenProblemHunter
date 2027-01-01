# PC-5292 · First-shell pair relaxation in a smooth Jagla liquid and a binary Lennard-Jones control

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result**

## What changed in the observable

The question fixes the pair when the measurement starts. The older LDL rows sometimes placed the cutoff near 2.1–2.2 even though the archived distribution at 0.240 has an inner minimum near 1.36. Averages for the larger set of pairs cannot be reweighted to the inner set without the conditional trajectories. The original N = 1000 production generator and those trajectories are unavailable here. I withdraw the earlier inference from those data. Files under data/ supply density targets and historical control statistics only. The source now implements an independent experiment with smaller systems. All numbers below under “New measurements” use that new calculation.

## Protocol

The smooth Jagla interaction is

$$
 U(r)=[r^{-20}+(s_1+s_2)p(1.72-r)-s_2p(3-r)]S(r),\quad
 p(y)=0.04\log(1+\exp(y/0.04)),
$$

where $s_1=4.56/0.72$, $s_2=1/1.28$. The switch is one up to 3.05, then $1-3u^2+2u^3$ for $u=(r-3.05)/0.20$ up to 3.25, then zero. The KA control uses an 80:20 binary mixture with $(\sigma,\epsilon)$ equal to $(1,1),(0.8,1.5),(0.88,0.5)$ for AA, AB and BB. The Lennard-Jones energies are shifted to zero at $2.5\sigma$.

For each archived series label and temperature, states.py supplies one density from the mean of its historical rows, switching to the low-temperature SJ_LLPT file below 0.231. Labels identify the input paths, without certifying phases in this run. Each temperature starts independently. At fixed density and periodic boundaries, SJ uses 216 particles, time step 0.005 and initial temperature 0.55. KA uses 215 particles, step 0.003 and temperature 1.2. With stochastic velocity rescaling, run 2000 hot steps, ramp over 2000, hold for 5000 and measure for 32000 steps. The thermostat time constants are 0.3 in preparation and 0.5 during measurement. Two seeds (813 and 917) are used across the grid. This protocol tests a sequence of states. It does not establish a single equilibrium isobar or a continuous cooling trajectory.

* Estimate $g(r)$ up to normalization from 128 frames by weighting counts by $1/r^2$ in bins of width 0.01. Smooth with weights $6-|j|$ for offsets $-5$ to 5. Locate the minimum in a preselected first trough window, 1.185 to 1.575 for SJ and 1.225 to 1.645 for KA. Flag an interior minimum only if below 96% of the preceding peak searched from 0.955. A missing or shallow minimum is never replaced by the second shell.
* Average $|\sum_j\exp(i\mathbf q\cdot\mathbf r_j)|^2/N$ over 32 frames and periodic reciprocal vectors with $0<|\mathbf n|^2\le100$. Use a Gaussian kernel of width 0.16 in wave number. Select the main first peak on a grid of spacing 0.01 in 3.10–5.65 for SJ or 5.40–8.60 for KA. The windows and smoothing are finite-size choices and could miss a weak feature.
* For each of 40 origins separated by 200 steps select minimum-image pairs strictly below that run's minimum. Keep pair membership fixed, using **unwrapped** displacements after the origin. The angular integral of the phase over directions of $\mathbf q$ is $\frac12\int_{-1}^{1} e^{ixu}du=\sin(x)/x$. Thus the stored functions are the pooled pair-origin averages of

$$
 \operatorname{sinc}\!\left(\frac{q_{\max}}{2}|\Delta\mathbf r_i\pm\Delta\mathbf r_j|\right).
$$

Here sinc is one at zero. Linear interpolation gives the first downward crossing of $1/e$ for each sign. A missing crossing is coded as −1 and excluded from ratios. Origins overlap and should not be counted as independent samples.

## New measurements

|SJ_LLPT target $T$|Density|First minimum, seeds 813 / 917|$q_{\max}$|$\gamma_\tau$, seeds 813 / 917|
|---|---:|---|---|---|
|0.226|0.47636|1.415 / 1.405|4.56 / 4.61|0.76623 / censored|
|0.232|0.45320|1.405 / 1.405|4.51 / 4.56|0.71599 / 0.69527|
|0.234|0.39007|1.405 / 1.385|4.49 / 4.49|0.70397 / 0.71327|
|0.236|0.35012|1.365 / 1.355|4.56 / 4.60|0.70118 / 0.68761|
|0.240|0.33241|1.365 / 1.365|4.62 / 4.62|0.66045 / 0.70716|

For example, at 0.240 the first run gives $(\tau_+,\tau_-)=(5.95072,9.01007)$ and the second $(6.47491,9.15622)$. Although both seeds show a positive 0.232-minus-0.236 contrast, the differences 0.01481 and 0.00765 are small on the scale of the seed spread, and the midpoint ratios need not be monotone. Some SJ_LLPT points at high temperature fail the minimum screen, including 0.290. The new SJ_SUP control at 0.240 has a two-seed range of 0.24846. The new KA mean ratio goes from 0.71482 at 0.700 to 0.59960 at 0.480 and 0.66626 at 0.386, with fluctuations between these points. Two seeds give little information on statistical tails. There is no demonstrated exceptional step compared with the controls.

Each record in replay_curves.txt begins with series, seed, target temperature, density, mean kinetic temperature, cutoff, wave number, pair-origin count, two crossings, ratio, mean global $Q_6$ and trough flag. Following rows give time and both functions. The verifier recomputes every crossing from these rows. A low global orientational order alone cannot exclude local crystallization. Stationarity, size dependence, glass and melting endpoints, finer sampling of the cooling path and resolution of slow or censored decays remain open.

## Historical control check

In the historical SJ_SUP auto-shell data the fitted signed step is −0.0388. The quadratic and step BICs are 22.07 and 10.56 respectively. Thus $\mathrm{BIC}_{quad}-\mathrm{BIC}_{step}=+11.51$ favours a step under that fitting convention. The earlier one-sided comparison accepted large negative steps. The corrected diagnostic uses the magnitude and reports the outcome without requiring a control to pass. The archived KA comparison gives −20.86 and the SJ_SUP outer-shell comparison gives −1.91. These diagnostics apply to the old summaries only.

## Sources

[Pair-relaxation observable](https://arxiv.org/abs/2506.06957) and [two-scale Jagla model](https://arxiv.org/abs/1204.6107). The specific smoothing and fixed-density checks here define the numerical experiment.
