# PC-5445 · Contact-density calibration, large-$N$ convergence checks, and calibrated Gaussian controls for finite-time cage selection

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5445) · [Revision 1 review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12111#issuecomment-8175911124) · [Revision 2 review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12111#issuecomment-8192453400) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/9a99dee82c02650afaacb09defec6f4ef0933177/problems/statistical/PC-005445-cage-susceptibility)

## Target and protocol

The finite-$d$ question calls for an estimation protocol for the caging susceptibility ratio $\widehat\chi_4/\widehat\Delta^2$ near dynamical arrest. At finite time the quantity is operational and depends on how escape is handled. I report both the literal all-tag statistic ($R=\infty$) and fully specified common-window in-cage statistics ($R=1,2$), including between-cage variation. I do not extrapolate either to an infinite-time plateau.

## A sequence at fixed local density

In a finite planted box distinguish the nominal reduced density $\widehat\varphi_{\rm nom}=NV_d/(d L^d)$ from the contact value $\widehat\varphi_{\rm loc}=(N-1)V_d/[d(L^d-V_d)]$. Here $V_d=\pi^{d/2}/\Gamma(1+d/2)$ is the unit-radius ball volume. The allowed volume for each independent shifted relative vector excludes a unit ball, so $\widehat\varphi_{\rm loc}$ governs the mean number of neighbours in an infinitesimal contact shell. Set
$$
 L^d=V_d\left(1+\frac{N-1}{5.10d}\right),\qquad
 \widehat\varphi_{\rm nom}=\frac{5.10N}{N-1+5.10d}.
$$
This keeps the local contact density exactly $5.10$ at every $(d,N)$ while $\widehat\varphi_{\rm nom}\to 5.10$ as $N\to\infty$ (for example, in $d=3$, $\widehat\varphi_{\rm nom}$ progresses from $4.7465$ at $N=192$ to $5.0068$ at $N=768$, $5.0530$ at $N=1536$, and $5.0764$ at $N=3072$). This removes contact-density drift without assuming that all other finite-size effects disappear.

Each box side exceeds two. Draw uniform particle positions and uniform independent pair shifts conditioned on no overlap. Equivalently, plant the relative shifted vectors independently uniformly on the minimum-image cube outside the unit ball and store antisymmetric copies. Conditional on any initial coordinates, translating each independent shift preserves uniform measure and the acceptance volume is independent of the coordinates, sampling the planted joint equilibrium law.

Hold shifts fixed. A sweep is $N$ random-with-replacement attempts at a uniformly chosen particle and axis, proposing a uniform displacement in $[-0.7/d,0.7/d]$ and rejecting on any overlap. The symmetric hard-sphere Metropolis step preserves conditional equilibrium. Track unwrapped displacements relative to the centre of mass so rigid drift is excluded. To reach $N=1536$ and $N=3072$, `mk.cpp` uses an exact symmetric per-particle Verlet candidate list with skin $r_{\rm skin}=\min(0.25,\,0.30\,(L/2-1-0.7/d))$ and cutoff $r_{\rm list}=1+0.7/d+3r_{\rm skin}$ whenever $L/2-(1+0.7/d)>0.35$ (and checks all pairs otherwise); every pair distance $N(N-1)/2$ is still verified independently at all six checkpoints (`assert(r >= 1.0 - 1e-10)`). This Verlet implementation reproduces all 120 boxes of the 7 prior datasets (`Y3_192` through `Y5_384`, `Y4_768`) and all 6 checkpoints of `d=3, N=768` box 0 bit-for-bit (`0.0` maximum absolute difference) relative to the earlier all-pairs loop.

Take $Y=d|r|^2$ at sweep counts $160,320,640,1280,2560,5120$. For each tag set $I_R=1$ if all six observations satisfy $Y<R$, with $R\in\{1,2,\infty\}$. Common-window selection keeps the same tag set at $t=2560$ and $t=5120$, can miss departures followed by return, and suppresses valid large cages. Accordingly, the retention probability and unfiltered statistic are reported alongside the $R=1$ and $R=2$ statistics.

## Bias and uncertainty

In box $b$ record the three per-tag means of $(I_R,I_RY,I_RY^2)$ as $Z_b$. Tags within a box need not be independent. With $B$ independent boxes, let $m=B^{-1}\sum_{b=1}^B Z_b$ and compute
$$
 \Delta_R=m_1/m_0,\qquad F(m)=d\left(\frac{m_0m_2}{m_1^2}-1\right).
$$
This is $d$ times the variance of the pooled selected displacement distribution divided by its squared mean, preserving both within-cage and between-cage fluctuations. For $R=\infty$ the three means reduce to $1$ and the ordinary first two moments.

For smooth moment functionals the leading plug-in bias is $\mathrm{tr}(F''(\mu)\mathrm{Cov}(Z_b))/(2B)$. Recomputing with box $b$ omitted gives the jackknife bias-corrected estimate $B F(m)-(B-1)\overline{F_{-b}}$ and the box-jackknife standard error $\sqrt{B-1}\,\mathrm{std}(F_{-b})$ (where $\mathrm{std}$ uses denominator $B$). The jackknife removes leading $O(1/B)$ finite-sample ratio bias, not selection bias. Resampling whole boxes $1999$ times gives nominal percentile 95% intervals for the plug-in ratio. Independent half-batch ratios for the unfiltered estimator are also printed in `verification_output.txt`.

## Independent check of contact geometry

For a trial axial displacement of magnitude $h$ define
$$
 D_d(h)=I_{\min(1,h^2/4)}\!\left(\frac{1}{2},\frac{d+1}{2}\right),\qquad
 f(h)=D_d(h)-[1-D_d(L-h)],
$$
where $I$ is the regularized incomplete beta function. The newly excluded volume per neighbour is $V_d f(h)$ (subtracting the axial periodic-image overlap at distance $L-h$). Independence under the planted equilibrium joint law and stationarity of the Metropolis chain give the exact mean acceptance rate
$$
 p_{\rm acc}(d,N)=\int_0^1 \left[1-\frac{5.10d}{N-1} f(0.7z/d)\right]^{N-1} dz.
$$
Every one of the 12 simulated `(d, N)` cells passes `abs(acc.mean() - predicted) < 0.004`. For the new large-$N$ cells: at `(3, 768)`, expected $0.347967$ vs observed $0.347811\pm 0.001159$; at `(3, 1536)`, expected $0.348089$ vs observed $0.347743\pm 0.000538$; at `(3, 3072)`, expected $0.348150$ vs observed $0.347759\pm 0.000695$; at `(4, 1536)`, expected $0.314232$ vs observed $0.314777\pm 0.001005$; at `(5, 768)`, expected $0.288242$ vs observed $0.288782\pm 0.001016$.

## Finite-size convergence across $d=3,4,5$ (up to $N=3072$ in $d=3$)

The table reports the 5120-sweep statistics across all 12 `(d, N)` cells. Ratios use the box jackknife correction; standard errors are box-jackknife SEs; 95% intervals are nominal box-bootstrap percentile intervals for the $R=1$ plug-in ratio.

|$d$|$N$|$B$|$\widehat\varphi_{\rm nom}$|$R=1$ keep|$R=1$ mean $\pm$ SE|$R=1$ jack ratio $\pm$ SE|$R=1$ 95% CI|$R=2$ jack ratio $\pm$ SE|raw ($R=\infty$) jack ratio $\pm$ SE|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|3|192|20|4.7465|0.7914|0.2608 $\pm$ 0.0044|2.078 $\pm$ 0.049|1.984–2.166|3.086 $\pm$ 0.077|4.919 $\pm$ 0.401|
|3|384|16|4.9169|0.7993|0.2809 $\pm$ 0.0031|1.941 $\pm$ 0.028|1.889–1.996|2.664 $\pm$ 0.039|4.871 $\pm$ 0.214|
|3|768|20|5.0068|0.7814|0.2818 $\pm$ 0.0030|1.868 $\pm$ 0.020|1.830–1.906|2.683 $\pm$ 0.037|5.149 $\pm$ 0.186|
|3|1536|16|5.0530|0.7750|0.2816 $\pm$ 0.0024|1.909 $\pm$ 0.026|1.857–1.959|2.749 $\pm$ 0.037|5.294 $\pm$ 0.267|
|3|3072|12|5.0764|0.7793|0.2793 $\pm$ 0.0019|1.905 $\pm$ 0.015|1.874–1.933|2.778 $\pm$ 0.017|5.304 $\pm$ 0.195|
|4|192|20|4.6320|0.8333|0.3056 $\pm$ 0.0051|2.005 $\pm$ 0.054|1.900–2.104|2.948 $\pm$ 0.106|4.715 $\pm$ 0.289|
|4|384|16|4.8547|0.8187|0.3133 $\pm$ 0.0045|1.969 $\pm$ 0.035|1.902–2.034|3.042 $\pm$ 0.058|4.652 $\pm$ 0.248|
|4|768|12|4.9743|0.8275|0.3185 $\pm$ 0.0036|2.013 $\pm$ 0.033|1.952–2.074|2.912 $\pm$ 0.055|4.679 $\pm$ 0.099|
|4|1536|12|5.0364|0.8185|0.3214 $\pm$ 0.0025|1.964 $\pm$ 0.020|1.927–1.999|2.909 $\pm$ 0.028|4.465 $\pm$ 0.107|
|5|192|20|4.5229|0.8500|0.3466 $\pm$ 0.0060|2.106 $\pm$ 0.039|2.027–2.179|3.072 $\pm$ 0.064|4.714 $\pm$ 0.320|
|5|384|16|4.7941|0.8657|0.3415 $\pm$ 0.0039|2.116 $\pm$ 0.038|2.044–2.185|3.067 $\pm$ 0.060|3.986 $\pm$ 0.159|
|5|768|12|4.9423|0.8658|0.3414 $\pm$ 0.0027|2.076 $\pm$ 0.030|2.022–2.133|3.025 $\pm$ 0.062|4.174 $\pm$ 0.183|

### Doubling changes in $N$

Combining independent box-jackknife SEs in quadrature (`control.py`, Part 1):

* **$d=3$ (now carried to $N=3072$, matching the $N=3000$ scale of [Appendix A of arXiv:2312.07643](https://arxiv.org/pdf/2312.07643#page=7)):**
  * $192\to 384$: $R=1$ mean rises $+0.02017\pm 0.00537$ ($z=+3.75$), $R=1$ jackknife ratio drops $-0.1369\pm 0.0564$ ($z=-2.43$), and $R=2$ drops $-0.4222\pm 0.0865$ ($z=-4.88$). Clearly unconverged at $N=192$.
  * $384\to 768$: $R=1$ mean is already flat ($+0.00088\pm 0.00432$, $z=+0.20$) and $R=2$ is flat ($+0.0190\pm 0.0541$, $z=+0.35$), while $R=1$ jackknife ratio drops further by $-0.0729\pm 0.0345$ ($z=-2.12$) to $1.868\pm 0.020$ ($B=20$; the first 10 boxes give $1.867\pm 0.034$, reproducing the reviewer's 10-box run of $1.87\pm 0.03$).
  * $768\to 1536$: $R=1$ mean changes by $-0.00022\pm 0.00383$ ($z=-0.06$), $R=1$ ratio rebounds slightly by $+0.0413\pm 0.0329$ ($z=+1.25$) to $1.909\pm 0.026$, $R=2$ changes by $+0.0664\pm 0.0520$ ($z=+1.28$), and raw changes by $+0.145\pm 0.325$ ($z=+0.45$).
  * $1536\to 3072$: all observables are statistically flat: $R=1$ mean $-0.00226\pm 0.00307$ ($z=-0.74$), $R=1$ ratio $-0.0036\pm 0.0303$ ($z=-0.12$, landing at $1.905\pm 0.015$), $R=2$ ratio $+0.0286\pm 0.0404$ ($z=+0.71$, landing at $2.778\pm 0.017$), and raw ratio $+0.010\pm 0.330$ ($z=+0.03$, landing at $5.304\pm 0.195$). Thus the $d=3$ finite-size drift seen at $N=192$–$384$ has stabilized by $N=1536$–$3072$ within $\sim 1\%$–$1.5\%$ sampling uncertainty.
* **$d=4$:** $192\to 384$, $384\to 768$, and $768\to 1536$ show $R=1$ jackknife ratio changes of $-0.0363\pm 0.0645$, $+0.0449\pm 0.0477$, and $-0.0496\pm 0.0383$ ($z=-0.56,+0.94,-1.30$); $R=2$ changes at $768\to 1536$ by $-0.0031\pm 0.0621$ ($z=-0.05$) and raw ratio by $-0.214\pm 0.146$ ($z=-1.46$). At $N=1536$, $R=1$ is $1.964\pm 0.020$.
* **$d=5$:** $192\to 384$ and $384\to 768$ show $R=1$ ratio changes of $+0.0095\pm 0.0549$ ($z=+0.17$) and $-0.0395\pm 0.0485$ ($z=-0.81$), with $R=1$ mean changing by only $-0.00007\pm 0.00474$ ($z=-0.01$) from $384$ to $768$.

### Cross-dimension differences at matched $N$ and at largest $N$

Using jackknife ratios at $t=5120$ (`control.py`, Part 2):

|Comparison|$R=1$ diff $\pm$ SE ($z$)|$R=2$ diff $\pm$ SE ($z$)|raw ($R=\infty$) diff $\pm$ SE ($z$)|
|---|---:|---:|---:|
|$N=192$ ($d=3$ minus $d=4$)|$+0.073\pm 0.073$ ($+0.99$)|$+0.138\pm 0.131$ ($+1.05$)|$+0.204\pm 0.494$ ($+0.41$)|
|$N=384$ ($d=3$ minus $d=4$)|$-0.028\pm 0.044$ ($-0.63$)|$-0.378\pm 0.070$ ($-5.38$)|$+0.219\pm 0.327$ ($+0.67$)|
|$N=768$ ($d=3$ minus $d=4$)|$-0.146\pm 0.039$ ($-3.78$)|$-0.229\pm 0.066$ ($-3.44$)|$+0.470\pm 0.210$ ($+2.23$)|
|$N=1536$ ($d=3$ minus $d=4$)|$-0.055\pm 0.033$ ($-1.68$)|$-0.159\pm 0.046$ ($-3.43$)|$+0.829\pm 0.287$ ($+2.88$)|
|Largest $N$ ($d=3@3072$ minus $d=4@1536$)|$-0.058\pm 0.025$ ($-2.34$)|$-0.130\pm 0.033$ ($-3.94$)|$+0.839\pm 0.222$ ($+3.77$)|
|Largest $N$ ($d=5@768$ minus $d=4@1536$)|$+0.112\pm 0.036$ ($+3.16$)|$+0.116\pm 0.068$ ($+1.71$)|$-0.292\pm 0.212$ ($-1.37$)|
|Largest $N$ ($d=5@768$ minus $d=3@3072$)|$+0.171\pm 0.033$ ($+5.11$)|$+0.247\pm 0.064$ ($+3.84$)|$-1.130\pm 0.267$ ($-4.23$)|

The small-box sign reversal noted in review is confirmed and resolved: at $N=192$ the unconverged $d=3$ cell makes $d=3$ minus $d=4$ positive ($+0.073\pm 0.073$), whereas at $N=768$ it is $-0.146\pm 0.039$, and at $N=1536$–$3072$ it settles to $-0.055\pm 0.033$ (matched $N=1536$) and $-0.058\pm 0.025$ ($d=3@3072$ vs $d=4@1536$). At the largest system sizes ($d=3@3072$, $d=4@1536$, $d=5@768$), the $R=1$ and $R=2$ ratios increase monotonically with $d$ ($d=5$ minus $d=3$: $+0.171\pm 0.033$ at $R=1$, $+0.247\pm 0.064$ at $R=2$), whereas the unfiltered ($R=\infty$) ratio decreases strongly with $d$ ($d=5$ minus $d=3$: $-1.130\pm 0.267$).

### Finite-lag drift remains visible at the largest sizes

Paired box-deletion growth between $t=2560$ and $t=5120$ on the identical selected tag sets confirms that the system has not reached an unconditioned infinite-time plateau at 5120 sweeps even at the largest $N$:
* At $(3, 3072)$: raw mean grows by $+6.34\pm 0.96\%$ (raw ratio $+11.20\pm 4.56\%$); $R=1$ mean grows by $+3.24\pm 1.00\%$ while its ratio changes by $-1.45\pm 1.14\%$.
* At $(4, 1536)$: raw mean grows by $+10.22\pm 1.47\%$ (raw ratio $+7.67\pm 3.52\%$); $R=1$ mean grows by $+7.10\pm 1.40\%$ while its ratio falls by $-3.76\pm 1.60\%$.
* At $(5, 768)$: raw mean grows by $+12.09\pm 1.30\%$ (raw ratio $+12.78\pm 6.20\%$); $R=1$ mean grows by $+8.43\pm 1.62\%$ while its ratio falls by $-6.85\pm 1.57\%$.

## Calibrated nonescaping Gaussian cage negative controls

As a negative control with **no escapes**, draw a reference position $x_0$ and six independent checkpoint positions $x_1,\dots,x_6$ from a single isotropic $d$-dimensional Gaussian cage, $x_k\sim \mathcal{N}(0,\sigma^2 I_d)$ with $\sigma^2=\mu/(2d)$. Then each marginal squared displacement $Y_k=|x_k-x_0|^2\sim (\mu/d)\chi_d^2$ has unconditioned mean $\mathbb{E}[Y_k]=\mu$ (corresponding to physical per-coordinate displacement variance $\sigma_r^2=\mu/d^2$ for $Y=d|r|^2$) and exact unconditioned susceptibility ratio $d\,\mathrm{Var}(Y_k)/\mathbb{E}[Y_k]^2=2$ in every dimension $d$. This is a no-escape calibration benchmark, not the interacting mean-field prediction at $\widehat\varphi=5.10$.

At a single checkpoint with cap $Y<R$, truncated gamma moments give the exact ratio
$$
 d\left[\left(1+\frac{2}{d}\right)\frac{P_0 P_2}{P_1^2}-1\right],\qquad
 P_j=\frac{\gamma(d/2+j,\,Rd/(2\mu))}{\Gamma(d/2+j)}.
$$
For the six-checkpoint rule $\max_{1\le k\le 6} Y_k<R$ sharing a common reference $x_0$, conditioning on $t=|x_0|^2/(2\sigma^2)\sim\mathrm{Gamma}(d/2,1)$ makes $W_k=Y_k/\sigma^2$ conditionally i.i.d. noncentral $\chi^2_d(2t)$, whose truncated moments are exact Poisson mixtures of incomplete gamma functions. One-dimensional quadrature (`control.py`, `six_check_exact`) evaluates the six-checkpoint retention, selected mean, and ratio to machine accuracy and solves for the unique unconditioned scale $\mu(d)$ whose six-checkpoint $R=1$ selected mean equals any empirical target $\Delta_{R=1}(d,N)$. Every calibration is independently cross-checked by Monte Carlo (30 batches of 20000 tags; all pass within sampling SE).

|Calibration (true unselected ratio $=2.0000$)|Solved $\mu(d)$ ($d=3,4,5$)|Exact 6-check $R=1$ ratio ($d=3,4,5$)|$R=1$ bias relative to $2$ ($d=3,4,5$)|$d=3$ minus $d=4$|$d=5$ minus $d=3$|Exact 6-check $R=2$ ($d=3,4,5$)|
|---|---|---|---|---:|---:|---|
|Fixed $\mu=0.42$ across all $d$|0.4200, 0.4200, 0.4200|1.4654, 1.5367, 1.5996|$-0.535,-0.463,-0.400$|$-0.0712$|$+0.1341$|1.882, 1.949, 1.980|
|Matched $R=1$ selected mean at $N=192$ (`0.261, 0.306, 0.347`)|0.2829, 0.3298, 0.3746|1.7139, 1.7078, 1.6882|$-0.286,-0.292,-0.312$|$+0.0061$|$-0.0258$|1.987, 1.991, 1.992|
|Matched $R=1$ selected mean at $N=384$ (`0.281, 0.313, 0.341`)|0.3157, 0.3417, 0.3668|1.6436, 1.6828, 1.7042|$-0.356,-0.317,-0.296$|$-0.0392$|$+0.0606$|1.972, 1.988, 1.994|
|Matched $R=1$ selected mean at $N=768$ (`0.282, 0.318, 0.341`)|0.3173, 0.3500, 0.3666|1.6405, 1.6656, 1.7045|$-0.360,-0.334,-0.296$|$-0.0252$|$+0.0640$|1.971, 1.985, 1.994|
|Matched $R=1$ selected mean at largest $N$ (`0.279, 0.321, 0.341`)|0.3129, 0.3549, 0.3666|1.6493, 1.6558, 1.7045|$-0.351,-0.344,-0.296$|$-0.0065$|$+0.0552$|1.974, 1.984, 1.994|
|Matched raw ($R=\infty$) mean at largest $N$ (`0.434, 0.445, 0.431`)|0.4337, 0.4446, 0.4306|1.4464, 1.4974, 1.5803|$-0.554,-0.503,-0.420$|$-0.0510$|$+0.1338$|1.867, 1.930, 1.975|

Two conclusions follow cleanly:
1. **Universal downward truncation bias:** In every calibration, applying the six-checkpoint $R=1$ rule to a strictly nonescaping Gaussian cage suppresses the ratio by $-0.29$ to $-0.55$ (14%–28%) below its true value $2$.
2. **Calibration-dependent $d$-trend:** Both the magnitude and the sign of the cutoff's induced $d$-trend depend on how the per-dimension scale $\mu(d)$ is calibrated. Fixing $\mu=0.42$ across $d$ yields an upward trend ($d=5$ minus $d=3$ of $+0.134$) solely because $\chi_d^2/d$ concentrates around $1$ as $d$ grows. Matching the control's selected mean to the empirical MK data introduces a competing effect because $\Delta_{R=1}$ increases with $d$: at $N=192$ that increase slightly overcompensates concentration and reverses the sign ($1.714, 1.708, 1.688$; $d=5$ minus $d=3$ of $-0.026$), whereas at $N=384$, $N=768$, and largest $N$ (`3072, 1536, 768`) it yields a smaller upward trend ($+0.061$, $+0.064$, and $+0.055$, with $d=3$ and $d=4$ nearly equal at largest $N$: $1.649$ vs $1.656$). Matching the largest-$N$ raw means gives $+0.134$. Thus the fixed-$\mu$ trend overstates the cutoff-induced $d$-dependence relative to selected-mean-matched controls, while the large downward bias of $R=1$ remains under every calibration.

The included arrays `Yd_N.npy` use axes `(box, lag, quantity)`, with cumulative acceptance in column zero followed by the tagged $Y$ values. Run `python3 -B verify.py --simulate` to recompute all trajectories from `mk.cpp`.

## Scope of the conclusion

Partial result (finite-time estimator diagnostics only). The fixed-contact-density sequence up to $N=3072$ ($d=3$), $N=1536$ ($d=4$), and $N=768$ ($d=5$), together with the transport-independent acceptance formula, establishes finite-$N$ stability at $t=5120$ and resolves the small-box $d=3$ sign reversal. At the same time, finite-lag drift at $t=2560\to 5120$ persists, the $R=1,2$ and unfiltered $R=\infty$ estimators yield opposite $d$-trends at large $N$, and the calibrated Gaussian controls show substantial downward bias from $R=1$ truncation whose $d$-trend magnitude and sign depend on calibration. These diagnostics do not certify a converged infinite-time caging plateau, select an unbiased escape rule, or establish a quantitative comparison to the interacting mean-field prediction.

[Sources and reproduction](README.md)
