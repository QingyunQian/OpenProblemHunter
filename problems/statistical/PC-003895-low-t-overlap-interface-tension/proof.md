# PC-3895 · Overlap barrier drift, a failure of the disorder inversion and a conditional coupling bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result**

## 1. Which barrier can the data support?

Use density one and the original bias $-N\epsilon Q$. At a given reference, integrate the tabulated derivative of the restrained potential per particle with a shape-preserving piecewise cubic interpolant. Subtract $\epsilon Q$ and look for equal well depths. For the comparison at $T=0.06$, minimize on $Q\leq 0.25$ and $Q\geq 0.58$, find the intervening maximum, subtract the average of the two minima and multiply by $N/(2L_xL_y)$. The code searches for a crossing around the fluctuation peak and retains that peak when the crossing is unbracketed. This defines a reproducible **apparent** barrier. Its interpretation as an interfacial tension would additionally require equilibrated windows and references, slab geometry and controlled size dependence.

The [source study](https://arxiv.org/abs/2105.08946) motivates a displacement and start-dependence check. I grouped the rows of each file under data/clean_runs by the restraint target Qref, averaged msd_prod over samples at fixed target, and took the largest such mean in each file. The largest over all 27 files is 2.382732. Even that falls short of 10. At $T=0.06$ the mean for targets up to 0.4 is only 0.0876 to 0.1110 across these files. There is no demonstration of agreement from two distinct starts. The extra reference loop in the engine tests a displacement of 0.5 with a finite cap. Its former comment was wrong. The actual reference trajectories would need their own displacement and stationarity checks.

For $N=343$, $T=T_0=0.06$, restrict both files to sample indices 0 and 1. The energy column is averaged over targets at most 0.10. The barrier is averaged after constructing it separately for each sample.

|Preparation|Low-overlap energy per particle|Apparent barrier per two areas|
|---|---:|---:|
|Original|0.2774915|0.0109893|
|Longer|0.2735076|0.0126392|

In the low-overlap, negligible-bias limit one expects the energy to approach that of the equilibrium reference ensemble at the same temperature. The earlier reference estimate 0.2747 lies between these values and itself lacks an equilibrium certificate. Even if it were exact, conditioning and finite bias could affect the comparison. The shift of about 15% in the barrier is a direct protocol sensitivity. Two sample indices cannot quantify the systematic error. No state point is retained for an equilibrium extrapolation.

## 2. Why the earlier inversion cannot test the threshold

Let $s_i=\pm1$, let $\ell$ be the cell side, and write $h$ for the field standard deviation and $J$ for a ferromagnetic bond energy. With $x=h/J$, assuming $\Upsilon=2Jf(x)/\ell^2$ and inserting the old fit gives

$$
 R=\frac{2h}{\Upsilon\ell^2}=\frac{x}{f(x)},\qquad
 f(x)=[1-(x/2.27205)^{3.514}]^{1.242}.
$$

On the fitted interval $0\le x<2.27205$, $f$ is positive and decreasing. The derivative of $x/f$ is $(f-x f')/f^2>0$. The image is the entire nonnegative half-line since $f$ tends to zero at the right endpoint. Consequently every finite positive input yields a subthreshold answer. Even $R=8,100,1000$ give $x=2.02645,2.24115,2.26724$. Simply setting $f=1$ would give $x=R$, which depends strongly on the chosen area and ignores disorder renormalization. Neither calculation identifies the coupling. I withdraw the assumed ratio of critical temperatures and all numerical estimates of $J$ and $h/J$ for the liquid.

## 3. A conditional bound independent of the tension fit

Assume an exact simple cubic nearest-neighbour model with six neighbours, Hamiltonian $-J\sum_{\langle ij\rangle}s_i s_j-\sum_i h_i s_i$, Boltzmann constant one, and the same $J$ and cell definition at the endpoint and at low temperature. No independence of fields is needed for this step. Fix the fields and couple two heat-bath updates with the same uniform variate. Changing a single neighbour changes the probability of plus by at most

$$
 \sup_u \frac{\tanh(u+J/T)-\tanh(u-J/T)}2=\tanh(J/T)
$$

because the denominator of the hyperbolic difference is minimized at $u=0$. For several differing neighbours telescope this bound. In a stationary coupling in a finite box with opposite boundaries, each interior disagreement probability is at most $\tanh(J/T)$ times the sum of its neighbouring probabilities. Such a coupling exists by taking time averages of the joint finite-state random-scan chain. Its marginals are the finite-volume Gibbs measures. Iterating to distance $r$ from the boundary gives an upper bound $[6\tanh(J/T)]^r$. The argument works for arbitrary boundary pairs and extends to any fixed local set by a union bound. Thus coexistence arbitrarily close below the endpoint requires

$$
 J\ge T_c\,\operatorname{atanh}(1/6).
$$

At $T_c=0.17$ this gives 0.0286001. In that model an independent upper bound $h<0.0657803$ would suffice to imply $h/J<2.3$ at this nominal endpoint. With uncertain $T_c$, use a lower bound on it. A temperature-dependent coupling would require a separate relation to its low-temperature value.

For illustration only, if independent cell fields shift the two uniform phases and the overlap contrast is $\Delta Q$, then balancing the total bias against $2\sum_i h_i$ would give $h=\ell^{3/2}\Delta Q\sqrt{N\operatorname{Var}\epsilon}/2$. This follows by equating variances with $N/\ell^3$ cells. The unverified inputs 0.715 and 0.1322 for the last two factors yield 0.04726 at $\ell=1$ and 0.14589 at $\ell=2.12$. Correlated fields would instead probe a sum of covariances. Neither cell length nor these inputs have an independent calibration. The conditional criterion therefore gives no verdict for the actual liquid.

## References

[Coupled liquids and the overlap potential](https://arxiv.org/abs/2105.08946) and [random-field criticality](https://arxiv.org/abs/2004.10555). The numerical threshold near 2.3 is the benchmark in the question. The fit above is examined solely as the former inference rule.
