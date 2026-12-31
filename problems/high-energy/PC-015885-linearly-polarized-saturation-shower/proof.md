# PC-15885 · Full-grid polarization comparisons and an infrared obstruction to windowed matching

**Partial result.** Finite-cutoff phenomenological evolution. I retain a conditional branching representation, without claiming a QCD shower derivation, Monte Carlo precision or a continuum tail prediction.

The earlier six-point metric omitted three momentum ratios and a matching window broke real-virtual cancellation. The following gives all points and the flow equations.

## Model and initial data

Let $q=|\mathbf k+\boldsymbol\ell|$, $a=\cos^p(\phi_q-\phi_k)$, and $R_a f=(A/\pi)\int d^2\ell\,a f(q)/\ell^2$ for $\mu\le\ell\le30$ GeV, discarding q outside [.25,60] GeV. Set $R=R_1$ (unit weight), $A=.15$, $\mu=.10$ GeV, $L=\log(k^2/\mu^2)$. With phenomenological local depletion γ the equations are
$$
N'=RN-A(L+N)N,\qquad H'=R_aH+(R-R_a)N-A[L+(1+\gamma)N]H.
$$
At rapidity zero set $m=.24$ GeV, $s=mr$, $G=(1-sK_1(s))/(2m^2)$ in units with initial scale squared one. Integrate $r(1-e^{-G})/(4G)$ times $(2K_0(s)-sK_1(s))J_0(kr)$ for N and $sK_1(s)J_2(kr)$ for H over positive r, with the numerical large-r truncation in mv_ww_exact_pd. The PDE uses 320 log momenta and 300 rapidity intervals to η=6.

## What a branching algorithm represents

Conditional on the deterministic N trajectory the two-component system is linear with nonnegative real-emission matrix B (on the grid for even p) and diagonal loss V. At node i and rapidity t the solution equals the initial value times $\exp[-\int_0^t V_i]$ plus the integral from 0 to t of $\exp[-\int_s^t V_i]\sum_j B_{ij}u_j(s)\,ds$. Iterate this identity. A backward jump process with rates $B_{ij}$ including self events samples this expansion if each residence interval carries the factor $\exp\int(\sum_j B_{ij}-V_i)$ and the terminal weight is the initial value. The waiting-time factor cancels the added row sum. On a finite grid the ordered n-fold integrals are bounded by a common constant times $(t\|B\|_\infty)^n/n!$ for bounded N. This proves the conditional representation only, and leaves generation of N as an input task.

For $D=N-H$ one gets $D'=R_aD-A(L+N)D+A\gamma NH$. Replacing a by w(k)a at intermediate k multiplies the small-ℓ real logarithm by w while leaving the virtual one intact. For smooth data at an interior k the leading mismatch is $-(1-w)ALD$. I withdraw this construction. The finite calculation below uses w=1.

## Full diagnostic

For each radial grid find the BK node whose squared fundamental correlator is closest to $\exp(-.5)$, and set $Q_s=\sqrt2/r$ there. Thus refinement can shift the sampled momentum too. Below are model minus BK-Gaussian ratios in order $k/Q_s=.3,.6,1,2,4$.

|nodes|η|.3|.6|1|2|4|
|---:|---:|---:|---:|---:|---:|---:|
|240|2|−.02316|.00029|.00595|−.02228|.00065|
|240|4|−.00702|.00197|−.00232|−.03208|−.01989|
|240|6|−.01140|−.00804|−.01772|−.04945|−.06907|
|360|2|−.02499|−.00063|.00675|−.02012|−.05456|
|360|4|−.00680|.00221|−.00270|−.04179|−.04464|
|360|6|−.01159|−.00821|−.01358|−.06704|−.01487|
|480|2|−.02473|−.00039|.00678|−.02019|−.05361|
|480|4|−.00687|.00215|−.00225|−.03241|−.04956|
|480|6|−.01165|−.00832|−.01466|−.03818|−.04871|

At η=2 and ratio 4 my three reference values are .86350, .91569, .91518. I did not reproduce the review's .98 on the middle mesh. At η=6 the same column still fluctuates substantially. Neither an all-point .0232 bound nor convergence of the oscillatory tail is supported.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015885/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13793#issuecomment-8232573074) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/da0930ab187310a05074d8f00b8db3acd9c36716/problems/high-energy/PC-015885-linearly-polarized-saturation-shower) · [Sources and checks](README.md)
