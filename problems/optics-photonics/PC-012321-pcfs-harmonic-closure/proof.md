# What can be learned about frequency paths without resolving a jump?

At 405 nm the early contrasts are compatible with a Gaussian description of the fast part. For calibrated curves a single stationary Poisson redraw clock fails a cross-bin test even with arbitrary redraw distribution. The long reference poses a separate problem for **any positive mixture of centered Gaussian increments**, including models that vary the variance inside the time bin. These tests do not identify the microscopic path type from the published curves. Below I quantify these statements and give a two-setting experiment to distinguish Gaussian diffusion from the proposed Gaussian-envelope jumps even when the first contrast is identical.

## 1. Joint restriction from the reset clock

Use optical delay $d$ in ns, photon separation $t$ and parallel contrast divided by the zero-delay interferometer contrast as in [Delteil et al.](https://arxiv.org/abs/2511.11428), Eqs. 4–7. Work at separations long compared with radiative decay and with flat orthogonal correlation. Under the source's slowly wandering line approximation,
\[
 C(d,t)=H(d)\,\mathrm{Re}\ E e^{id(X_{s+t}-X_s)},\qquad H(d)=e^{-2d/T_2}.
\]
Here $X$ is angular detuning in radians/ns. For complete independent stationary redraws at rate $\lambda$, any nonzero number of resets leaves independent endpoints. Thus for bin $i$
\[
 C_i(d)=H(d)\{q_i+(1-q_i)z(d)\},\qquad
 z(d)=|E e^{idX}|^2,\quad q_i=\langle e^{-\lambda t}\rangle_i .
\]
Both $H$ and $z$ lie in $[0,1]$. A freely fitted weight at each lag need not belong to **one** Poisson process.

Use the 1 mW table in [the archive](https://zenodo.org/records/18771837) for Fig. 5b. Write 1, 2, 3 for the columns centered near 32 μs, 320 μs and 0.68 s. The two early centers are $10^{-4.5}$ and $10^{-3.5}$ s to the precision of the underlying grid (see Fig. 9b). Above 10 μs the paper specifies three log bins per decade. For any positive weighting inside those boundaries,
\[
 q_1\ge e^{-\lambda t_{1,\max}}
 \ge q_2^\eta,\qquad \eta=t_{1,\max}/t_{2,\min}=10^{-2/3}.
\]
The second inequality follows from $q_2\le e^{-\lambda t_{2,\min}}$. No exact center approximation is needed. In fact, the bound at each delay below only uses this support property.

Allow each reported value $y$ independently to move by $3s+0.01$, where $s$ is its archived error bar. Write $L,U$ for the limits. These are deterministic tolerances, with no independence assumption on the experimental errors or claim about simultaneous confidence.

* $H(.10)\ge L_2(.10)=.888475$. Hence $H(1.30)\ge .888475^{13}$.
* At .80 ns, $C_2-C_3=H(1-z)(q_2-q_3)\le q_2$, giving $q_2\ge L_2(.80)-U_3(.80)=.020680$. Even a nonnegative third contrast with extra slow decorrelation must obey $C_3\ge Hz$ for this step. The one-clock model guarantees this, a second environment need not.
* It follows that $C_1(1.30)\ge .888475^{13}(.020680)^\eta=.09321$. But $U_1(1.30)=.06589$.

The last raw contrast is negative within noise. Its **positive** upper limit was used. With three errors and no added floor, the lower and upper values are .12473 and .05589. At a .02 floor this particular contradiction disappears. Long-delay phase calibration, any fitted additive baselines, the Lorentzian homogeneous line and the completeness of each redraw are material assumptions. The archive contains reduced contrasts, not the photon tags needed to recalibrate the instrument.

**A stronger choice of delay.** Keep the same proof but use .65 ns in place of .80 ns. At the .01 floor the gap increases to .076929 and the lower bound at 1.30 ns to .123709. Even for a .02 floor the gap is .056929 and the required lower bound .100075 exceeds the allowed .075891. These choices were made after seeing the data. Each is a necessary condition on any fit inside the specified boxes.

Under the phase normalization of the supplement, Eq. S5, using positive within-bin weights requires positive effective weighting after normalization, for instance when the zero-delay antibunching used as a weight stays positive over the bin. This assumption needs checking with the photon tags. It becomes especially important in the long reference. The next mixture test additionally assumes that the weighting within that bin is common to the different optical settings.

A check on the fitted weights themselves gives the same warning. A two-error upper bound on the weight in the 14.68 μs bin raised to $t_{316,\min}/t_{14.68,\max}=10$ gives .03090, below the two-error lower bound .06905 at 316.2 μs. This uses Fig. 9b and is **not** independent evidence.

## 2. Which part behaves like Gaussian diffusion?

For centered Gaussian increments with variance $2b_i$ fixed within each bin, $C_i=H\exp(-b_i d^2)$. Test two successive curves directly. Eliminate even an unknown common response at each $d$ by profiling the first ordinate in the two-error model. Minimize
\[
 \sum_d\frac{(y_j-w y_i)^2}{s_j^2+w^2s_i^2},\qquad w=e^{-\Delta b\,d^2}.
\]
For comparison, any common reset profile with free bin weights must have $C_2-C_3=r(C_1-C_3)$ with the same $r$ at all delays. Use the same least-squares elimination on this linear contrast, dividing the squared difference by $r^2 s_1^2+s_2^2+(1-r)^2s_3^2$. Here common temporal weights across optical settings are assumed. Table values are **diagnostics** in tabulated error units. The last column is a necessary affine condition only.

| mW | points minus one | early $\Delta b$ (ns$^{-2}$) | early score | middle to long score | affine score |
|---:|---:|---:|---:|---:|---:|
|.3|13|1.067|6.18|61.88|8.36|
|1|26|1.097|15.94|247.89|18.60|
|2|13|.781|13.80|772.29|14.27|
|4|26|≈0|24.36|379.20|24.36|

This explains how the shape of the early scans can allow both descriptions, with little power at 4 mW, despite the joint clock failure. At 1 mW even allowing the same $3s+.01$ tolerance, the last two curves would require
\[
 \Delta b\ge \log[L_2(.65)/U_3(.65)]/.65^2=2.161,\qquad
 \Delta b\le\log[U_2(.45)/L_3(.45)]/.45^2=2.045.
\]
This latter test assumes one width per bin. Width mixing, very slow fluctuations and residual instrument response at long separations are plausible confounders. In particular, it is inappropriate to infer a unique OU process.

**A test allowing width mixing.** In terms of $u=d^2$, the reference contrast of a centered Gaussian mixture with a Lorentzian homogeneous line has the form
\[
 C_3(\sqrt{u})=\exp(-a\sqrt{u})\int_0^\infty\exp(-b u)\,d\mu(b),\quad a\ge 0.
\]
The log of the prefactor is convex and the integral is log-convex by Hölder's inequality for a fixed nonnegative measure. This covers unresolved fluctuations of the variance and the Gaussian-envelope reset model, with an atom at $b=0$ in the latter case. Taking the squared delays of .20, .45 and .65 ns and using the larger $3s+.02$ boxes gives
\[
 L_3(.45)=.275855 \ \le\ C_3(.45) \ \le\
 U_3(.20)^{88/153}U_3(.65)^{65/153}=.248973,
\]
an impossibility. For .10, .45 and .65 ns the upper bound is .262993, again too small. Thus allowing a different variance within the lag bin alone cannot repair the discrepancy. A delay-dependent normalization bias, nonpositive phase weights, a non-Lorentzian homogeneous response or genuinely non-Gaussian increments can evade the assumptions. This is a test on the long reference. It does not exclude a fast Gaussian process coexisting with a different slow process.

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

Use $T_2=2.57564$ ns from Fig. 6 and a planning point $q=.54$ near Fig. 9b at 32 μs. Take $B=3$ rad²/ns² as a design value on the observed broadening scale, **without fitting the excluded clock globally**. Choose $d=.50$ ns, within the existing 1.30 ns delay range. Match the Gaussian width by requiring identical first contrast .51362. The second contrasts are .15129 and .25894. The predicted gap .10765 remains useful even with a 3% relative error in $h$, shifting the Gaussian subtraction by at most .00951 here.

Binning can itself make a positive residual. For OU motion, $u(t)=\exp[-Bd^2(1-e^{-t/T})]$ has $|u'|\le Bd^2/(et)$ uniformly in $T$. Taylor's bound on the Jensen gap of $u^4$ is $6\,\mathrm{Var}(u)$. In 31–33 μs this bounds the residual by .000219 after multiplication by $h^2$. For a wider uniform 22–42 μs bin, directly integrating the matched OU and reset curves gives .00145 and .10770 respectively. Both rates in that calculation are fixed by their values at 32 μs.

## 4. Statistical feasibility

Randomize the common interferometer phase uniformly across trials while keeping it effectively constant within a pair. For output-port labels $\pm1$ and single-photon fringe visibility $V$, the product has mean $V^2 C/2$ from averaging two cosines. Thus the probability of equal labels is $(1+V^2 C/2)/2$. Use both same-port and opposite-port pairs with dead-time correction. Randomization or stratified phase cycling, background calibration and independent pairs matter.

At $V=.8$ assumed and $10^5$ independent pairs **per setting**, 30,000 synthetic two-setting experiments give standard deviations .0151 for $D$ in either case. The Gaussian 99th percentile is .0343 and the jump 1st percentile is .0716. Direct simulation of the frequency increments separately checks the analytic contrasts. These are planning distributions under stated assumptions.

At total detected rate $R$ and bin width $w$, the ideal available positive-lag pair rate is $R^2 w$ for flat intensity correlation. Taking the Fig. S4a parallel-channel rates literally as labeled gives $R=153.3$ Hz, a scale estimate rather than a measured 1 mW rate for the proposed run. At 20 μs width this implies about 118 hours for both settings, versus 2.78 hours at 1,000 counts/s. The narrow 2 μs bin costs ten times as long. These are optimistic exposure times. Use block uncertainties over phase cycles, discard reused photons or correct the effective sample size, and allow extra acquisition for calibration. If the instrument drifts by a substantial fraction of the predicted gap, the result is inconclusive.

[Verifier](verify.py) · [Numerical output](check.txt) · [Data provenance](README.md)
