# Window bounds on the onset of proton gravitational form-factor scaling

## What can be validated

Use $x=Q_t^2=-t$ numerically in GeV² and the quark singlet $u+d+s$ and gluon form factors in $\overline{\rm MS}$ at 2 GeV. Select the top factor-of-two window $[1,2]$ of the common lattice determination by Hackett et al. Use 0.25 and 0.5 as tolerances on the corrected exponent. The central fits illustrate interpolation dependence. Statistical sensitivity below uses the flexible polynomial fit alone.

On the fixed 1–2 GeV² window with the stated logs, reaching within 0.5 of the predicted power requires simultaneous z-coefficient shifts of at least 3.107, 1.630, 1.636 and 1.372 marginal-error units in maximum norm for A_q, J_q, A_g and J_g, respectively (rounded). For B and D in both sectors even the exact target 3 occurs inside a 0.42-error box. Their onset remains undetermined. Only A_q excludes the ±0.5 band at 5% under the specified conservative Gaussian test. Finite sampled values do not bound the extrapolated onset from above.

## Data and logarithm convention

Use supplemental Table III and Eqs. 38–41 of the lattice paper. The central curves are $F_d=a/(1+x/m^2)^2$ and $F_z=a_0+a_1 z+a_2 z^2$, with
\[
 z={\sqrt{t_c+x}-\sqrt{t_c-t_0}\over\sqrt{t_c+x}+\sqrt{t_c-t_0}},\quad
 t_c=4(.170)^2,\qquad t_0=t_c(1-\sqrt{1+4/t_c}).
\]
The pion mass is that of the near-physical ensemble to the precision used here. The verifier transcribes both central values and marginal errors. Construct $B=2J-A$ at the level of the functions. The difference can be small and noisy. The dipole and polynomial are two analyses of the **same** lattice measurements. In particular, a meson-dominance refit imposing the counting rules on those data cannot serve as independent confirmation. The comparison below requires no identification of a phenomenological vector-meson production fit with a separately renormalized singlet lattice operator.

For endpoints $l<h$ let
\[
 n_{\rm raw}={\ln|F(l)/F(h)|\over\ln(h/l)},\qquad
 n_{\rm eff}=n_{\rm raw}+{\ln[\mathcal L(h)/\mathcal L(l)]\over\ln(h/l)} .
\]
This is the slope after **dividing** by $\mathcal L$. It is also the average local exponent over log momentum when the function has no zero. A sign change or interior zero disqualifies a window. Use a hard-scattering log diagnostic motivated by Tong, Ma and Yuan:
\[
 \mathcal L(x)=[\ln(x/.154^2)]^{-\gamma}
                 [\ln(x/\Lambda_c^2)]^{j}.
\]
Use $j=0$ for $A,J$ and $j=2$ for $B,D$ (the constant convention $D=4C$ has no effect on slopes). The latter two have a double logarithm from endpoint regulation in this calculation. The leading $J$ term is $A/2$ if the helicity-flip form factor is power suppressed. The reference $\Lambda_c=.2$ GeV follows the source's numerical example. The reference exponents are $\gamma=2.16$ for $A,J$ and 1.84 for $B,D$. They include the two leading hard powers of $\alpha_s$, as well as representative DA evolution factors specified next. The scale $\sqrt{x}$ here is the hard logarithm argument. All measured matrix elements remain at the same operator renormalization point. This is a specified leading-log test, with constants absorbed in normalization. It is not an all-orders factorization theorem at 1 GeV, nor does it identify a unique subtraction of soft physics.

## Results

The reference corrections to the powers over $[1,2]$ are $-.52962$ and $+.11155$ respectively. The table gives raw and corrected exponents and a stronger bound derived below. The last column is an upper bound for the central dipole on **every** subwindow including the tested log variations.

| channel | target | dipole raw | polynomial raw | dipole corrected | polynomial corrected | upper bound (rounded up) |
|---|---:|---:|---:|---:|---:|---:|
| $A_q$ |2|.789|.711|.259|.181|.957|
| $J_q$ |2|.703|.609|.173|.079|.865|
| $B_q$ |3|.034|−.275|.146|−.164|1.281|
| $D_q$ |3|1.363|2.020|1.475|2.131|1.922|
| $A_g$ |2|.941|1.137|.412|.607|1.114|
| $J_g$ |2|.841|1.126|.311|.596|1.011|
| $B_g$ |3|.385|1.069|.496|1.181|1.427|
| $D_g$ |3|1.657|.344|1.768|.456|2.163|

At tolerances .25 and .5 neither central fit passes in any channel for the full window. Even at 1.0 only the polynomial $D_q$ passes the reference test. Omitting logs altogether does not produce a common pass at .5. Restricting to $[1.5,2]$ makes the polynomial $D_q$ look promising at 2.755, but the dipole gives 1.552 and the gluon polynomial $D_g$ turns over. This sensitivity rules out using that visual agreement alone to identify an onset.

**Uniform bound on the chosen curves only.** For a dipole the local exponent is $n_m=2x/(m^2+x)$, increasing to $4/(m^2+2)$ on this range. For both sectors $m_J>m_A$, hence $n_J<n_A$. The ratio $2J/A$ increases with $x$, and $B(1)>0$ ($.02342$ for quarks, $.03434$ for gluons). Thus $B>0$ throughout and
\[
 n_B=n_J+{A\over B}(n_J-n_A)<n_J.
\]
The log correction to a local $A,J$ slope is negative. For $B,D$ its upper bound is
\[
 {2\over\ln(1/.3^2)}-{1.84\over\ln(2/.154^2)}<.416
\]
for $\Lambda_c\in[.15,.30]$ GeV and $\gamma\ge1.84$. Add this to the respective maximum raw $J$ or $D$ exponent to obtain the table. Averaging preserves all the bounds. For $x\ge1$ the raw central dipole $B,D$ slopes remain below two, even outside the plotted interval. In fact the local log correction for these channels is bounded by $.416$ on this interval and decreases in the upper-envelope choice $\gamma=1.84,\Lambda_c=.30$ as $x$ increases (differentiate with respect to $\ln x$). The failure to reach 2.5 is thus built into the ansatz. I withdraw this as evidence concerning the reach of the lattice data for $B,D$.

## Joint propagation of the published marginal errors

Use the Table III polynomial fit, which can realize the target slopes. This is a fixed-window test with the reference logs. It cannot locate an onset by scanning over windows. Put $b(x)=(1,z(x),z(x)^2)$ and take coefficients $c$ for $A,J,B$ and for $-D$ (the fixed signs only orient the test). Let $s$ denote the quoted marginal standard errors. For $B=2J-A$ the exact image of a simultaneous radius-$r$ coefficient box is a box with widths $r(2s_J+s_A)$. This uses no statistical independence. Each channel gets its own feasibility calculation.

For a target $n$, tolerance $\epsilon$ and reference additive correction $\delta$, set
$$
 R=2^{n-\epsilon-\delta},\qquad w=b(1)-R b(2).
$$
For a positive curve reaching the lower edge of the band requires $w\cdot c\ge0$. The smallest possible box radius for this inequality at reported coefficients $\hat c$ is
$$r_*=-w\cdot\hat c/(|w|\cdot s).$$
All observed numerators here are positive. The maximizing corner is $\hat c+r_*s\,{\rm sgn}(w)$ componentwise. For every row the verifier checks positivity on the **entire** interval at this corner using both endpoints and the internal quadratic minimum if present. This witnesses the lower edge exactly. A curve of the opposite sign would require at least $r_{\rm flip}=\hat c\cdot b(2)/(s\cdot b(2))$, larger than $r_*$ in every case. Thus the radii cover either sign. These are per-channel optima. The optimizers for different channels need not be a common fit.

|channel|$r_*$ for .50|for .25|for exact power|conservative $p$, .50|$p$, .25|
|---|---:|---:|---:|---:|---:|
|$A_q$|3.107|3.349|3.543|.00094|.00041|
|$J_q$|1.630|1.750|1.847|.05158|.04009|
|$B_q$|.204|.207|.209|.41922|.41819|
|$D_q$|.044|.068|.087|.48227|.47296|
|$A_g$|1.636|1.883|2.079|.05088|.02986|
|$J_g$|1.372|1.589|1.764|.08499|.05607|
|$B_g$|.166|.180|.192|.43416|.42857|
|$D_g$|.386|.400|.412|.34983|.34460|

For scale, the simultaneous one-error ranges of corrected slopes for $A_q,J_q,A_g,J_g$ are approximately $[-0.00005,.428],[-.265,.698],[.327,1.045],[.245,1.168]$. The denominator stays positive over these boxes and a linear-fractional function has its extrema at vertices. The other four channels admit powers of three with **less than half** a marginal error of movement in any coordinate. A fit compatible with three need not be evidence for three.

**Meaning of the levels.** If the estimates are unbiased jointly Gaussian with the tabulated marginal errors taken as fixed, the standard deviation of the linear contrast is at most $|w|\cdot s$ by the triangle inequality, including the $B$ subtraction. The positive-sign null has one-sided conservative p-value $\Phi(-r_*)$ for these negative observed contrasts. For the opposite sign the right endpoint supplies the necessary null $c\cdot b(2)\le0$, giving $\Phi(-r_{\rm flip})$. To reject their union use the **larger** p-value, here the first one. This explains the rounded table values. With a 5% per-channel threshold, only $A_q$ is excluded at tolerance .5. At .25 the exclusions are $A_q,J_q,A_g$. A Bonferroni correction for eight channels at either fixed tolerance leaves only $A_q$. Without the Gaussian assumption only the deterministic box claims follow. These levels omit interpolation bias, uncertainty in the logs, ensemble systematics and any data-driven selection of windows. They are not model-independent QCD confidence limits.

## Sensitivity and limitations

* **Distribution amplitudes.** With $b=11-2n_f/3=25/3$ in the hard example, the leading twist-three DA scales as $L^{2/(3b)}=L^{.08}$ with $L$ the one-loop coupling ratio. Its first shape terms add $20/(9b)$ or $8/(3b)$ to that exponent. For example Table I of Tong et al. gives $(\phi_{10},\phi_{11})=(0,0)$ in the asymptotic model, $(.0575,.0725)$ in BLW and $(.1725,.2075)$ for sum rules. A change only of normalization cancels from the slope. Two twist-three factors with the displayed moments span individual hard log powers 2.16 to 2.80. The twist-four terms include $L^{-2/b}$ with shape corrections up to $4/b$, yielding 1.84 to 2.80 when combined with twist three. Increasing $\gamma$ across these ranges lowers the effective powers by .157 or .235. These are component sensitivities, also valid as a convex range for sums with same-sign weights. Signed convolutions with cancellations need not obey the range. More generally an extra factor $R(x)$ in the log prescription changes the extracted slope by $\log_2|R(2)/R(1)|$. To reach the targets in the dipole fits the required ratios in $A,J,B,D$ order are $(3.34,3.55,7.23,2.88)$ for quarks and $(3.01,3.22,5.67,2.35)$ for gluons. This quantifies the alternative even in the cancellation case. It is not a refit of the nonperturbative DAs.
* **Endpoint physics.** At fixed reference $\gamma$ the total $B,D$ log correction changes from .033 to .279 as $\Lambda_c$ moves from .15 to .30 GeV. Single logarithms and nonfactorizing soft terms can also change the shape. For a same-sign residual contribution of fraction $f$ at $x=1$ after log removal, with effective exponent $p_s<n$ over the factor-of-two window and hard exponent $n$, the measured power is $n-\log_2[1+f(2^{n-p_s}-1)]$. Tolerance $\epsilon$ requires $f\le(2^\epsilon-1)/(2^{n-p_s}-1)$. At $\epsilon=.25$ a flat contaminant must be below 6.31% for $n=2$ and 2.71% for $n=3$. If $p_s=1$ these limits are 18.92% and 6.31%. With opposite signs the corresponding ratio can have a zero, so a local large slope alone is unsafe.
* **Fit noise.** The script also varies one Table III parameter at a time by its quoted error. The quark $B$ endpoint signs can disagree under one such displacement. Even among sign-preserving cases the polynomial gluon $B$ slope ranges from .336 to 5.451. These are sensitivity tests only. A less conservative assessment would require correlated bootstraps across $A,J$, momentum bins and sectors, as well as continuum and mass systematics.

## Why the onset cannot be extrapolated from this information

Even knowing all sampled central values exactly and imposing the eventual hard powers and logs does not identify an upper onset bound. To see this, for each of $A,B,D$ choose a smooth spacelike reference with the specified asymptotic behavior. For instance use powers of $(1+x/s)^{-1}$ and $1+\ln(1+x/s)$, $s>0$. Multiply by a polynomial in the conformal variable $z$ interpolating the desired ratios at the finitely many data abscissae, with a prescribed nonzero value at $z=1$. Include normalization constraints at $x=0$ among the knots, and form $J=(A+B)/2$. Adding to this polynomial a multiple of
\[
 (1-z)\prod_i(z-z_i)
\]
preserves the knots and the leading asymptotics. At an arbitrarily distant distinct spacelike point the coefficient can force a zero, delaying any sustained sign-stable scaling window. For $J$ adjust $A$ at that point to cancel $B$. This construction is an information-limit argument, without a claim that every interpolant is realized by QCD. Additional dispersive or dynamical bounds, independent high-transfer determinations and controlled endpoint corrections would supply information absent from the tested range. The result supported here is therefore a quantitative limit on **validation**, with the physical onset still unlocated.
