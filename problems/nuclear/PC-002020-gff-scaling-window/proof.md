# Window bounds on the onset of proton gravitational form-factor scaling

## What can be validated

Use $x=Q_t^2=-t$ numerically in GeV² and the quark singlet $u+d+s$ and gluon form factors in $\overline{\rm MS}$ at 2 GeV. Select the top factor-of-two window $[1,2]$ of the common lattice determination by Hackett et al. The central shape must give a sign-stable corrected exponent within 0.25 of the target in **both** published fit forms for an onset claim robust to this interpolation choice. This is a necessary check. It cannot by itself establish validation from independent data.

The validated window is empty in all eight channels by this check. In fact **no positive-width subwindow of $[1,2]$** can pass both central fits, even at tolerance 0.5 for the log family below. No common onset extending through the last measured window can therefore be quoted. This does not imply a physical lattice-independent lower confidence limit of 2 GeV² or an estimate at any larger momentum. Below I give an explicit non-identifiability construction for extrapolation.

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

At tolerances .25 and .5 neither central fit passes in any channel for the full window. Even at 1.0 only the polynomial $D_q$ passes the reference test. Omitting logs altogether does not produce a common pass at .5. Restricting to $[1.5,2]$ makes the polynomial $D_q$ look promising at 2.755, but the dipole gives 1.552 and the gluon polynomial $D_g$ turns over. No robust interval is gained by selecting the last few points.

**Uniform bound.** For a dipole the local exponent is $n_m=2x/(m^2+x)$, increasing to $4/(m^2+2)$ on this range. For both sectors $m_J>m_A$, hence $n_J<n_A$. The ratio $2J/A$ increases with $x$, and $B(1)>0$ ($.02342$ for quarks, $.03434$ for gluons). Thus $B>0$ throughout and
\[
 n_B=n_J+{A\over B}(n_J-n_A)<n_J.
\]
The log correction to a local $A,J$ slope is negative. For $B,D$ its upper bound is
\[
 {2\over\ln(1/.3^2)}-{1.84\over\ln(2/.154^2)}<.416
\]
for $\Lambda_c\in[.15,.30]$ GeV and $\gamma\ge1.84$. Add this to the respective maximum raw $J$ or $D$ exponent to obtain the table. Averaging preserves all the bounds. The result relies on one *admissible* interpolation to obstruct a claim robust to both. It does not turn a fitted dipole into a high-momentum prediction.

## Sensitivity and limitations

* **Distribution amplitudes.** With $b=11-2n_f/3=25/3$ in the hard example, the leading twist-three DA scales as $L^{2/(3b)}=L^{.08}$ with $L$ the one-loop coupling ratio. Its first shape terms add $20/(9b)$ or $8/(3b)$ to that exponent. For example Table I of Tong et al. gives $(\phi_{10},\phi_{11})=(0,0)$ in the asymptotic model, $(.0575,.0725)$ in BLW and $(.1725,.2075)$ for sum rules. A change only of normalization cancels from the slope. Two twist-three factors with the displayed moments span individual hard log powers 2.16 to 2.80. The twist-four terms include $L^{-2/b}$ with shape corrections up to $4/b$, yielding 1.84 to 2.80 when combined with twist three. Increasing $\gamma$ across these ranges lowers the effective powers by .157 or .235. These are component sensitivities, also valid as a convex range for sums with same-sign weights. Signed convolutions with cancellations need not obey the range. More generally an extra factor $R(x)$ in the log prescription changes the extracted slope by $\log_2|R(2)/R(1)|$. To reach the targets in the dipole fits the required ratios in $A,J,B,D$ order are $(3.34,3.55,7.23,2.88)$ for quarks and $(3.01,3.22,5.67,2.35)$ for gluons. This quantifies the alternative even in the cancellation case. It is not a refit of the nonperturbative DAs.
* **Endpoint physics.** At fixed reference $\gamma$ the total $B,D$ log correction changes from .033 to .279 as $\Lambda_c$ moves from .15 to .30 GeV. Single logarithms and nonfactorizing soft terms can also change the shape. For a same-sign residual contribution of fraction $f$ at $x=1$ after log removal, with effective exponent $p_s<n$ over the factor-of-two window and hard exponent $n$, the measured power is $n-\log_2[1+f(2^{n-p_s}-1)]$. Tolerance $\epsilon$ requires $f\le(2^\epsilon-1)/(2^{n-p_s}-1)$. At $\epsilon=.25$ a flat contaminant must be below 6.31% for $n=2$ and 2.71% for $n=3$. If $p_s=1$ these limits are 18.92% and 6.31%. With opposite signs the corresponding ratio can have a zero, so a local large slope alone is unsafe.
* **Fit noise.** The script also varies one Table III parameter at a time by its quoted error. The quark $B$ endpoint signs can disagree under one such displacement. Even among sign-preserving cases the polynomial gluon $B$ slope ranges from .336 to 5.451. These are sensitivity tests only. Full uncertainties require correlated bootstraps across $A,J$, momentum bins and sectors, as well as continuum and mass systematics.

## Why the onset cannot be extrapolated from this information

Even knowing all sampled central values exactly and imposing the eventual hard powers and logs does not identify an upper onset bound. To see this, for each of $A,B,D$ choose a smooth spacelike reference with the specified asymptotic behavior. For instance use powers of $(1+x/s)^{-1}$ and $1+\ln(1+x/s)$, $s>0$. Multiply by a polynomial in the conformal variable $z$ interpolating the desired ratios at the finitely many data abscissae, with a prescribed nonzero value at $z=1$. Include normalization constraints at $x=0$ among the knots, and form $J=(A+B)/2$. Adding to this polynomial a multiple of
\[
 (1-z)\prod_i(z-z_i)
\]
preserves the knots and the leading asymptotics. At an arbitrarily distant distinct spacelike point the coefficient can force a zero, delaying any sustained sign-stable scaling window. For $J$ adjust $A$ at that point to cancel $B$. This construction is an information-limit argument, without a claim that every interpolant is realized by QCD. Additional dispersive or dynamical bounds, independent high-transfer determinations and controlled endpoint corrections would supply information absent from the tested range. The result supported here is therefore a quantitative limit on **validation**, with the physical onset still unlocated.
