# Pinned-line response and a relaxation-spectrum exclusion for helium onset

## Direct answer

No single temperature-independent depinning scale per device, corrected by the competition between measured oscillation frequency and standard mutual-friction relaxation, explains all three curves. In fact two geometries violate shape constraints for a whole class of positive relaxation spectra, even discarding the last temperature. A pinned half-micron line does explain why one can see very weak temperature dependence. Its response is adiabatic on the acoustic time scale. This mechanism by itself **underpredicts** the observed variation in the other devices.

## What is measured

From [Novotný et al., Figs. 3(a) and 8(a)](https://arxiv.org/pdf/2406.08566) take the plotted endpoints of the 14 vertical error bars per device and the resonance at the same temperature. Use C (Corner), J (Jet), G (Grid), excluding the fourth uncalibrated geometry. [The extraction](extract.py) reads the vector strokes on pages 6 and 10, calibrating from the labeled ticks. The independent extraction of endpoints from the [Zenodo Fig3_vcs.pdf](https://zenodo.org/records/14824085) agrees to better than $2\cdot10^{-5}$ m/s. Enlarge each bar by that much before testing containment. For tabulated friction take the mean of rows at each recorded temperature in mutual_friction_coeff.txt, using columns four and five for $\alpha,\alpha'$. The resulting [42 rows](onsets.csv) include 1.95 K. Separately report the 39 rows through 1.85 K to check sensitivity to the upper endpoint, especially the anomalous C velocity near 0.012 m/s.

A reproducibility issue matters here. [Sec. III and the caption](https://arxiv.org/html/2406.08566v2) give the density threshold as $5\cdot10^8$ m$^{-2}$ with lower and upper levels at 2.5 and 7.5 in the same units of $10^8$. The deposited Figure3a_critical_velocities.py divides densities by $10^{10}$ and defaults to 0.005 and 0.0025 for its threshold and offset. That encodes **$5\cdot10^7$** m$^{-2}$. Moreover the script uses the full high-minus-low speed span as a symmetric half-width. The paper and archive vector plots coincide. This establishes which plotted bars are tested, without presuming which threshold was actually applied to the underlying records. The script defaults alone cannot certify the latter. No claim about a newly rethresholded data set is needed to compare against the published curves. The bars are sensitivity intervals, so Gaussian likelihood interpretations would be unjustified.

## A pinned-filament calculation

Take the channel depth $D=500$ nm, core $a_0=0.15$ nm, pin radius $b=4.1$ nm, and $\kappa=9.97\,10^{-8}$ m²/s from the source and its plotting script. The steady Schwarz scale $\kappa\log(b/a_0)/(2\pi D)$ is 0.10498 m/s. Allow a fitted static scale $U_*$ for each device to absorb pin shape and conversion between local and measured velocity. This already gives more freedom than one common roughness estimate.

For a straight filament with both ends fixed, clamped normal fluid, and small complex transverse displacement $w(z,t)$, use the constant-log local-induction model
\[
 w_t=(1-\alpha'-i\alpha)\left[U\cos\omega t+i\nu w_{zz}\right],
 \qquad \nu=\frac{\kappa}{4\pi}\log(D/a_0),\qquad w(0)=w(D)=0 .
\]
The sign fixes a circulation convention. A free sine mode has damping $\alpha\Omega_n$ and angular frequency $(1-\alpha')\Omega_n$ with $\Omega_n=\nu(n\pi/D)^2$. See [Kelvin-wave depinning motivation](https://arxiv.org/abs/cond-mat/0010240) and [mutual-friction damping](https://arxiv.org/abs/1405.5177). No low-temperature fit from those studies is imported.

Use a fixed maximum endpoint tilt as depinning criterion. The static slope magnitude is $UD/(2\nu)$. Expanding a uniform load in odd sine modes, the forcing coefficient is $4/(n\pi)$ and differentiating at the endpoint multiplies by $n\pi/D$. After normalizing by the static slope the two circular responses are
\[
 H_\pm=\sum_{n\ {\rm odd}}\frac{8}{\pi^2 n^2}
      \frac{J_n}{J_n\pm\omega},\qquad J_n=(1-\alpha'-i\alpha)\Omega_n .
\]
Their rotating amplitudes align once per half-cycle. Therefore $v_c=U_*/g$ where $g=(|H_+|+|H_-|)/2$. Here $\Omega_1=2.541\cdot10^6$ s$^{-1}$ and $\omega/|J_1|<0.006$. The terms linear in frequency cancel in the two-magnitude average. The largest fractional speed correction among the observations is $2.66\cdot10^{-5}$ or less. The verifier sums $H_\pm-1$ through 2001. Omitting the rest costs less than $(8/\pi^2)(0.006/0.994)/(3\cdot2001^3)$ per response. This calculation is a linear response up to a fitted threshold. Large-amplitude line deformation or much longer pinned paths could require different dynamics.

For measured intervals $[l_i,h_i]$ the exact static-scale feasibility test is $\max l_i g_i\le\min h_i g_i$. The following pairs are lower and upper constraints in m/s. A reversed pair means no possible fit.

|Device|Through 1.85 K|Through 1.95 K|
|---|---|---|
|C|0.14538, 0.14867|0.14538, 0.01654|
|J|0.16290, 0.09062|0.16290, 0.07510|
|G|0.18617, 0.14842|0.18617, 0.13691|

Thus 0.147 m/s works for C through 1.85 K with this response, although the literal 0.105 m/s single-bump estimate does not. The alternative $\sqrt{8\kappa\omega}$ with its fixed normalization hits just two of 42 intervals. Free device-specific scale factors still leave inconsistent J and G intervals. Removing precession and using only the slowest relaxational rate gives $v_c=U_*\sqrt{1+(\omega/(\alpha\Omega_1))^2}$, also unsuccessful. [All outputs](check.txt) include both temperature ranges.

## Why free relaxation times do not fix the discrepancy

Consider any nonnegative weighted superposition of independent overdamped displacements with relaxation rates $\alpha/\tau$, driven toward the instantaneous equilibrium position. Let $X=(\omega/(10^5\alpha))^2$ and absorb the unit conversion into the dimensionless times $s=10^5\tau$. Normalize the static weights to a probability measure $p$. With a fixed threshold on response amplitude,
\[
 H=\int\frac{p(ds)}{1+i\sqrt X s},\qquad v_c^2=U_*^2/|H|^2 .
\]
In particular a single unknown time predicts an affine function of $X$ for $v_c^2$. Even infinitely many times obey a restriction. Symmetrizing the squared modulus gives the positive mixture
\[
 \frac{1+Xst}{(1+Xs^2)(1+Xt^2)}=
 \frac{s}{s+t}\frac1{1+Xs^2}+
 \frac{t}{s+t}\frac1{1+Xt^2}
\]
with the value one at $s=t=0$. Thus $F=|H|^2$ is a positive average of $(1+Xu)^{-1}$, $u\ge0$. It decreases and $2(F')^2\le F F''$ by Cauchy–Schwarz. Consequently **$v_c^2$ is nondecreasing and concave in $X$**. The same holds if powers are averaged instead of amplitudes. No assumption of a single pin time or a common relaxation spectrum between devices is used.

* G violates monotonicity. $X$ falls from 1.425 to 1.650 K while even the lower allowed speed at the latter exceeds the upper at the former by 0.03775 m/s.
* J violates concavity. Take $i,j,k$ at 1.325, 1.350 and 1.550 K, so $X_i>X_j>X_k$. Put $w=(X_j-X_k)/(X_i-X_k)$. The minimum chord $w l_i^2+(1-w)l_k^2$ exceeds the maximum $h_j^2$ by 0.0013358 m²/s². Decreasing $X_j$ and increasing $X_i,X_k$ independently using ±1 Hz and ±0.001 in $\alpha$ still gives a positive gap 0.0001768 m²/s². These are sensitivity tests, not inferred calibration errors.

The observations therefore separate a nearly static depinning scale from a device-dependent residual that cannot come solely from the postulated competition in these models. A varying threshold or active pin population, a complex response outside the positive relaxation class, or a systematic change in the density estimator would need separate evidence. The exclusion identifies the failure of the proposed mechanism against the stated bars. It does not uniquely identify that residual or exclude every possible nonlinear vortex model.
