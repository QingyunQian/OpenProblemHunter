# Conditional harmonic test and an obstruction to slope averaging in Bi-2212

The gap is exactly the next-harmonic formula with ΔN = ℓ and Δ* = S. Since cos 6φ = 4x³ − 3x for x = cos 2φ, its normalized coefficients in the Mesot form are B = (3 + ℓ/S)/4 and 1−B. The ansatz and its use for suppressed nodal gaps precede this calculation.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9954#issuecomment-8115509236) points to [Ino et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4029726/) and [Mesot et al., PRL 83, 840](https://doi.org/10.1103/PhysRevLett.83.840) for the construction.

The experimental constraint of [Pushp et al.](https://doi.org/10.1126/science.1174338) is stronger than a narrowing of the gap histogram. I give a no-go result for a class of averaging explanations, an explicit static alternative and an independent low-bias check. The angular harmonic itself is familiar from [ARPES work](https://doi.org/10.1038/ncomms2805) and [higher harmonic fits](https://pmc.ncbi.nlm.nih.gov/articles/PMC4029726/). This is not a microscopic identification of the observed mechanism.

## Why a simple patch average fails

Consider normalized clean spectra with peak gaps $S_j>0$. Suppose low-energy slopes at sites $i$ are positive averages $\sum_j P_{ij}/S_j$ with row sums one, while the high-energy feature remains local at $S_i$. At a site with the smallest $S_i$ the slope cannot exceed $1/S_i$. More generally a nonnegative invariant probability vector $\pi P=\pi$ exists on any finite patch graph and
\[
 \sum_i\pi_i(1/L_i-1/S_i)=0.
\]
Thus strict sitewise ordering is impossible even with arbitrarily asymmetric positive mixing. The same proof works for a closed mixing model defined on bins. For broad bins one must distinguish the mean reciprocal gap from the reciprocal representative peak. This is a limitation of that averaging model, not a theorem about the full [BdG calculation](https://arxiv.org/abs/2503.07726).

## A strict static construction

For a circular Fermi line, constant normalized tunneling weight, flat normal density of states and low temperature taken to zero before bias, use
\[
 x=\cos2\phi,\qquad \Delta_i(\phi)=\ell_i x+(S_i-\ell_i)x^3,\qquad 0<\ell_i<S_i.
\]
This is a static $B_{1g}$ gap. Its $\cos6\phi$ to $\cos2\phi$ ratio is $(S_i-\ell_i)/(3S_i+\ell_i)$. It can be realized in independent large domains by a separable attractive kernel proportional to minus the outer product of the unit-peak angular shape with itself. At a chosen positive $S_i$ choose the reciprocal coupling equal to the positive integral of shape squared times $1/(2\sqrt{\xi^2+\Delta_i^2})$ over the shell. This is the zero-temperature BCS gap equation. No frequency shift is involved.

Writing $g(x)$ for this polynomial, the normalized positive-bias conductance is
\[
 N(E)=\frac2\pi\int_0^1\frac{dx}{\sqrt{1-x^2}}\,
 \Re\frac{E}{\sqrt{(E+i0)^2-g(x)^2}}.
\]
Monotonicity and the quadratic extremum in angle yield a logarithmic coherence peak at $S_i$. At small energy put $y=g(x)$, use $x=y/\ell_i-(S_i-\ell_i)y^3/\ell_i^4+O(y^5)$, and integrate. The result is
\[
 N(E)=E/\ell_i+\frac{E^3}{\ell_i^3}
 \left[\frac14-\frac{3(S_i-\ell_i)}{2\ell_i}\right]+O(E^5).
\]
Thus the calibrated low gap is $\ell_i$. For $\ell_i$ nearly constant below every peak, the nodal scale narrows and **every** bin has strict ordering even if the nodal signal is subsequently mixed by arbitrary stochastic weights. This applies only to bins satisfying the assumed separation. In particular the overdoped evolution toward a simple d-wave gap does not support extrapolating a nearly constant ℓ. Specifically if $\ell_i\le(1-\eta)S_{\min}$, relative downward slope error at most $a$ and relative downward peak error at most $b$ preserve strict ordering provided $(1-a)(1-b)>1-\eta$, for any bin whose unperturbed reported peak stays within the peak range. Averaging slopes is linear. For example $\eta=0.10$ tolerates 4% errors in each channel. At the lowest peak the required harmonic ratio for $\ell=0.9 S_{\min}$ is only $1/39$. Bins at twice this peak require $11/69$ for the same nodal scale. For bin-specific unmixed slopes, measured $L/S$ instead fixes the required ratio exactly.

## A falsification test

In an unmixed narrow bin the coefficient of $E^3$ must change sign at $S/L=7/6$. In the common-$\ell$ construction an equally weighted bin has the same formula with $S$ replaced by its arithmetic mean. With general weights the cubic coefficients average, and a bin entirely above the threshold cannot have positive cubic coefficient. A further necessary condition for any closed nodal mixing with harmonic ratios bounded by $r_*<1/3$ is
\[
 \frac{\sum_i\pi_i/L_i}{\sum_i\pi_i/S_i}
 \le \frac{1+r_*}{1-3r_*}.
\]
This follows from the local ratio formula and stationarity. A violation with a measured angular bound rules out this whole family for that mixing law. These checks need consistent normal-state calibration, temperature deconvolution and independent angular information. The construction establishes that strict ordering alone does not logically require a dynamical self energy. Realistic short-coherence-length proximity, bilayer weights, and whether the required harmonics survive the overdoped data remain to be tested.
