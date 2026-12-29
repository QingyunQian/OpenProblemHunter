# A weak-jet selection function from matched solar-wind injections

## The denominator

A natural incidence distribution cannot be obtained by counting recognized jets. I use the independent reference population permitted in PC-11282, synthetic crossings added to real solar-wind velocities. The estimand is the fraction of injected exhausts failing a stated jet test **conditional on a magnetic candidate of known extent and axis**. Recovery requires identifying the actual jet direction. The detector tests both directions blind. A spurious trigger of the opposite sign does not recover the injection. No selection on jet strength, magnetic shear, temperature or local variability is applied to the input hours.

Use both May 2020 and May 2024 in the NASA/SPDF high-resolution 1-minute OMNI bow-shock-shifted series. These are two contrasting months, not a random sample of the solar cycle. Partition into UT hours. Require valid GSE vector field, GSE velocity and positive proton density jointly for each retained minute. Reject fill values. Use at least 40 such minutes, and at least two thirds of *each* center and each flank described below, enforcing all durations and phases together to keep the same hours for every contrast. No imputation. The resulting 387 and 120 hours span 56 days. Time shifts, source switching and instrument noise remain in the velocity record.

## Injection and recovery

Let $g$ point along the valid-minute mean field and $\ell$ along $g\times\hat z_{\rm GSE}$, normalized. Both exist in every retained block. A symmetric idealized sheet has bounding fields
$$
 B_\pm=B_0[g\cos(\theta/2)\pm\ell\sin(\theta/2)] .
$$
Thus its reconnecting field magnitude is $B_0\sin(\theta/2)$. The model supplies the rotation, axis and crossing interval directly to the candidate stage. It only requires inserting the velocity signal into the series. A balanced factorial grid takes $\theta=5,10,20,40,80,120$ degrees, upstream total $V_A=25,50,100$ km/s, duration $D=2,5,15,30$ minutes, sign $s=\pm1$ and center $30+\phi$ minutes into the hour with $\phi=-0.375,-0.125,0.125,0.375$. Fixed speeds independently vary the implied field amplitude at local density. In a separate matched test use the actual magnitude of the mean field divided by $\sqrt{\mu_0 m_p\bar n_p}$, ignoring alpha particles. The 10th, 50th and 90th percentiles are 15.9, 32.2 and 68.5 km/s.

Insert $s A p(t)\ell$, with $A=0.71 V_A\sin(\theta/2)$. The shape $p$ rises linearly from zero for $D/4$, stays at one for $D/2$ and decreases linearly to zero for $D/4$. The factor 0.71 is a sensitivity setting motivated by a median for *selected* events. We also run 1.00. This kinematic model represents a finite exhaust with opposite velocity changes on its two edges. It preserves all ambient fluctuations and does not impose a synthetic noise spectrum. The verifier integrates the trapezoid over the minute bins, checking total area $3D/4$ before masking.

Measure mean projected velocity over valid bins overlapping the pulse and in the 12 bins on each side outside it. Write $C,L,R$ for the pre-insertion means and $\sigma^2=(s_L^2+s_R^2)/2$ for the average of the two unbiased sample variances. Let $G$ be the mean bin-averaged shape over observed center bins. A measured center must exceed **both** background means by more than $3\sigma$ in the same direction. The exact missed-event indicator for a true direction $s$ is
$$
 M_s=\mathbf 1\{AG\le 3\sigma-\min[s(C-L),s(C-R)]\}.
$$
The test has no standard-error correction. This is a velocity-amplitude cut. The formula is also a continuous selection function in $V_A,\theta$ and jet factor for the stated templates. It follows by commuting the linear addition with projection and averaging. The code independently injects the 20°, 50 km/s example minute by minute into every block and compares classifications. With $G>0$ the recovery threshold is explicit even at fixed background trend. A larger $\sigma$ at fixed contrasts raises that threshold, but the actual contrasts and scatter can be correlated.

## Measured misses

Equally weighting all grid cells and hours gives **0.5810** missed, with month-specific values 0.5409 and 0.7103. The 2.5% and 97.5% quantiles over 1,000 resamples of whole UT days separately within each month are [0.5491, 0.6123]. Keep every trial on the same day together, including opposite signs and phases. These intervals describe sensitivity to sampled days, without addressing inter-day dependence, drift in the wind population or uncertainty in the injection model.

| Shear in degrees | 5 | 10 | 20 | 40 | 80 | 120 |
|---|---:|---:|---:|---:|---:|---:|
| Miss probability | .9751 | .9010 | .7256 | .4712 | .2475 | .1657 |

For $V_A=25,50,100$ km/s the marginal misses are .7596, .5778, .4056. The joint tables in [check.txt](check.txt) matter. For example at 15 minutes and 20° the respective misses are .926, .743, .429, whereas at 120° they are .330, .095, .026. Detecting occasional jets at small rotation is compatible with severe incompleteness.

| $D$ (min) | balanced | quiet quartile | noisy quartile | actual $V_A$ | amplitude factor 1 | $2\sigma$ cut | two-sided blank trigger |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | .6211 | .3910 | .8619 | .7345 | .5390 | .5310 | .0079 |
| 5 | .5743 | .3491 | .8181 | .6800 | .4867 | .4831 | .0079 |
| 15 | .5628 | .3285 | .8134 | .6711 | .4744 | .4761 | .0000 |
| 30 | .5659 | .3455 | .8018 | .6747 | .4809 | .4832 | .0079 |

Quiet and noisy are the bottom and top quartiles of phase-averaged flank scatter at that duration. At 15 minutes these are cut at 1.165 and 3.524 km/s. Blank triggers use unmodified data with the base cut. They can include natural events. The remaining columns vary one input at a time. Short pulses suffer minute averaging. Longer duration does not guarantee monotone improvement because the rule compares with scatter, the flanks move, and background trends can offset the gain. There is no evidence here for a universal long-duration penalty in this particular rule.

The 50 completely sampled hours alone give .4669 missed. Only two of those hours are from the second month. This substantial sampling sensitivity cautions against transferring the number to another cadence or gap policy. Unknown axes, failed magnetic preselection, nontrapezoidal pulses, exhaust-induced changes in turbulence and spacecraft-specific criteria would require separate calibration. A natural ensemble with independently known cell weights should average the indicator with those weights. The measured differences already arise with exactly equal injection prevalence, so depletion of detections in fluctuating wind alone cannot establish physical suppression of reconnection.
