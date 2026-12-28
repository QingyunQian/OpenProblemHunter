# Count dependence of within-raster damage selection for a virtual phase screen

All original results in the first table refer to 100,000 electrons per position. The added count scan compares the same two estimators over five fluences.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9711#issuecomment-8112490832) suggested the fluence controls and identified the small-count reversal. The new calculations reproduce it.

## What the test asks

Can the *same* electron counts contain usable initial-phase information that a static phase refinement loses? Here is a positive example and a negative control. It is a computational experiment on a specified virtual radiation-sensitive glass film. No experimental image, chemical damage constant or biological specimen is used. The model describes a thin phase screen whose contrast fades under dose. Absolute intensity calibration, a known probe, positions, a zero-mean contrast convention and a candidate family of dose responses are prior information.

## A reproducible specimen and measurement

Use a periodic 24 by 24 pixel patch of vitrified disordered material. Its dimensionless initial phase is a wrapped Gaussian smoothing (width 0.50 pixel) of standard normal disorder with PCG64 seed 604, plus a disk of contrast 0.56 and a truncated grating of amplitude 0.6 at wave vector (8,5)/24 cycles per pixel. Center and normalize the result to 0.16 radians RMS. Neither the realization nor this RMS enters the fit. The object has no amplitude contrast. The model attribute that is radiation-sensitive is the local projected phase relative to the reference mean. The mean constraint fixes the unobservable static phase offset as well.

A single row-ordered raster steps by three pixels on both axes. Each of 64 positions illuminates 10 by 10 pixels with the normalized chirped Gaussian $p$ in the code. Each exposure has $E=10^5$ incident electrons in expectation, hence $64E/576$ per pixel on average. Let $I_j$ be its intensity on the whole object, normalized to unit integral, and $S_j$ the patch extractor. At fraction $a$ of dwell $j$ define
$$
 D_{j,a}=\frac{576}{64}\left(\sum_{\ell<j} I_\ell+a I_j\right),
 \qquad d_{j,a}=S_j\exp[-k(D_{j,a}+G_\sigma*D_{j,a})/2].
$$
Here $G_\sigma$ is a wrapped normalized Gaussian. Dose is measured in units of mean final dose. The kernel models a spatially spreading component of damage. It is a phenomenological input, not a fit to irradiation kinetics. Even in a single frame, $d$ generally varies across the illuminated region.

At an instant the pixelwise Poisson means are
$$
 \mu_j=1.5+E|z_j|^2,\qquad
 z_j=F o_j,\qquad o_j=p\exp(i d_{j,a} S_j\phi_0)
$$
with unitary two-dimensional DFT. The background is detector counts per output pixel. In the matched case use $(a,k,\sigma)=(0.5,2,1)$. In a separate experiment average **intensities** at four dwell midpoints with $k=1.8,\sigma=1.4$ before realizing a single Poisson frame. This introduces three model discrepancies. A third experiment has $k=0$. Every reconstruction in a comparison gets exactly the same recorded array.

## Estimator

For each assumed $k$ the model uses mid-dwell, width one. Fit the centered initial phase jointly over frames from zero with L-BFGS-B and no truth-dependent regularization, minimizing
$$
 \sum_{j,q}(\sqrt{\mu_{j,q}+3/8}-\sqrt{Y_{j,q}+3/8})^2.
$$
Writing the parenthesis as $r$, the gradient before centering is
$$
 2E\sum_j S_j^T\left[d_j\,{\rm Im}
 \left(\overline o_j F^\dagger(z_j r_j/\sqrt{\mu_j+3/8})\right)\right].
$$
This follows by varying $o_j$ by $i o_j d_j S_j\delta\phi$ and taking the real differential. Project the gradient onto the zero-mean subspace. Setting $k=0$ gives the static baseline with identical parameter dimension, initialization and solver. There is no claim of unique phase retrieval or global minimization.

For model selection thin the recorded counts independently with probability 0.8. By Poisson splitting the two arrays are independent conditional on the specimen. For $k=0,1,1.5,2,2.5$ fit the retained array divided by 0.8 and minimize held-out Poisson loss with means $0.2\mu$. The beam damage schedule stays fixed because thinning occurs *after* irradiation. Refit the selected model with all counts. This uses no extra scan.

## Results and limits

Each entry is the mean over the twelve paired noise realizations in the program. Relative error divides the phase error norm by the true phase norm. The gain-corrected error permits an oracle optimal real multiplier on the recovered phase, separately for each method. High-band cosine uses the real inner product of the complex Fourier vectors above radial frequency 0.32 cycles/pixel, divided by their norms. It is insensitive to positive gain and tests recovery of Fourier phases as well as relative amplitudes.

| Data | Fit | Relative error | Gain-corrected | High-band cosine |
|---|---|---:|---:|---:|
| Matched | Static | .58226 | .22637 | .97220 |
| Matched | Fixed 2 | .10219 | .10209 | .99296 |
| Mismatch | Static | .55076 | .20347 | .97701 |
| Mismatch | Fixed 2 | .11055 | .10011 | .99327 |
| Mismatch | Selected | .11366 | .10038 | .99327 |
| Undamaged | Static or selected | .04820 | .04812 | .99849 |
| Undamaged | Fixed 2 | .86985 | .21044 | .98087 |

Fixed 2 beats static in all twelve damaged trials in each metric for each forward process. Even the smallest paired improvement in high-band cosine under mismatch is .01349. The blind decision chooses 2 ten times and 1.5 twice under mismatch, and zero in all twelve undamaged trials. These are repeated noise draws on **one** object. The matched and mismatched tests reuse seed numbers and are not independent populations. The code checks intensity normalization, a central derivative and optimizer termination, and prints the paired minima.

## Count dependence and physical scale

For a concrete fluence convention assign the simulation a square pixel of side **1 Å**. This length is an illustrative calibration. The average fluence is $64E/576=E/9$ electrons per square ångström. The high-count example above therefore uses about 11,111 electrons per square ångström. Repeat the mismatched and undamaged trials changing only E, keeping the damage coefficient in **normalized** final-dose units. This varies counting noise at fixed total modeled contrast loss. It does not simulate the dose response of a single material with a known damage cross section.

| E | mean e⁻/Å² | relative RMS, static → selected | gain-corrected | high-band cosine | undamaged nonzero selections / 12 |
|---:|---:|---:|---:|---:|---:|
|270|30|1.498 → 2.119|.972 → .966|.147 → .156|5|
|1000|111|.917 → 1.268|.871 → .847|.354 → .397|1|
|3000|333|.700 → .726|.676 → .623|.633 → .687|0|
|10000|1111|.598 → .374|.427 → .356|.865 → .905|0|
|100000|11111|.551 → .114|.203 → .100|.977 → .993|0|

The gain correction uses truth and cannot be assumed available. At the lowest count the selected phase is less accurate by the primary metric and the damage decision itself is unreliable. [counts.py](counts.py) repeats all fits and thinning decisions. See [counts.txt](counts.txt) for the full results.

In the high-count trial the high-frequency improvement survives removal of a scalar gain bias. The undamaged control shows how a wrong correction can degrade the answer. The demonstration addresses the simulated-specimen test, without claiming that the improvement survives unknown probe evolution, drift, inelastic background variation, phase wrapping, multiple scattering or stochastic restructuring. The single-raster prior and the within-dwell test distinguish it from combining separately reconstructed scans. See the README for earlier dose and space-time approaches.
