# Multiresolution limits on a characteristic coronal strand width

## Answer

A characteristic **emission** variance can be defined for a specified isolated population, passband, position and time window. It is a weighted sum of an internal width and a spread of the locations of the luminous plasma. There is no unique elementary transverse heating width recoverable from this quantity, even with perfect deprojection. Also, the published synthetic strand distributions tested here cannot be made identical by any *single* width rescaling between the 24 and 12 km runs. This statement holds even discarding the outer deciles, allowing arbitrary positions inside histogram bins. It rules out a simple empirical collapse of those samples. It does not exclude a convergent population scale at still finer resolution.

### Measurement from an existing 3-D loop

I measured the vector bar coordinates in Figure 11 of Breu et al., arXiv:2501.16293v1. These are synthetic apex profiles from radiative MHD with a 6 Mm wide box and a straightened coronal section of about 50 Mm. For each passband a strand is a connected interval above the authors' mean-intensity threshold. LR, MR, HR use grid spacings of 60, 24, 12 km. These are the model images before adding an observational PSF. Grid spacing is a property of the numerical evolution as well as sampling. A Gaussian subtraction of the grid size is inappropriate.

Extraction uses the vector coordinates of the bars on page 10. For each panel calibrate abscissae by adjacent one-Mm ticks and heights by the baseline and a marked tick five intervals above it. There are 20 equal-width bins per color, with different ranges even in one panel. The legend order is blue LR, green HR, orange MR. Each height is within 0.02 of an integer count. The saved [table](table.dat) gives band, run, two outer edges in Mm, then counts in increasing width. The verifier pads each edge by 0.001 Mm, larger than the observed vector-coordinate rounding. The source data are binned measurements, without independent snapshot identities.

The following are intervals containing the empirical median and 90th percentile **in Mm**. Bounds are rounded for presentation. The table of full results includes means and sample counts.

| Å | LR median | MR median | HR median | MR 90th | HR 90th |
|---|---|---|---|---|---|
|171|0.599–0.801|0.199–0.401|0.199–0.401|1.599–1.801|1.399–1.601|
|193|0.748–0.937|0.355–0.534|0.136–0.267|1.768–1.947|1.557–1.688|
|211|0.730–0.913|0.344–0.518|0.142–0.284|1.889–2.063|1.688–1.830|

The median shrinks decisively in two channels under the last refinement, while a substantial upper tail persists. In particular, for the 211 Å HR population the 90th percentile is at least 1.687 Mm and the median at most 0.285 Mm. A population with a broad tail can have an unresolved or grid-sensitive mode.

### Quantifying the failure of one-scale collapse

Let \(L_g(p),H_g(p)\) be the lower and upper edges of the bin containing rank \(p\) of the empirical distribution for run \(g\). For a putative positive scale factor \(s\) taking the MR quantiles into HR, intersection of the two allowed intervals at every rank requires
\[
 \sup_p\frac{L_H(p)}{H_M(p)}\le s\le
 \inf_{p:L_M(p)>0}\frac{H_H(p)}{L_M(p)}.
\]
Evaluate on the common refinement of the cumulative bin probabilities. Each quantity is constant inside one such interval. Even restricting to \(0.1<p<0.9\), the lower and upper requirements are incompatible.

| Å | necessary lower \(s\) | necessary upper \(s\) | \(W_1\) lower bound at \(s=1\) | at \(s=1/2\) |
|---|---:|---:|---:|---:|
|171|0.8738|0.6695|0.0233|0.1385|
|193|0.9428|0.7397|0.0681|0.1535|
|211|0.8924|0.5484|0.0882|0.1465|

The last two columns are in Mm and use *all* ranks. The one-dimensional Wasserstein distance is the integral of the absolute quantile difference. A lower bound is the integral of
\(\max(0,sL_M-H_H,L_H-sH_M)\).
The two tests represent exact equality in physical units and exact proportionality to grid spacing. The disagreement survives unknown within-bin positions. Sample windows and output cadences differ across runs, and successive widths need not be independent. This is a finite-data discrepancy, without an iid population significance claim, and cannot by itself prove a resolution trend in the underlying continuum equations.

## What a width measures

Let the positive transverse emissivity measure in passband \(b\) be obtained from \(n_e^2 G_b(T,n_e)\) over a selected axial interval, with exposure and path lengths included. For a bundle of emitting volumes label contributions by \(j\), with normalized photon weights \(w_j\), centroids \(c_j\) and transverse covariances \(\Sigma_j\). Use actual emissivity weights. A superposition of *heating rates* need not produce linearly superposed photon counts. The exact second central moment is
\[
 \Sigma=\sum_j w_j\Sigma_j+
 \sum_j w_j(c_j-\bar c)(c_j-\bar c)^t,\qquad
 \bar c=\sum_j w_j c_j.
\]
This follows by adding and subtracting \(c_j\) before squaring. The label can include event, age, branch of a reconnected field line and position in the exposure. For a transverse detector direction \(e\) the projected variance is \(e^t\Sigma e\). A spatially constant normalized PSF and pixel response add their own projected variances by convolution. For example, a top-hat pixel of width \(p\) adds \(p^2/12\). This statement assumes an isolated measurement over the whole feature and a locally straight axis. Inclined curved segments or overlapping loops require using the full sky-projected locations, including the spread of the projected axis. For three registered independent directions, e.g. 0°, 45°, 90° around a common cross section, subtracting instrumental variances determines all three entries of \(\Sigma\). Its eigenvalues give intrinsic principal rms scales for *that population*. A single view cannot do so.

A threshold width is a different statistic. For an isolated Gaussian peak of integrated flux \(F\), uniform background \(I_b\) and observed rms width \(\sigma\), the above-threshold length for level \(I_*>I_b\) is
\[
 w=2\sigma\sqrt{2\ln[F/(\sqrt{2\pi}\sigma(I_*-I_b))]}
\]
when the logarithm is positive, and zero otherwise. A small excess above threshold can give arbitrarily small width for fixed \(\sigma\). For multiple volumes first sum their projected profiles, convolve, then take connected components of the superlevel set. Adjacent peaks can merge, so the count distribution weights surviving components rather than individual current sheets. These rules specify the distribution for a given joint law of luminosities, centroid separations, internal shapes, projection and response. They also explain why a peak in a threshold histogram need not track an rms or a heating scale.

## Separating clustered heating from changing connectivity

Consider an emissivity-weighted location \(X=C+D+U\) in one cross section. \(C\) is an event or initial footpoint-mapping location, \(D\) the change of mapped location over the emissive lifetime, and \(U\) the internal displacement. If centered independent, their covariances add. Without independence add the pairwise cross covariances and transposes, or use the conditional identity above. For a diffusive remapping model conditional on age \(\tau\) the added covariance is \(2\langle\tau\rangle_b K\) for a constant transverse diffusivity tensor \(K\) with no mean drift. A spread of deterministic displacements adds another between-centroid term. The weighting by response and cooling naturally changes the scale between passbands.

There is a strong non-uniqueness even when all projections are available. Take independent Gaussian emissivity kernels with internal covariance \(A\) and total extra covariance \(V\). Assign the initial cluster covariance \(\lambda V\) and the connectivity displacement covariance \((1-\lambda)V\), \(0\le\lambda\le1\). Convolution gives **the same full emissivity image** for every \(\lambda\). Multiplication by the same axial envelope gives identical 3-D emissivities, hence the same maps from all views, with any PSF and threshold. Even \(A\) can be traded against \(V\) while maintaining positivity. Thus imaging alone cannot infer which process caused the spread. The verifier directly projects a numerical example with internal standard deviations 35 and 20 km and obtains intrinsic projected widths 144–173 km over six angles. A Gaussian 80 km rms response raises these to 165–191 km.

A discriminating simulation measurement is to tag the emitting plasma by heating event and age, trace its initial and later mappings into a common slice and compute the emissivity-weighted covariances and cross terms above. Recompute the synthetic images first with later mappings held at their initial positions and then with initial centroids coincident, preserving weights, internal kernels, PSF and threshold. The differences are geometric contributions conditional on those weights. Re-evolving with changed heating would also change the weights. For observations compare deconvolved variances at several response delays for the *same* isolated feature, checking for a common intercept and a positive slope in age after removing deterministic motion. A slope inconsistent with \(2K\) rejects constant diffusive spreading. It need not exclude more complex changes in connectivity.

The existing simulation histograms constrain apparent distributions, not plasma histories. Their fine-grid core and broad tail, together with the projection identity and equal-image construction, delimit the claim. There is a measurable transverse extent for a specified emitting feature, but neither a universal elementary strand diameter nor a unique partition between clustered heating and changing connectivity follows from the widths.
