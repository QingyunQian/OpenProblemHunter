# Solar rotation gaps in 28 years of the OMNI magnetic trace spectrum

## Result for a specified all-wind record

In hourly near-Earth OMNI2 from 1998 through 2025, **the inter-harmonic powers do not maintain the same $1/f$ normalization through or below the solar rotation band**. Take $f_0=1/(27.2753\ {\rm days})=4.24343\,10^{-7}$ Hz. The diagnostic is
$$
 C(f)=f\,[P_{B_x}(f)+P_{B_y}(f)+P_{B_z}(f)] .
$$
It is constant for a $1/f$ trace and has units nT$^2$ per natural logarithmic frequency. The upper reference $10$–$20 f_0$ has mean 7.0091 nT$^2$ and a two-half paired log contrast of $-0.037$ with a block interval $[-0.085,0.011]$. The low-frequency deficit grows across the sequence of rotation gaps.

| Band in units of $f_0$ | Mean $C$ (nT$^2$) | Interpretation |
|---|---:|---|
| 0.22–0.60 | 0.3830 | below rotation |
| 0.70–1.30 | 10.0533 | includes fundamental |
| 1.30–1.70 | 1.4956 | first gap |
| 1.90–2.10 | 15.2184 | includes second harmonic |
| 2.30–2.70 | 2.4118 | second gap |
| 3.30–3.70 | 3.0195 | third gap |
| 4.30–4.70 | 4.4459 | fourth gap |
| 5.30–5.70 | 4.9521 | fifth gap |
| 6.30–6.70 | 5.3336 | sixth gap |
| 7.30–7.70 | 5.2610 | seventh gap |
| 8.30–8.70 | 6.3437 | eighth gap |
| 9.30–9.70 | 6.3885 | ninth gap |
| 10–20 | 7.0091 | high reference |

**Dependence on normalization.** Keep the same nine low gaps and the .30 collar. Recompute the spectrum through $60f_0$ and take three different factor-of-two reference bands. For each, scan the nine gap centers from the ninth downwards until their pooled total first falls below 80% of that reference. The table lists the last passing center and the next lower, failing center. All passing windows here also lie below 120%. There is no test of uninterrupted coverage between the ninth gap and a more distant reference band.

|Reference in $f_0$|Mean $C$|Sub-rotation ratio|First-gap ratio|Last pass (μHz)|Next failure (μHz)|
|---|---:|---:|---:|---:|---:|
|10–20|7.0091|.0546|.2134|3.607|3.183|
|20–40|6.3456|.0604|.2357|2.758|2.334|
|30–60|5.7628|.0665|.2595|2.334|1.910|

The first gap and sub-rotation band are deficient in all 14 blocks under each reference. The corresponding mean paired log ratios in the first gap are −1.584, −1.517 and −1.428. These tests overlap. The dependence on normalization prevents assigning one break frequency. Even perfect agreement in a **total** gap power gives no positive lower bound on its broadband part without independently bounding the rotational wings. The earlier 3.61 μHz statement is restricted to the first row and to the sum of contributions. The difference between the first two large peaks and the intervening gap explains why broad bins carrying the peaks can obscure the turnover. Including the peaks from 1 through 10 gives mean $C=5.8101$, much closer to the reference than the first gap. No selection by wind speed was made, so this is an independent all-wind test, with no claim to reproduce a slow-wind-only estimate or a particular spacecraft's sampling.

## Data and estimator

Download the 28 annual NASA SPDF low-resolution hourly OMNI2 files, preserving their order. Read fixed-width GSE columns 13–15 (nT) and verify every timestamp. Of 245448 hours, 378 have at least one missing field component. The longest gap is 28 hours. The script prints the combined input SHA-256 so that future archive revisions are detectable. It caches input files in a local directory called **omni** on the machine running the analysis. No proprietary data, spacecraft credentials or manually edited arrays are required.

Divide into fourteen non-overlapping calendar pairs. In each subtract the valid-data component means and linearly interpolate missing vectors, extending the nearest value at a block edge. For each component and four unit-norm discrete prolate spheroidal tapers, use time–bandwidth product 2.5 and the positive-frequency periodogram
$$
 P_{jk}(f)=2\Delta t\left|\sum_m w_k(m)B_j(m)e^{-2\pi i f m\Delta t}\right|^2.
$$
Average over tapers and sum over components. The nominal half-bandwidth $2.5/T$ is about $0.093 f_0$. Analyze $C$ at natural Fourier frequencies, taking its arithmetic mean over bins in each indicated window. Give each calendar block equal weight. This tests the constant-$C$ prediction directly. It does not require estimating a continuous slope from the heights of adjacent rotational peaks.

## Rotation broadening and identification

Separate a collar of half-width $w f_0$ around **every** harmonic. The gap sample is $[j+w,j+1-w)$ in units of $f_0$. Use $w=0.30$ and repeat with 0.20 and 0.40. This masks a range wider than the spectral window, leaving room for rotation-rate variation, finite stream lifetime and variability of recurrent structures. The below-rotation sample stops 0.40 below the fundamental. A four-year variant uses six tapers with product 3.5. A missing-data variant replaces missing centered entries by zero and divides each spectrum by the valid taper energy.

There is no assumption that all harmonic power has compact support inside a collar. For a nonnegative additive decomposition into broadband and broadened rotational spectra, window convolution has nonnegative weights. The measured power in a gap therefore **bounds the broadband contribution from above** in that window in expectation. A residual tail in a low gap only lowers the continuum estimate. High-frequency contamination matters in the opposite direction. Let the high reference have contaminant fraction $h$ and a low gap have total level $C_g$. A common broadband plateau through both requires
$$
 h\ge 1-\frac{C_g}{C_{\rm ref}}
$$
up to the known spectral-window response, sampling scatter and gap treatment. At the observed levels the necessary fractions are 78.7% for the first gap and 94.5% below rotation. Restricting the high reference itself to the ten central inter-harmonic windows gives 7.0158 and ratios 0.2132 and 0.0546. This makes the scale of the unresolved-wings hypothesis explicit. Arbitrarily broad high-order rotational envelopes could in principle make a much smaller common baseline. Without a linewidth or amplitude constraint, the exact decomposition is underdetermined.

A deterministic null check computes the expected multitaper spectrum for a complete periodic process with independent Fourier powers proportional to $1/|f|$ and zero DC. Circularly convolve those powers with the mean squared taper transform normalized to unit sum. The expected $C$ relative to a unit plateau is 1.02480 below rotation, 1.00326 in the first gap and 1.00039 at the high reference, for either two-year length. The window alone biases these low estimates slightly upward in this test.

## Uncertainty and checks

For a low band, form natural log ratios of its mean $C$ to the same block's reference. Report $\bar z\pm t_{0.975,n-1}s_z/\sqrt n$. These are descriptive paired intervals, nominally 95% under independent Gaussian block contrasts. They do not assume independent neighboring Fourier ordinates. Long solar cycles can correlate blocks and no family-wise coverage is claimed.

* First gap, two-year blocks, nominal collar gives $-1.584$ with interval $[-1.722,-1.447]$. The mean log contrasts are $-1.480$ and $-1.611$ at the narrower and wider collars. Below rotation the contrast is $-2.957$ with interval $[-3.073,-2.841]$.
* Both low samples lie below the reference in all fourteen blocks. The first-gap geometric ratios are 0.2224 and 0.1891 in the first and second halves of the record.
* Four-year blocks give $-1.563$ in the first gap and $-2.982$ below rotation. Replacing interpolation by zero filling with valid-energy normalization gives $-1.586$ and $-2.955$ on the two-year blocks.

The inference concerns the recorded all-wind trace. Hour averaging, spacecraft changes, solar-cycle mixtures and the unresolved wings limit any claim about a universal plasma power law. The rerun locates a deficit in total gap-window power. The common-continuum test is one-sided and conditional on contamination of the high band.
