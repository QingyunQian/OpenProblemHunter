# PC-14736 · Optically thin harmonic projections and a failed repetition test at a coronal null

**Partial result.** An observation model and a test of predictive repetition on digitized simulation output. A traveling transient remains possible. This does not classify the emitting mode or distinguish spontaneous from driven reconnection.

The revision tests periods 7.1, 10 and 14, adds a held-out time block and reports the outermost band. The previous uniform 0.04 bound and the escaping-wave identification are withdrawn.

## Forward observable

For a symmetric optically thin line with emissivity $j=n_e^2G(T)$ the intensity and signed centroid are $I=\int j\,dl$ and $V=\int j\,\mathbf n\cdot\mathbf v\,dl/I$. With fixed composition and ideal gas temperature, the first fractional emissivity change is $(2-g)\delta\rho/\rho+g\delta p/p$, $g=d\log G/d\log T$. In particular the adiabatic response vanishes for $g=-3$ at $\gamma=5/3$. Equal opposing line-of-sight velocities cancel in the centroid when emissivities match. An observed zero alone therefore need not mean zero kinetic energy.

## Test of the claimed repetition

Use [Schiavo et al., Fig. 8](https://arxiv.org/pdf/2601.21520) with the extraction and pixel mask in window.py. For positive spine heights separated by 0.025, the $g=0$ proxy is the square of the density relative to its reference, on a plotted cut. It is not an actual line-of-sight integral. Fit this proxy at each height to an intercept, linear trend, sine and cosine at trial period $P$ and its second harmonic through column 814 ($t\simeq29.8$). Write $A_1,A_2$ for the two harmonic moduli and report the apparent phase speed $-(2\pi/P)/\partial_z\arg(c_1-i s_1)$ using a straight-line fit to unwrapped phase. This statistic is unstable near zero slope.

|band|start|P|median A1|median A2|max A2|heights A2>A1|apparent speed|
|---|---:|---:|---:|---:|---:|---:|---:|
|.20–.65|14|7.1|.01412|.06192|.08008|18/19|−.0644|
|.70–1.00|14|7.1|.07334|.03259|.03895|0/13|.0833|
|.70–1.00|17|7.1|.04859|.03039|.04090|0/13|.0889|
|.70–1.00|18|7.1|.03839|.03541|.04913|4/13|.0812|
|.70–1.00|14|10|.09093|.02848|.03858|0/13|.0597|
|.70–1.00|14|14|.10515|.07297|.08077|3/13|.0390|
|1.05–1.50|14|7.1|.07885|.04193|.05105|0/19|−.7333|
|1.05–1.50|16|7.1|.04815|.01604|.02229|0/19|1.0699|

The last two rows show a sign change under moving the start time. The middle band has no preferred period among these trial fits by amplitude at 7.1. The old height-wise bound on the second harmonic also fails. I withdraw both the period identification and the interpretation of the fitted speed as a wave speed.

A transient can generate a phase gradient. For an untruncated pulse $f(t-\tau(z))$, its Fourier transform acquires the factor $e^{-i\omega\tau(z)}$ at every frequency, even without periodic repetition. To check for additional predictive content I fit at each height on $14\le t<22.7$ and predict the remaining approximately one cycle without refitting. Median RMS errors across the 13 heights in the middle band are 0.0303 for a fitted constant, 0.2656 for a linear trend, 0.2441 for trend plus both harmonics and 0.1207 for a constant plus both harmonics without drift. Neither two-harmonic model beats the constant at any of the 13 heights. Extrapolated drift contributes to the error but removing it does not restore the prediction. This is a diagnostic of the chosen templates on one short window, without independent height replicates or a calibrated noise model. It cannot exclude damping, intermittent waves or a superposed pulse. The numerical conclusion concerns this projection alone.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014736/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13942#issuecomment-8231304096) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/fd37f524df522115d209e234282dce77ec093e3d/problems/plasma/PC-014736-null-wave-spectroscopy) · [Sources and checks](README.md)
