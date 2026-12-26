# Exact gain versus side-sample bandwidth for a dispersive XPM link

Fix a receiver in which fetching wavelength-channel samples is the scarce resource. This is a digital computation model with bounded memory traffic, arithmetic, precision and delay. We give a bound for **every** receiver in it, including adaptive selection, and implement two algorithm families at the same budgets. There is no assumption that an optimal receiver is a polynomial.

## Fixed channel and cost

Use independent two-symbol blocks with a guard or cyclic block convention. The detected channel carries independent uniform unit QPSK symbols $X$. A single nonlinear split step precedes a linear dispersive step. Twelve other wavelengths carry independent intensities $I_j\in\{0,1\}$ with $\Pr(1)=p=1/16$ in each slot. Normalize power so the XPM phase $2\gamma L_{\rm eff} P$ of an on pulse is $\pi/2$. Assume negligible walk-off in this step and neglect four-wave mixing. The constant self phase is calibrated away. A random independent carrier slip $Z=\pm1$ with $\Pr(-1)=1/8$ gives the pre-dispersion sample
$$
 Y=X Z i^{\sum_{j=1}^{12}I_j}.
$$
These are explicit discrete phase noise and launch laws. The dispersive step on each target block is $F_2^*\mathrm{diag}(1,i)F_2$ with the two-point unitary Fourier transform. It is a lossless sampled quadratic spectral phase with nonzero dispersion. The two-by-two inverse has entries $(1\pm i)/2$. Ten of twelve intensity streams are available after WDM separation as error-free on/off samples. The two hidden channels have the same launch law. The reference reverses dispersion then applies the best constant linear gain. The performance is effective SNR $1/E|X-\widehat X|^2$, with gain the dB difference from that reference.

The observation bus returns one raw auxiliary intensity at an addressed slot and wavelength per probe. Allow at most $B$ such probes per output symbol ($0\le B\le10$), including all data-dependent preprocessing. Each symbol has its own lane with its own input bank and the two target samples. Auxiliary values cannot be shared between lanes or pre-aggregated for free. Slots and blocks have independent side data. Permit adaptive or randomized address choices, 256 signed 64-bit words of scratch and constant storage per lane, at most 512 scalar additions, subtractions, comparisons, selections, shifts or fixed-point products per lane, and a two-target-sample observation delay with 512 serial processing ticks after block arrival. Count every read of the auxiliary bank against $B$, and budget address operations within the 512 ticks. Static coefficients can depend on the known channel and budget, never on a realized launch block. Use signed fixed point with 56 fractional bits and separate integer indices. The inverse dispersion costs fewer than 20 scalar operations via sums, differences and exact halving. One may just add it back to every lane. No future data or retained interblock state is available.

These choices benchmark sparse interchannel digital backpropagation and cubic Volterra compensation, in the spirit of [subband DBP](https://arxiv.org/abs/2605.14481) and [Volterra equalization](https://doi.org/10.1038/s44172-026-00696-3). The comparisons are implementations for this link, not a translation of dB values measured on other fibers.

## Adaptive converse

Put $v=E Z=3/4$, $\mu=1-p-ip$, $u=|\mu|^2=113/128$. Multiplication by an independent uniform QPSK symbol masks the phase **exactly**. Thus all observed target samples, including their dispersive combinations, are independent of all the intensities and slips. Giving the algorithm exact linear inversion for free can only help the converse. Conditional on a transcript of adaptive reads and the independent random seed, unqueried samples still have their original product law. Indeed the event of following a particular path constrains only values already read, the target observations and the seed.

If $S$ is the set of distinct relevant reads, the exact conditional mean is
$$
 E[X\mid\mathrm{transcript},Y]=Y v\,(-i)^{\sum_{j\in S} I_j}\mu^{12-|S|}.
$$
Its squared modulus is $v^2u^{12-|S|}\le v^2u^{12-B}$. Orthogonal projection bounds every estimator's error from below, even with unlimited arithmetic and precision after these reads. For $B=0$ the conditional mean is linear. For ten reads no additional computation can recover the hidden intensities. Consequently
$$
 G(B)\le 10\log_{10}{1-v^2u^{12}\over1-v^2u^{12-B}},\qquad
 G_{\max}=10\log_{10}{1-v^2u^{12}\over1-v^2u^2}.
$$
The inequality is strictly below $G_{\max}$ for every $B<10$. In particular, no table of trained weights, conditional scheduling rule or reuse of a previously fetched sample evades it.

**Attainment.** Read any $B$ distinct samples and apply the inverse XPM for each active one by a signed component swap. Apply the fixed gain $v\mu^{12-B}$, itself just a constant selected up to signs and swaps since the corrected sample is QPSK. This is one-step backpropagation on the observed subset followed by the optimal residual linear gain. It attains equality. Even allowing more receiver arithmetic makes no improvement.

## How far is the cubic algorithm from the bound?

Expand $\prod_j [\mu+(-1-i)(I_j-p)]$ in orthogonal products. The best constant plus first-order intensity approximation on $B$ streams yields
$$
 \widehat X_3=Yv[\mu^{12}+(-1-i)\mu^{11}
          \sum_{j=1}^B(I_j-p)].
$$
It is cubic in optical fields since each intensity is a squared amplitude. The terms omitted are orthogonal to the retained ones. The explained variance is
$$
 v^2u^{12}\left(1+B{1-u\over u}\right),
$$
using $2p(1-p)=1-u$. Subtract this from one for its MSE. There is equality with the optimum at zero or one read and a strict gap thereafter.

Both implementations can be unrolled. The inverse rotation needs at most two sign changes and two selects per bit in addition to reading, and the cubic method can use a precomputed complex offset for $-Bp$ and add a fixed complex slope conditionally per active bit. With indexing and loading, fewer than 16 scalar ticks per stream plus 40 common ticks suffice. Each uses under 32 words counting samples, temporaries and constants. All coefficients are dyadic with denominator dividing $2^{50}$. No product of two high-precision data words is needed, and even the unscaled sum of ten slope magnitudes plus offset is below 32. Consequently the finite precision, memory and delay restrictions do not relax the attainable comparison.

| Probes | Optimal gain (dB) | Cubic gain (dB) | Headroom (dB) |
|---:|---:|---:|---:|
| 1 | 0.083955 | 0.083955 | 0 |
| 5 | 0.578661 | 0.437011 | 0.141650 |
| 9 | 1.540366 | 0.821328 | 0.719038 |
| 10 | 1.920506 | 0.922967 | 0.997539 |

The [verification program](verify.py) independently sums the binomial phase law, checks the dyadic output grid and evaluates the excess cubic risk by conditioning on the observed Hamming weight. The risk identities use fractions. Only display and the dB transform use floating point.

## Scope

The strict separation uses a bandwidth budget on raw side-sample access. It is not an arithmetic-only lower bound with unrestricted data movement. Independent phase masking, a lumped nonlinear section and noiseless side decisions make this a solvable instance of the [complexity question](https://pure.tue.nl/ws/portalfiles/portal/345464159/Agrell_2024_J._Opt._26_093001.pdf). Distributed nonlinear dispersion, adaptive cross-symbol caching or noisy analog intensity readout would change the inference experiment. For independent unequal phase factors preserving the launch constellation, the same proof chooses the $B$ smallest squared mean phasors first, since those are the largest penalties if left unobserved.
