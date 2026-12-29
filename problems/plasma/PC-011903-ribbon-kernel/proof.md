# What a three-frame flare-ribbon slope can recover

## What the maximum constrains

For the 25 September 2022 confined flare the reported fastest episode spans **three** IRIS snapshots, with inferred speed $2652\pm1041$ km/s, combined with a conjugate separation speed of 4.6 km/s measured with AIA. IRIS used approximately 1.9 s cadence and 0.3 s exposure. The published ratio is $577\pm259$. All observational inputs here are published measurements by Lörinčík et al. linked in the README. The calculation below is a forward and inverse analysis of their time and speed scales, without a claim to have refitted their pixels.

Even with perfect kernel identification the three-point slope measures a displacement over about 3.8 s, or **17.48 km** of conjugate transverse sweep under that speed assumption. A peak value of $10^4$ sustained over the full interval is inconsistent with the central ratio under an isolated, aligned, immediately emitting tracer. A much narrower $10^4$ peak can be completely consistent. There is no model-independent percentage of the shortfall that can be assigned to cadence. I quantify that statement and show what extra information would change it.

## Magnetic geometry

Use local orthonormal ribbon coordinates. Let $J$ be the field-line Jacobian, $e$ the unit transverse sweep direction and $l$ the opposite ribbon tangent. For a quasi-static mapping denote the projected directional gradient by $n=l^TJe$. A point tracer gives signed along-ribbon speed $vn$, with $v$ the true transverse speed. Thus even before imaging, $|n|\le\|J\|_F=N$. The approximation in the question requires the leading singular direction to dominate and be well aligned at both ends. An independently time-varying map adds $l^T\partial_t F$ in a fixed frame and needs its own bound.

To isolate the measurement effects take the nearly optimal geometry
\[
 (x,y)\mapsto (x,y+S(x)),\qquad n=S'(x)\ge0,\qquad N=\sqrt{2+n^2}.
\]
This is an exact magnetic map. In a slab of height $L$, put $\tan\theta=S/L$ and $\mathbf B=B_0(0,\sin\theta(x),\cos\theta(x))$. Then $\nabla\cdot\mathbf B=0$ and $\nabla\times\mathbf B=\theta'\mathbf B$. Integration from plate to plate gives the displayed map. Thus the examples are realizable by smooth force-free snapshots conserving normal flux. The externally swept illuminated coordinate $x=vt$ models the moving connectivity front in the quasi-static approximation. This tests the inversion, without assuming a dynamical flare simulation.

## From photons to a slope

Let $P$ be a unit-area centered spatial response, $R$ a common temporal response including spread of delays across unresolved strands, $E_e$ the unit box of exposure duration $e$, and $Q(u)$ the brightness yield per unit time of triggering. Then the expected cut image in a frame centered at $t_j$ is
\[
 I_j(s)=\int Q(u)(E_e*R)(t_j-u)P(s-S(vu))du.
\]
Independent additional strands add their images. For full spatial coverage the centroid is $\mu_j=\int S(vu)\,dW_j(u)$ where $W_j$ is the normalized photon weight above. For three equally spaced frames the ordinary least-squares slope is the last minus first centroid divided by $2d$, where $d$ is cadence. With $C_j$ the CDF of $v u$ under $W_j$ and $\widehat v$ the measured separation speed,
\[
 \widehat N_{\rm signed}
 =\frac{1}{2d\widehat v}\int n(x)[C_1(x)-C_3(x)]\,dx .
\]
This follows by integrating $S$ by parts. It is a concrete estimator model for a feature location. A brightest-pixel or threshold track need not even satisfy this favorable centroid relation.

For constant yield and a common response the CDF difference divided by $2dv$ is the convolution of a uniform window of width $2dv$ with the exposure window of width $ev$ and the reflected distribution of delay displacements. It integrates to one. A spatial offset translates the kernel. Therefore cadence measures an average of $n$ times $v/\widehat v$. A constant delay shifts which part of the core is seen. A spread of delays additionally smooths it. A centered spatial PSF alone preserves a fully captured centroid, though it changes blending and peak detectability. For varying yield the exact CDF formula still holds. The apparent speed of a constant-gradient motion can then change because the mean photon times no longer advance with the frame centers. Signed cancellation, misalignment and a biased conjugate speed create still other effects.

## Quantitative discrimination

Use $v=\widehat v=4.6$ km/s, $d=1.9$ s, $e=0.3$ s unless varied. These tests use an isolated feature, common yield and a central speed ratio $2652/4.6$.

* **Cadence alone.** With instantaneous response the weight is exactly $1/(2dv)$ on the inner interval of width $2dv-ev$. There a region with $n\ge N_0/2$ can occupy length at most $2(2dv)\widehat N/N_0$ by positivity. For $N_0=10^4$ this is 2.016 km, scaling linearly if the reported ratio is varied within its uncertainty. Width outside this inner interval is unconstrained by that bound. In particular cadence cannot hide a broad centered core with this large gradient over most of the interval.
* **Calibrated examples.** Set $n(x)=N_0\exp[-(x-b)^2/(2w^2)]$. At $b=0$ with negligible intrinsic delay, solving the actual exposure integral for the observed slope gives full widths at half maximum 9.83 km and 0.947 km for $N_0=10^3,10^4$. With those widths fixed, changing the cadence to 0.5 s gives 948 and 2191. At 4 s the ratios drop to 284 and 274, and at 12 s to 95 and 91. These are counterfactual predictions for the same centered feature with fixed exposure, not a fit to channels with different temperature responses.
* **Offset.** For $w=20$ km the same centered peaks would measure 969 and 9689. Offsets of just 21.04 and 49.01 km respectively restore the observed ratio. Both are smaller than the approximately 240 km binned IRIS pixel scale. The conjugate AIA resolution is coarser. Photon localization can beat a pixel, but this does not locate the magnetic peak independently.
* **Ensemble response.** A Gaussian spread of triggering positions with rms $v\sigma$ replaces $w$ by $W=\sqrt{w^2+v^2\sigma^2}$ and $N_0$ by $N_0w/W$. This is also the effect of a Gaussian spread about a common delay in an aligned ensemble. For the two narrow calibrated examples above, a 2 s spread gives 367 and 379 at the original cadence. A second simple limit is a moving component of constant photon fraction $f$ blended with a stationary component. The centroid motion is then reduced by exactly $f$. For sustained gradients 1000 and 10000 the required moving fractions are 0.577 and 0.0577. If the fractions change, the derivative contains the additional term $\dot f(\mu_{\rm moving}-\mu_{\rm fixed})$.
* **Deposition and selection.** At fixed energy delivered per unit time and fixed ribbon width, the fluence per traversed length scales as $1/(v|n|)$ for a monotone track. Thus the sustained examples receive only 57.7% and 5.77% of the fluence per length of a 2652 km/s track with the same power. Their exposure trails would be 1380 and 13800 km. More precisely, before spatial smearing a uniform-speed exposure has constant linear brightness over its trail, proportional to $Q/(e v |n|)$. A peak threshold discards tracks beyond a yield-dependent speed. Lowering all yields by a common factor changes selection but cancels from the ideal centroid. This separates a visibility bias from a velocity bias.

## What cannot be apportioned, even with noiseless frames

An explicit aliasing construction is stronger than a fit to one slope. Take negligible delay, uniform yield and the same centered PSF. Set $n=b_0$ throughout the three exposure intervals, using $b_0=100$ for illustration. The intervening unsampled gaps each have transverse width $v(d-e)$. In each gap add a nonnegative bump of integral
\[
 A=(2652/v-b_0)dv .
\]
Then the two centroid displacements are exactly 5038.8 km each. Choose the integration constant of $S$ to agree in the first frame. All such maps agree **throughout each exposure**, hence give the same entire three frames, including brightness and spatial profiles. A triangle of height $N_0-b_0$ needs half-width $A/(N_0-b_0)$, giving 0.421 km for $N_0=10^4$ and 0.0417 km for $10^5$, both inside the gaps. For smooth examples use a compact smooth unit-height bump and scale its width inversely with its height to keep the same area. The peak can increase without bound in this model. Wider, lower bumps with the same area give the opposite alternative. One can also start with an arbitrary positive smooth $n$ in a gap, move some of its integrated weight into a narrow interior spike and keep the map unchanged during exposures. The construction concerns measurement ambiguity. It does not assert that an actual flare produces arbitrarily small physical scales.

Thus even aligned samples with a known exposure and perfect photon statistics do not identify the core peak. A broad offset feature or a faint blended one can give the same reported ratio with very little cadence attenuation. The published degradation experiment shows that temporal sampling matters for the fast **detected population**. It cannot uniquely measure the missed core fraction. The energy per area, the response and the offset cannot be assigned independent percentages from this scalar maximum. Treating the reported uncertainty as including those unobserved biases would be unjustified.

For an accuracy criterion, if the normalized convolution window $K$ is calibrated, the tracer isolated, and $n$ has known Lipschitz bound $G$, then for an independently located core $x_c$
\[
 \left|\widehat N\,\widehat v/v-n(x_c)\right|
 \le G\int |x-x_c|K(x)\,dx
\]
for a single positive direction. Correct for the directional projection before comparing to $N$. This gives a falsifiable procedure. Measure conjugate motion in the same time window, estimate alignment and core width from independent field constraints, use exposure and cadence changes on the same passband to test the predicted smoothing, and vary photon threshold and compare response-calibrated channels to test selection and delays. A width incompatible with the positivity bound rules out cadence alone for an aligned feature. Without these extra constraints the identified quantity is the weighted directional motion, with the ambiguity proved above.
