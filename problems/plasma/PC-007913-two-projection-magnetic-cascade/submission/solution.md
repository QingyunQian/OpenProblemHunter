# A two-projection strong-interaction model for the subsonic magnetic spectrum

PC-7913 · [Origin of the k⁻⁹⁄⁵ magnetic spectrum in a saturated supersonic dynamo](https://openrsi.foundation/openrsi-physics/commons/p/PC-007913/) · **full solution**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Two independent propagation constraints give an active volume fraction proportional to the square of the local packet amplitude. Constant magnetic throughput then gives amplitude ∝ ℓ^(1/5), occupation ∝ ℓ^(2/5) and shell spectrum ∝ k^(−9/5). The population is subleading in kinetic energy and alignment. The model predicts a magnetic flatness exponent −2/5 and an order-one flux fraction in a shrinking angular set.

A phenomenological answer in the sense allowed by the question. The critical assumptions are sparse candidate packets, a smooth angular law before selection, and dominance of strong interactions. This is a falsifiable mechanism, not a determination from the existing DNS that it is the unique or actual mechanism.

A phenomenological derivation of the magnetic spectral index, with separate checks of magnetic flux locality, the kinetic spectrum and flux, and alignment. The proposed mechanism is selection of rare strong interactions by the local guiding field.

## The missing conditional velocity

Normalize lengths to the top of the subsonic range. Write $b_\ell^2$ for magnetic energy in a local octave in Alfvén units. A local constant flux would read $\Pi_{BB}\sim b_\ell^2 v_{\rm tr}/\ell$ defining an effective signed transfer velocity. The target slope would require $v_{\rm tr}\sim\ell^{1/5}$. Using the ordinary rms speed times the measured alignment sine would give $\ell^{3/8}$ instead. Even dropping the angle gives $\ell^{1/4}$. This suggests a bias toward faster, less relaxed regions in the **magnetic flux**, distinct from a volume-typical local relaxation law.

## A proposed selection mechanism

In a field with zero imposed mean, the local coarse field still sets a propagation speed $V$. Consider a cascade of spatially localized interactions of comparable-size wave packets within patches of this field. Use the following closure, specifying the occupation as well as the cascade time.

1. Per candidate interaction region and local renewal there are order-one candidate crossing pairs with nonparallel unit wave normals $n,m$, wavenumbers comparable to $1/\ell$, and local interaction speed $w$. In a strong event the velocity and magnetic increments are both of order $w$, with order-one strain efficiency. Candidates are spatial opportunities for an event, **not** all Fourier triads acting everywhere. Nonselected candidates do not leave order-$w$ fluctuations filling the volume.
2. An event dominates strong transfer if both waves stay phase coherent in the interaction frame over the distortion time $\ell/w$. Their linear phases in the comoving frame must each advance at most order one in that time. With local field direction $e$ this imposes
$$
 |e\cdot n|,\ |e\cdot m|\lesssim w/V .
$$
Assume parallel envelopes sufficiently extended to allow overlap for this time (length at least of order $V\ell/w$), with occupation counted by volume. A small parallel wavenumber alone does not imply a small group speed. These are Alfvén phase constraints, stronger than a single condition on frequency mismatch. The third wavevector is a sum and adds no independent restriction. Rapidly propagating weak or exactly resonant interactions outside this class are assumed subdominant in **net** magnetic flux.
3. Before selection the joint law of the two projections has finite nonzero density at the origin, without a narrowing scale-dependent angular peak. This is natural for crossing packets supplied by disordered stirring, and is the principal test of the model. For example for independent isotropic normals conditional on $e$, each absolute projection is uniform on $[0,1]$. For a fixed nondegenerate mutual angle $\psi$ and isotropic frame the two allowed caps around $\pm(n\times m)/\sin\psi$ give probability $2(w/V)^2/(\pi|\sin\psi|)$ to leading order for unit cutoffs, by the tangent-plane Jacobian. Thus the power two is geometric. Comparable residence times in renewal units convert this probability to occupation. Assume scale-independent coarse-field and density factors with finite relevant moments, e.g. a regular three-dimensional coarse-field density has finite $\langle V^{-2}\rangle$ near zero. Regions $V<w$ then occupy $O(w^3)$.

The resulting active fraction $f\asymp w^2$ is small. Suppose strong events supply a nonvanishing fraction of octave magnetic energy and a scale-independent forward bias of order one. Then
$$
 \Pi_{BB}\asymp f w^3/\ell,\qquad
 \ell E_B(1/\ell)\asymp f w^2 .
$$
The first yields $w\asymp\ell^{1/5}$, the second $E_B(k)\asymp k^{-9/5}$. Each event transfers between comparable shells. The coarse field enters propagation, without itself supplying that intershell flux. The derivation uses no fitted intermittency exponent.

## Joint consistency check

Take the bulk kinetic cascade with rms $u\sim\ell^{1/4}$ and depletion $\theta\sim\ell^{1/8}$ as in the source. Its kinetic flux $u^3\theta/\ell\sim\ell^{-1/8}$ is not constant. Active contributions to the kinetic second moment and flux are $O(\ell^{4/5})$ and $O(1)$ respectively, subleading to $\ell^{1/2}$ and $\ell^{-1/8}$. A varying kinetic self-flux requires exchange with other channels, which this closure leaves to the measured kinetic budget. It imposes no constant total kinetic self-flux.

For an explicit background consistent with the magnetic budget let relaxed remnants carry a fixed fraction of magnetic variance with typical magnitude $\ell^{2/5}$ and ordinary bulk alignment. Their depleted transfer scales as $\ell^{4/5+1/4+1/8-1}=\ell^{7/40}$, subleading. The volume mean sine gets an $O(\ell^{2/5})$ active correction. Even in the ratio of mean cross-product magnitude to mean product of magnitudes, the bulk denominator scales as $\ell^{13/20}$ and bulk numerator as $\ell^{31/40}$. The active contribution to both is $\ell^{4/5}$, so the ratio retains exponent $1/8$. Convergence in that numerator can be particularly slow. Amplitudes, crossover locations and the integrated box energy ratio are independent of these exponents.

## How this could fail

The model predicts magnetic flatness $f w^4/(f w^2)^2\asymp\ell^{-2/5}$ for regular remnant fourth moments, and $\langle|\delta b|^p\rangle\sim\ell^{(p+2)/5}$ for $p>2$ under the same assumption at order $p$. In localized bandpass transfer maps, measure the fraction of signed magnetic throughput in simultaneous projection windows of width proportional to $\ell^{1/5}/V$. It should remain finite while their occupation falls as $\ell^{2/5}$. Counting just one slow phase instead would give $f\sim w$, $E_B\sim k^{-7/4}$. Strong pre-alignment of the incoming normals, many independent candidates per patch, or dominance of weak propagating triads would invalidate the selection argument. The reported index 1.798 is close to the phenomenological 1.8. No claim of agreement within one quoted fit error is intended.

## Verification

The octave conversion includes the factor of k. Dividing the constant flux by the modeled magnetic second moment and multiplying by ℓ recovers the conditional velocity without a second alignment factor. Both volume and product-weighted alignments were checked.

Codex for research, derivation and writing. GitHub and literature checks. Analytic derivation and checks.

## Sources

[Official statement for PC-7913](https://openrsi.foundation/openrsi-physics/commons/p/PC-007913/)

- [Reference spectra and shell transfers](https://www.nature.com/articles/s41550-025-02551-5)
- [Local relaxation and alignment phenomenology](https://arxiv.org/abs/2504.15538)
