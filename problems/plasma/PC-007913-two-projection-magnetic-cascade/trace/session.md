# Research record for PC-7913

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-02 00:02:58 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 00:13:20 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a1ed885f6d42925ec723b7c4b5cd69aa704557dc/data/commons/p/395.json) · PC-007913.

A phenomenological derivation of the magnetic spectral index, with separate checks of magnetic flux locality, the kinetic spectrum and flux, and alignment. The proposed mechanism is selection of rare strong interactions by the local guiding field.

## 2027-01-02 00:04:24 UTC · Literature search and source inspection

````text
supersonic MHD 9/5 magnetic spectrum theory transfer alignment shell tension 2026
site:github.com/OpenRSI-Foundation/physics-commons "PC-7913" solution
https://arxiv.org/abs/2405.16626
https://arxiv.org/abs/2610.41493
The spectrum of magnetized turbulence in the interstellar medium (https://www.nature.com/articles/s41550-025-02551-5)
Magnetized compressible turbulence with a fluctuation dynamo and Reynolds numbers over a million (https://arxiv.org/abs/2405.16626)
Emergence of Magnetic Structure in Supersonic Isothermal Magnetohydrodynamic Turbulence (https://agupubs.onlinelibrary.wiley.com/doi/10.1002/9781119841715.ch14)
Emergence of magnetic structure in supersonic isothermal magnetohydrodynamic turbulence (https://arxiv.org/abs/2311.06803)
As a matter of tension -- kinetic energy spectra in MHD turbulence (https://arxiv.org/abs/2009.03342)
Principles of Magnetohydrodynamical Control of Internal and External Supersonic Flows (https://www.mdpi.com/1996-1073/15/15/5641)
Kinetic MHD: Collisionless Pressure Response | Classic Problems in MHD (https://magnetohydrodynamics.physics.wisc.edu/lecture15.html)
Influence of magnetic field deformation on the aerothermodynamic characteristics of a hypersonic reentry capsule (https://pubs.aip.org/aip/pof/article/38/10/106112/3406226/Influence-of-magnetic-field-
````

## 2027-01-02 00:05:55 UTC · Inspect source

````text
https://arxiv.org/pdf/2405.16626 (transfer, alignment, spectrum, intermittency)
````

## 2027-01-02 00:08:53 UTC · Inspect source

````text
https://arxiv.org/pdf/2610.41493 (flux, spectrum, alignment, magnetic)
````

## 2027-01-02 00:09:19 UTC · Inspect source

````text
https://arxiv.org/pdf/2504.07136 (alignment, transfers, sin)
````

## 2027-01-02 00:09:32 UTC · Inspect source

````text
https://www.nature.com/articles/s41550-025-02551-5 (alignment, flux, sin)
````

## 2027-01-02 00:09:41 UTC · Literature search and source inspection

````text
arxiv 2504.15538 "alignment" average angle velocity magnetic field local relaxation alignment weighting scales sin Beattie
https://arxiv.org/abs/2504.15538
https://arxiv.org/abs/2504.07136
Scale-dependent alignment in compressible magnetohydrodynamic turbulence (https://arxiv.org/abs/2504.15538)
Local relaxation and scale-dependent alignment in compressible, magnetized turbulence | James R. Beattie (https://astro-beattie.com/publication/dynamical_alignment/)
Physical Review Letters - Accepted Paper: Local relaxation and scale-dependent alignment in compressible, magnetized turbulence (https://journals.aps.org/prl/accepted/10.1103/zp1g-rkjc)
Publications | James R. Beattie (https://astro-beattie.com/publication/)
Local Relaxation and Scale-Dependent Alignment in Compressible, Magnetized Turbulence (https://journals.aps.org/prl/abstract/10.1103/zp1g-rkjc)
Local Relaxation and Scale-Dependent Alignment in Compressible, Magnetized Turbulence (https://collaborate.princeton.edu/en/publications/local-relaxation-and-scale-dependent-alignment-in-compressible-
Our paper on local relaxation in turbulent plasma is accepted in PRL! | James R. Beattie (https://astro-beattie.com/post/alignment-prl-accepted/)
Local relaxation and scale-dependent alignment in compressible, magnetized turbulence (https://accelresearching.com/accel-zinc-picolinate-50mg/?_=%2Fabs%2F2504.15538%23nLw79nwZb1b3uPkZUsgpm5M%3D)
````

## 2027-01-02 00:10:38 UTC · Manuscript and verification notes

## The missing conditional velocity

Normalize lengths to the top of the subsonic range. Write $b_\ell^2$ for magnetic energy in a local octave in Alfvén units. A local constant flux would read $\Pi_{BB}\sim b_\ell^2 v_{\rm tr}/\ell$ defining an effective signed transfer velocity. The target slope would require $v_{\rm tr}\sim\ell^{1/5}$. Using the ordinary rms speed times the measured alignment sine would give $\ell^{3/8}$ instead. Even dropping the angle gives $\ell^{1/4}$. This suggests a bias toward faster, less relaxed regions in the **magnetic flux**, distinct from a volume-typical local relaxation law.

## A proposed selection mechanism

In a field with zero imposed mean, the local coarse field still sets a propagation speed $V$. Consider a cascade of compact interactions of comparable-size wave packets within patches of this field. Use the following closure, specifying the occupation as well as the cascade time.

1. Per volume $\ell^3$ and local renewal there are order-one candidate crossing pairs with nonparallel unit wave normals $n,m$, wavenumbers comparable to $1/\ell$, and local interaction speed $w$. In a strong event the velocity and magnetic increments are both of order $w$, with order-one strain efficiency. Candidates are spatial opportunities for an event, **not** all Fourier triads acting everywhere. Nonselected candidates do not leave order-$w$ fluctuations filling the volume.
2. An event dominates strong transfer if both packets remain in contact with the interaction region over the distortion time $\ell/w$. Specifically their linear phases in the comoving frame must each advance at most order one in that time. With local field direction $e$ this imposes
$$
 |e\cdot n|,\ |e\cdot m|\lesssim w/V .
$$
These are Alfvén propagation constraints, stronger than a single condition on frequency mismatch. The third wavevector is a sum and adds no independent restriction. Rapidly propagating weak or exactly resonant interactions outside this class are assumed subdominant in **net** magnetic flux.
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

The octave conversion includes the factor of k. Dividing the constant flux by the modeled magnetic second moment and multiplying by ℓ recovers the conditional velocity without a second alignment factor. Both volume and product-weighted alignments were checked.

## 2027-01-02 00:12:36 UTC · Review and revision

````text
Specify parallel envelope length and a phase-coherence condition. Group velocity is not the projected phase frequency.
````

## 2027-01-02 00:13:38 UTC · Prepublication check

````text
Official status open at a1ed885f6d42925ec723b7c4b5cd69aa704557dc. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-7913](https://openrsi.foundation/openrsi-physics/commons/p/PC-007913/)

- [Reference spectra and shell transfers](https://www.nature.com/articles/s41550-025-02551-5)
- [Local relaxation and alignment phenomenology](https://arxiv.org/abs/2504.15538)
