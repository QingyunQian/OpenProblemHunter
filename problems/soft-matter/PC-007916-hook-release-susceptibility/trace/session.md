# Revision log · PC-7916

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision · 2027-01-02 02:19:54 UTC

[Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/18704#issuecomment-8295396790)

I recast the force threshold as engagement at a common contact barrier with geometry-dependent loading. I restricted the slope argument to iso-stress averaging, included the Wyart–Cates counterexample, and distinguished continued arrivals during arrest from alternating renewal. The revised dilute bridge covers both saturation limits. Reproducible readings of Figs. 2, 5 and 6 give two positive secant deficits and a sign failure near normalized packing 0.96. I report that failure and the calibration choices explicitly.

Run the standard-library calculation on symbols.txt for the two plateau limits, the marker ranges, viscosity ratios, two stress windows and extremal sensitivity. To reproduce the marker summary from the cited arXiv PDF, save that PDF as brown.pdf and run `python3 digitize.py brown.pdf` with PyMuPDF and NumPy. The printed values are approximate graph readings, not raw data.

Run from this directory.

```sh
python3 blocking.py
```

## Current revision and evidence

## What can activate a constraint?

The two shapes use the same material and the same PEG liquid. Brown et al. report a hooked length near 198 micrometres, transverse width 20.6 and hook extension 23 micrometres (Sec. II.1). A transverse rod can seat behind a lip. Count a pair once if removal requires reversal of rotation or opening a gap at fixed neighbors, beyond the mere existence of a compressed contact. This is an extra constraint on a specified local rearrangement. A single compressive contact on a smooth convex side does not provide that particular catch.

Suppose draining the last gap to frictional contact requires overcoming a short-range repulsion $F_*$ common to both materials. This is a hypothesis about a contact barrier, not a measurement of the PEG surface forces. A load transmitted with effective area $A$ gives a normal force of order $\tau A$. For example a hydrodynamic torque $c\tau L^3$ balanced at an effective arm $b_\perp$ gives $A=c L^3/b_\perp$, with the orientation and local load share in $c$. Engagement requires a suitable crossing **and** $\tau A>F_*$. Thus the conditional median threshold is $F_*/\mathrm{median}(A\mid\text{seat})$ for a continuous distribution with fixed $F_*$. Straight contacts can have the same barrier and different conditional load arms or no retaining seat at all. There is no requirement for a new material force or even a shifted onset. Uniformly scaling particle size at fixed force and geometry would give an inverse-square stress scale. Neither gap hydrodynamics alone without a force or time scale nor the dimensions in the micrograph determine the value in Pa.

Release in the proposed model occurs by another rearrangement, with a fixed mean duration in an external collision clock. No release threshold enters. A higher release rate alone at fixed birth rate would have the opposite effect on the viscosity.

## The averaging rule and two clocks

Let $x=\phi/\phi_c$, using the yield point for each shape. Write $e=\partial\log\dot\gamma/\partial\log\tau=1-\partial\log\eta/\partial\log\tau$. Model layers in series at common shear stress, with equally weighted strain rates, rate $\dot\gamma_0$ when free and zero while caught. Neglect stress redistribution and any bias in the rate of the free layers. Equivalently use this as a time average of a local on/off process at controlled stress. Then
$$
\dot\gamma_h=P_0\dot\gamma_0,\qquad
R=\eta_h/\eta_0=1/P_0,\qquad
e_0-e_h=\partial_{\log\tau} B,\quad B=-\log P_0 .
$$
Only under this factorization does a stress-independent availability drop out of the slope. Even a stress-independent shape factor in the free viscosity would shift $\log R$ by a constant at fixed $x$, so equating its absolute value with $B$ is a stronger check.

For a counterexample take the Wyart–Cates interpolation (their Eqs. 3–4) with constant stress-to-pressure ratio, $J=\phi_0(1-f)+\phi_m f$, and $\eta\propto(J-\phi)^{-\beta}$. With $f'=d f/d\log\tau$,
$$
e=1-\beta(\phi_0-\phi_m)f'/(J-\phi).
$$
Even at common $\phi/\phi_m$ and common $f$, changing the geometric ratio $\phi_0/\phi_m$ changes this expression. Thus there are competing explanations for a slope change.

There are also two distinct count predictions.

* If neighboring regions keep shearing, new rods can hit the exposed ends even during local arrest. In the dilute independent-hit approximation with Poisson arrivals at rate $b$ throughout and independent lifetimes of mean $1/d$, thinning past arrivals by their probability of survival gives a Poisson population of mean $m=b/d$. Then $B=m$. This needs an external clock, a target that remains accessible and enough independent seats in the region. A two-ended rod by itself is not an infinite-capacity target.
* If local shear supplies the hits and stops when blocked, the process alternates between mean free time $1/b$ and mean occupied time $1/d$. Now $P_0=1/(1+b/d)$ and $B=\log(1+b/d)$. The mean occupied count is $1-P_0$. More generally determine $B$ from the observed void probability.

In either case the integral of the inverse-slope deficit from $\tau_1$ to $\tau_2$ against $d\log\tau$ equals $\log[R(\tau_2)/R(\tau_1)]$ and, under the averaging rule, $B_2-B_1$. Only the first case equates this with a change in mean count. Testing arrivals conditional on an already blocked region separates the two. For example $R=39$ would require about 3.66 simultaneous obstructions on average in the first model or occupied-to-free time ratio 38 in the second.

## Explicit density and stress dependence

Here is a deliberately simple calibrated example for the independent-hit case. We keep the critical fractions 0.35 and 0.34 fixed. For $x\ge0.8$ take $g(x)=\min(e_s,2.4(1-x)^{0.74})$ as a convex reference. The exponent is the fixed-endpoint fit in Brown et al. Sec. III A. The amplitude is rounded to match an inverse slope about 0.71 at $x=0.806$ for the straight rods. Use $e_0=g$ there and for lower $x$ set
$$
e_0=(1-t)e_s+t g(0.8),\qquad t=\max(0,(x-0.60)/0.20).
$$
This is a bridge to a viscous plateau $e_s=1$ or an inertial one $e_s=2/3$. There is no use of the fitted power law at the dilute points.

Assume that, conditional on a potential rearrangement, the number of suitable neighboring geometries is Poisson with mean $9(x-0.57)_+$, representing a first-order increase of crowded encounters above a threshold. At least one such neighbor occurs with probability $h=1-\exp[-9(x-0.57)_+]$. To specify how many *extra* restrictions these opportunities can supply, take their fully activated mean per region to be $L e_0 h$, where $L=\log(\tau_+/\tau_-)$. This constitutive assumption makes the number proportional to the convex log rate increase available to suppress across the window. It limits the effect as the convex material itself approaches arrest. It does not follow from the Poisson law. Take the log engagement stress of these opportunities uniform between $\log\tau_-$ and $\log\tau_+$. Equivalently use a log-uniform range of the conditional load factors at fixed barrier. Independent thinning gives
$$
B=m=e_0 h\,\mathrm{clip}(\log(\tau/\tau_-),0,L).
$$
Within that window the predicted inverse slope is $e_h=e_0(1-h)$ and the requested direct slope is its reciprocal on the flowing branch. Outside it the deficit vanishes. Under the alternating clock with the same attempted load $b/d=m$, the deficit would be smaller by $1/(1+m)$. Residence or arrival measurements can therefore falsify either implementation.

The rounded parameters 9 and 0.57 describe the drop between about 0.60 and 0.81 in Fig. 6. We choose 0.025 Pa as the effective lower scale to give $R$ of order ten at 1 Pa near $x=0.81$, and take $\tau_+=30$ Pa for the illustrated rising range. These are illustrative choices from the figures, not independent predictions or identified microscopic constants. The viscous model crosses $e=0.2$ at $x=0.728$ for hooks and 0.965 for straight rods. The inertial version gives 0.704 and 0.965. The edge calculation now uses the bridge whenever the root falls below 0.8.

## Checks against Figs. 2, 5 and 6

Use the vector symbols in the arXiv PDF. The optional extraction script takes marker centers, including the centroid correction for triangles. For Figs. 2 and 5 the plotted 1 Pa and 1 Pa s coordinates in top-down PDF points are respectively $(153.872,192.268)$ and $(414.664,459.472)$, with absolute decade spacings $(31.614,21.650)$ and $(29.549,20.605)$. For a target stress take median viscosity within 0.045 log10 units, pooling any overlapping sweeps. Treat these as approximate readings. The exact stress locations differ slightly between symbols. Use the same stress endpoints for each nominal pair. The pairs differ by up to 0.009 in $x$, a real limitation near a singularity.

| Straight, hooked volume fractions | $x_0,x_h$ | $R(1)$ | $R(10)$ | $e_0-e_h$ over 1–10 Pa | Model $R(1),R(10)$ | Model deficit |
|---|---|---:|---:|---:|---:|---:|
| .282, .277 | .806, .815 | 10.12 | 38.69 | .583 | 9.60, 39.39 | .613 |
| .325, .314 | .929, .924 | 3.74 | 5.95 | .201 | 3.55, 7.82 | .343 |
| .336, .326 | .960, .959 | 5.94 | 3.94 | −.178 | 2.25, 3.73 | .220 |

The table uses the viscous model at $x_h$. The experimental column is $\log_{10}(R(10)/R(1))$. For example the first pair gives median viscosities about 0.100 and 1.01 Pa s at 1 Pa, then 0.195 and 7.55 Pa s at 10 Pa. Thus $\Delta B\simeq1.34$ under the stated rule. Changing the decade to 3–30 Pa gives deficits .626, .255 and −.123. Using extrema in each 1–10 Pa endpoint bin gives ranges [.521,.676], [.073,.359], [−.301,−.010]. These measure sensitivity to symbol choice only. The last pair **contradicts** an engagement-only positive deficit in this window. Its straight-rod secant already has negative $e_0$, outside our increasing-branch approximation. The ratio scale alone would miss this failure.

Fig. 6 gives a separate check of what the fitted exponents look like. The blue crossed markers near $x=0.595,0.668,0.742,0.809,0.861$ give approximately 0.67–0.74, 0.37, 0.17–0.32, 0.07–0.25 and 0.005–0.046. Reading $x$ directly from that plot avoids forcing agreement with rounded legend fractions. The corresponding viscous predictions are 0.80, 0.37, 0.17, 0.082 and 0.041. The first is too high and the inertial prediction there is too low. The sign and scale of the broadening at moderate packing look plausible within this calibration. Very near jamming some fitted values are negative. Brown et al. also use a separate yield and thinning contribution in Eq. 3 when needed, so a common-window secant and their fitted thickening exponent need not agree.

To test the explanation independently one would need to measure catch lifetimes, the distribution of $\tau A$ at engagement, and the void fraction at matched $x$. A slope change without a corresponding void change after controlling for the free rate would reject the mechanism as modeled here.

```text
saturation 1.0000  edges e=0.2 straight 0.9652 hook 0.7277
x e0 predicted_eh symbol_range
0.5945 1.0000 0.8021 +0.6737 +0.7390
0.6683 0.9076 0.3747 +0.3673 +0.3692
0.7421 0.8077 0.1716 +0.1706 +0.3184
0.8090 0.7050 0.0820 +0.0718 +0.2487
0.8607 0.5581 0.0408 +0.0048 +0.0457
0.9196 0.3716 0.0160 -0.1155 +0.0314
0.9521 0.2533 0.0081 +0.0022 +0.0022
0.9798 0.1337 0.0033 -0.1549 -0.1549
saturation 0.6667  edges e=0.2 straight 0.9652 hook 0.7038
x e0 predicted_eh symbol_range
0.5945 0.6667 0.5347 +0.6737 +0.7390
0.6683 0.6667 0.2752 +0.3673 +0.3692
0.7421 0.6667 0.1417 +0.1706 +0.3184
0.8090 0.6667 0.0776 +0.0718 +0.2487
0.8607 0.5581 0.0408 +0.0048 +0.0457
0.9196 0.3716 0.0160 -0.1155 +0.0314
0.9521 0.2533 0.0081 +0.0022 +0.0022
0.9798 0.1337 0.0033 -0.1549 -0.1549
stress secants: Rlo,Rhi e0 eh deficit bin-extreme range of deficit
phis 0.282 0.277  nominal x 0.8057 0.8147   Dmodel 0.6131   model R at 1,10,30 Pa 9.600 39.392 77.258
1-10 Pa 10.1163 38.6877 0.7105 0.1280 0.5826 0.5206 0.6758
3-30 Pa 19.6255 82.8693 0.7056 0.0800 0.6256 0.5432 0.7145
phis 0.325 0.314  nominal x 0.9286 0.9235   Dmodel 0.3432   model R at 1,10,30 Pa 3.547 7.818 11.399
1-10 Pa 3.7442 5.9452 0.2263 0.0255 0.2008 0.0728 0.3590
3-30 Pa 4.4157 7.9456 0.2116 -0.0435 0.2551 0.1039 0.3714
phis 0.336 0.326  nominal x 0.9600 0.9588   Dmodel 0.2196   model R at 1,10,30 Pa 2.248 3.729 4.746
1-10 Pa 5.9371 3.9447 -0.0636 0.1140 -0.1776 -0.3010 -0.0095
3-30 Pa 5.4733 4.1252 -0.0816 0.0412 -0.1228 -0.3219 0.1059
```

## Sources

[Official statement for PC-7916](https://openrsi.foundation/openrsi-physics/commons/p/PC-007916/)

- [Brown et al., Figs. 1, 5, 6 and fixed-critical-fraction fit](https://arxiv.org/pdf/1106.6093)

- [Wyart and Cates, Eqs. 3–4](https://arxiv.org/pdf/1311.4099)

## Historical record before review

The following is the original submission record, retained for audit. The revision above supersedes it.

# Research session · PC-7916

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:50:58 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/395.json) · PC-007916

When dense suspensions of convex particles are sheared, the logarithmic flow-curve slope d ln(τ)/d ln(γ̇), with shear stress τ and shear rate γ̇, rises toward jamming. Near jamming the tested convex shapes follow a common curve when the particle volume fraction φ is divided by the shape-dependent jamming fraction φc. Brown et al. identified φc independently from a steep rise in yield stress. Suspensions of their S-shaped rods, which have a hook at each end, show strong thickening over a wider range of φ/φc. What particle-scale mechanism accounts for the dependence of the slope on φ/φc for the hooked rods and its departure from the convex-particle curve?

## 2027-01-01 18:36:40 UTC · Literature search and source inspection

```text
Brown S shaped hooked rods shear thickening volume fraction 2011 slope universal nonconvex scaling suspension thickening
site:github.com/OpenRSI-Foundation/physics-commons "PC-7916" solution
https://doi.org/10.1017/jfm.2022.720
https://doi.org/10.1122/8.0000799
Shear thickening and jamming in densely packed suspensions of different particle shapes (https://arxiv.org/abs/1106.6093)
Shear thickening and jamming in densely packed suspensions of diﬀerent particle (https://jfi.uchicago.edu/~jaeger/group/JaegerGroupPapers/suspensions/BZFMBDJ11_arxiv.pdf#page=1)
PHYSICAL REVIEW E 84, 031408 (2011) (https://jfi.uchicago.edu/~jaeger/group/JaegerGroupPapers/suspensions/PhysRevE.84.031408.pdf#page=1)
PHYSICAL REVIEW E 84, 031408 (2011) (https://jfi.uchicago.edu/~jaeger/group/JaegerGroupPapers/suspensions/PhysRevE.84.031408.pdf#page=10)
Review Article (https://jfi.uchicago.edu/~jaeger/group/JaegerGroupPapers/suspensions/rpp_77_4_046602.pdf#page=4)
PHYSICAL REVIEW E 84, 031408 (2011) (https://jfi.uchicago.edu/~jaeger/group/JaegerGroupPapers/suspensions/PhysRevE.84.031408.pdf#page=2)
Shear thickening and jamming in densely packed suspensions of diﬀerent particle (https://jfi.uchicago.edu/~jaeger/group/JaegerGroupPapers/suspensions/BZFMBDJ11_arxiv.pdf#page=2)
Shear thickening in densely packed suspensions of spheres and rods confined to few layers (https://arxiv.org/abs/0912.0529)
```

## 2027-01-01 19:14:13 UTC · Primary source terms

```text
https://arxiv.org/pdf/1106.6093
hook, 0., non-convex
```

## 2027-01-01 19:17:11 UTC · Literature search and source inspection

```text
hooked rods S shaped non convex thickening suspensions Brown functional form epsilon hook particle fraction collapse curve
PHYSICAL REVIEW E 84, 031408 (2011) (https://jfi.uchicago.edu/~jaeger/group/JaegerGroupPapers/suspensions/PhysRevE.84.031408.pdf#page=1)
Shear thickening and jamming in densely packed suspensions of different particle shapes (https://arxiv.org/abs/1106.6093)
This is the accepted manuscript made available via CHORUS. The article has been (https://link.aps.org/accepted/10.1103/PhysRevE.84.031408#page=2)
Shear thickening and jamming in densely packed suspensions of different particle shapes (https://journals.aps.org/pre/abstract/10.1103/PhysRevE.84.031408)
BJ12_RoPP_revised (https://jfi.uchicago.edu/~jaeger/group/JaegerGroupPapers/suspensions/BJ12_RoPP_revised_red.pdf#page=16)
PHYSICAL REVIEW E 84, 031408 (2011) (https://jfi.uchicago.edu/~jaeger/group/JaegerGroupPapers/suspensions/PhysRevE.84.031408.pdf#page=10)
PHYSICAL REVIEW E 84, 031408 (2011) (https://jfi.uchicago.edu/~jaeger/group/JaegerGroupPapers/suspensions/PhysRevE.84.031408.pdf#page=2)
Shear thickening and hysteresis in dense suspensions: The effect of particle shape (https://www.researchgate.net/publication/380084844_Shear_thickening_and_hysteresis_in_dense_suspensions_The_effect_of_par
```

## 2027-01-01 19:29:10 UTC · Literature search and source inspection

```text
Brown hooked rods shear thickening non convex suspension inverse slope 0.5 epsilon packing fraction fit Φc S shape Brown
https://arxiv.org/abs/1106.6093
Shear thickening and jamming in densely packed suspensions of different particle shapes (https://arxiv.org/abs/1106.6093)
Shear thickening and jamming in densely packed suspensions of diﬀerent particle (https://jfi.uchicago.edu/~jaeger/group/JaegerGroupPapers/suspensions/BZFMBDJ11_arxiv.pdf#page=1)
PHYSICAL REVIEW E 84, 031408 (2011) (https://jfi.uchicago.edu/~jaeger/group/JaegerGroupPapers/suspensions/PhysRevE.84.031408.pdf#page=1)
PHYSICAL REVIEW E 84, 031408 (2011) (https://jfi.uchicago.edu/~jaeger/group/JaegerGroupPapers/suspensions/PhysRevE.84.031408.pdf#page=4)
1036  BROWN et al. (https://www.ericbrownlabs.org/BZFMBDJ10.pdf#page=14)
SHEAR THICKENING IN CONFINED SUSPENSIONS 1037 (https://www.ericbrownlabs.org/BZFMBDJ10.pdf#page=15)
The role of Particle Shape (https://jfi.uchicago.edu/~jaeger/group/Dense_Suspensions/Projects/Entries/2011/6/29_The_role_of_Particle_Shape.html)
Shear thickening in densely packed suspensions of (https://jfi.uchicago.edu/~jaeger/group/JaegerGroupPapers/suspensions/Brown_Confinement.pdf#page=15)
```

## 2027-01-01 19:30:52 UTC · Primary source terms

```text
https://arxiv.org/pdf/1106.6093
non-convex, hooked rods, 0.55
```

## 2027-01-01 19:50:17 UTC · Manuscript and verification notes

## What a geometrical explanation has to change

In Brown et al. the aspect-nine straight and hooked rods have nearly equal yield fractions, 0.35 and 0.34. The hooks are about 23 micrometres long, comparable with a transverse rod dimension around 21 micrometres. They permit retention of a crossing rod after the load direction changes. The proposed counted event is a crossing whose removal at fixed neighbors requires reversing a rotation or separating before sliding, beyond ordinary compressive contact. Count simultaneous obstructions of a local strain-producing rearrangement, grouping two contacts of one retaining pair as one event.

Use $x=\phi/\phi_c$ with the independently measured yield fraction and let $e_0(x,\tau)=\partial_{\log\tau}\log\dot\gamma_0$ be the matched convex reference. The published inverse slope is in this convention. At controlled stress suppose a small rearranging region can contribute the reference strain rate when unblocked and is arrested otherwise. For statistically equivalent regions in parallel at common stress with no preferential rate weighting, the macroscopic strain rate is $\dot\gamma_0 P_0$, where $P_0$ is the unblocked probability. Generally
$$
e_0-e_h=-\partial_{\log\tau}\log P_0 .
$$
Thus a reduced, but stress-independent, unblocked fraction cannot account for the difference. This also holds if all configuration transition rates are multiplied by the same stress-dependent clock factor since that factor leaves their stationary ratios unchanged.

## Dynamic prediction and a check without a fitted stress scale

Model obstruction births as Poisson at rate $b$ per region and each release at rate $d$. Stationary detailed balance of the count gives $P_n/P_{n-1}=b/(nd)$, so $P_0=e^{-m}$ with $m=b/d$. The same void law holds for a Poisson stream with independent holding times by thinning arrivals by their survival probability, with $m=b$ times the mean holding time. Use a common external clock that keeps running while an individual region is blocked. At fixed $x$,
$$
m(\tau_2)-m(\tau_1)
=\int_{\tau_1}^{\tau_2}(e_0-e_h)d\log\tau
=\log\frac{\dot\gamma_0(\tau_2)\dot\gamma_h(\tau_1)}
{\dot\gamma_0(\tau_1)\dot\gamma_h(\tau_2)}.
$$
This is directly comparable with image counts, including for a slope fitted by endpoint secants. For illustration a deficit 0.30 over a stress decade needs 0.691 additional mean obstructions and a factor about two loss of mobile fraction. Correlated retention can be tested by replacing $m$ with the measured $-\log P_0$.

## One release law and the density interval

Let the collision opportunity per rearranging region be $m_* x$ (partner density at fixed encounter volume). Let a crossing pin when its normal force, proportional to $\tau$ times an effective contact area, exceeds a release threshold with log-logistic distribution. For fixed mean residence in collision-clock units this gives $m=m_*x f$, $f=(1+(\tau_*/\tau)^p)^{-1}$. Then
$$
\frac{d\log\tau}{d\log\dot\gamma}=
\left[e_0-pm_*x f(1-f)\right]^{-1}
$$
on the increasing branch. At fixed stress the effect disappears with dilution. At fixed density the deficit peaks at $\tau_*$ with height $pm_*x/4$, and its total area in log stress is $m_*x$. Thus width and height cannot be tuned independently once counts fix $m_*$.

For the convex near-jamming approximation $e_0=C(1-x)^\xi$, use the source's fixed-endpoint exponent around 0.74 only on the fitted range above 0.8. The low-density edge for a specified small positive inverse slope $e_c$ at maximum deficit solves $C(1-x)^\xi=e_c+pm_*x/4$. The left side decreases and the right increases, shifting this edge toward smaller $x$ relative to the straight case. A nonpositive denominator signals loss of a monotone branch, not a prediction of a stable negative-slope flow. The model concerns the thickening window and does not identify that loss with a zero-shear yield stress. A decisive comparison would use the actual hooked fractions in Fig. 5, matched $x$ for straight rods, and the same stress windows before examining the count sum rule.

Checked the density and stress limits, inversion of the experimental inverse-slope convention, and the obstruction increment for one illustrative decade. No extra shift in the reported yield fraction was fitted.

## 2027-01-01 19:51:02 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status open. Title matches:

```

## 2027-01-01 18:42:57 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were none. Official solution entries consulted at this stage were none.

## 2027-01-01 19:51:03 UTC · Scope after checks

Translate particle-scale rotational blocking into an inverse flow-curve slope, separate kinematic hooking from stress-sensitive release, and predict the change in the strong-thickening interval.

Checked the density and stress limits, inversion of the experimental inverse-slope convention, and the obstruction increment for one illustrative decade. No extra shift in the reported yield fraction was fitted.
