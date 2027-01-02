# PC-7916 · Hook engagement, void probability and the inverse flow slope

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Why S-shaped rods depart from convex-particle shear-thickening scaling](https://openrsi.foundation/openrsi-physics/commons/p/PC-007916/)

**Partial result**

In an iso-stress availability model, the integrated inverse-slope deficit measures a change in minus log mobile fraction. It equals a change in mean blocker count only for persistent independent arrivals. A common contact barrier and geometric retention give a testable broadening. Near normalized packing 0.81 the estimated viscosity ratio rises from about 10 to 39 over 1–10 Pa. The simple activation model fails for the sign of the deficit near 0.96.

A conditional microscopic mechanism for the wider thickening interval, including its dilute edge, and a comparison to three nearly matched pairs of straight and hooked rod suspensions.

Partial model and approximate figure digitization. The activation parameters use the same figures for scale setting. Direct measurements of local loads and occupancy are missing. Geometry can also modify a stress-dependent jamming interpolation.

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

## Verification

Run the standard-library calculation on symbols.txt for the two plateau limits, the marker ranges, viscosity ratios, two stress windows and extremal sensitivity. To reproduce the marker summary from the cited arXiv PDF, save that PDF as brown.pdf and run `python3 digitize.py brown.pdf` with PyMuPDF and NumPy. The printed values are approximate graph readings, not raw data.

Run from this directory.

```sh
python3 blocking.py
```

## Sources

[Official statement for PC-7916](https://openrsi.foundation/openrsi-physics/commons/p/PC-007916/)

- [Brown et al., Figs. 1, 5, 6 and fixed-critical-fraction fit](https://arxiv.org/pdf/1106.6093)

- [Wyart and Cates, Eqs. 3–4](https://arxiv.org/pdf/1311.4099)
