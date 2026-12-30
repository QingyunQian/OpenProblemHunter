# PC-10523 · Window dependence and fixed-moment ambiguity in a dilute warm-rain model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Separate effects of giant sea-salt nucleus mass and number on warm rain in marine low clouds](https://openrsi.foundation/openrsi-physics/commons/p/PC-010523/)

**Partial result**

In a 2400 s dilute collector column two sparse spectra at matched mass and number yield 0.958 and 7.750 μm. At 8000 m⁻³ the number response changes sign with observation time. Denser single-size cases at 0.18, 0.22 and 0.56 cm⁻³ and 6 µg m⁻³ yield zero rain by 2400 s in the specified column.

The shape construction concerns independent collectors with a fixed background. The sparse grid spans 0.0005–0.032 cm⁻³. Its 40-minute ordering and magnitude cannot be extrapolated to observed GCCN populations.

## Separate the controls

Let $x$ be dry salt mass per particle, $N$ the giant count per volume, $M$ the dry salt mass per volume, and $q(x)$ cloud-base water per unit number concentration during the observation window. With a fixed background and dilute noninteracting collectors the amount is $Q=N\,\mathbb E q(X)$, $\mathbb E X=M/N$. For a monodisperse spectrum the log elasticities at fixed other control are
$$
 E_M=x q'(x)/q(x),\qquad E_N=1-E_M .
$$
The same holds for a fixed-shape rescaling on replacing $q(x)$ by its scale average. For positive response mass dominates in absolute elasticity iff $E_M>1/2$, and increasing the number at fixed mass actually suppresses precipitation if $E_M>1$. First arrival for a single size depends only on $x$, so its two elasticities are equal and opposite where defined. A delay cutoff makes the amount much more sensitive near onset.

For an unrestricted size spectrum in a compact interval, the possible pairs of mean mass and mean yield fill the convex hull of the response graph (closure if necessary). A supporting line at the target mean shows that extrema require at most two dry sizes, with weights given by linear interpolation. Hence both observed moments suffice for **every** population only if the response is affine. A direct linear program checks the two endpoints on successively refined grids.

## Column test

Cloud depth $H$ in m, liquid water $L$ in g/m³, background droplet count $B$ per cm³. Use a maintained, uniform saturated layer with monodisperse background radius $r_b$ from water mass balance. Start salt particles uniformly over height with dry radius $d$ from density 2160 kg/m³, wet radius $r=2.3d$. Use µm for radii and s for time. Specify the following smooth settling and collection closure as model inputs:
$$
 v(r)=1.2\,10^{-4} r^2/[1+(r/80)^{1.5}]\ {\rm m/s},
\quad E(r)=.8/[1+(r_c/r)^6],
$$
$$
 \dot r=\frac{100}{r}\left[\frac{1.2d^3}{r^3+.2d^3}-\frac{.001}{r}\right]
 +\frac{L}{4}E(r)(1+r_b/r)^2[v(r)-v(r_b)]_+ .
$$
The first term uses a salt water-activity deficit with hygroscopicity 1.2 and linearized Kelvin correction. The second follows by equating swept liquid mass to collector growth. Use $r_c=25$ unless varied. No imposed updraft. The initial height exiting at time $t$ is $\int_0^t v(r(s))ds$. Integrate exiting water mass against this height increment, capped at $H$, through 2400 s, counting only radius at least 40 µm. This gives a continuum rain flux without random rare-drop sampling. Here onset means the first nonzero flux above the radius cut.

At $M=1$ µg/m³ and $N=(500,2000,8000,32000)$ per m³ the dry radii are $(6.05,3.81,2.40,1.51)$ µm. Entries below are cloud-base amounts in µm of liquid water. The last size gives zero in every row.

| H | L | B | 500 | 2000 | 8000 | mass elasticity at 2000 | at 8000 |
|---:|---:|---:|---:|---:|---:|---:|---:|
|200|.3|100|.0355|.0542|0|.973|undefined|
|400|.6|100|.314|.899|.492|.247|3.024|
|600|.8|50|1.677|5.558|2.469|.140|3.369|
|600|.8|200|1.457|4.772|2.007|.144|2.928|
|1000|1|50|13.381|48.427|10.835|.076|3.696|

Use log secants with mass factors .9 and 1.1 and reciprocal factors for the number test. At 600 m and 50 per cm³ first arrivals are 378, 803 and 1562 s. Reducing $r_c$ to 20 or raising it to 30 leaves opposite signs of number response at 2000 versus 8000. Time steps of 1 and .25 s give the same ordering. At 8000, replacing a single size by 1600 large seeds carrying .8 µg/m³ plus 6400 carrying .2 moves onset to 803 s and raises yield to 4.446.

On a 513-point linear grid of mass per particle from .25 to 16 times the 8000-case mean, the two extrema for the same 600 m cloud are .958 and 7.750. The lower uses relative masses .52686 and 16, with 3.06% by count in the upper component. The upper uses .25 and 2.21875, with 38.10% in the upper component. The 129-point endpoints are .960 and 7.750. These are grid results, not certified continuum extrema. The eightfold spread is a constructive example. It does not imply that natural spectra reach the extrema.

## Additional checks and scope

The 2400 s cutoff is an observation window. At H = 600 m, L = 0.8, B = 50, M = 1 µg m⁻³ and N = 8000 m⁻³, vary each input independently by factors 0.9 and 1.1. The 0.25 s integration gives the following log secants.

|end (s)|water (μm)|mass|number|
|---:|---:|---:|---:|
|1800|0.12221|5.19509|−4.06251|
|2100|0.62139|3.64990|−2.61856|
|2400|2.46884|3.36872|−2.34643|
|3600|17.82531|0.19015|0.81051|
|4800|17.82531|0.19015|0.81051|

These finite differences use symmetric percentage changes in each control, unlike the reciprocal number perturbations in the earlier table. Their sum need not equal the differential identity. Earlier first arrival matters strongly near the cutoff. Once the available height has been traversed, extending the window stops changing the amount. At the two ACTIVATE mean concentrations highlighted in the review and the cited Dziekan concentration, holding mass at 6 µg m⁻³ for all three synthetic tests, the corresponding yields in order 0.18, 0.22, 0.56 cm⁻³ are zero through 2400 s (log responses undefined), then 14.75, 2.46, 0 μm at 3600 s. These are model controls, with no claim that the field spectra are monodisperse or have this common mass. See control.txt for both time steps and all cutoffs.



## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-010523/)

[ACTIVATE study and motivating mass scale](https://acp.copernicus.org/articles/26/14881/2026/acp-26-14881-2026.html).


For the extra tests run python3 control.py at the root of this problem directory. Compare control.txt. Parameters and column order are explicit in the script.
