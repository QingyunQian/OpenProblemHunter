# PC-4495 · Model dependence and first-empty observations

This partial result replaces the previous interpretation. The comparison uses the **fixed oscillator-width axial Gaussian with a projected local Lee–Huang–Yang (LHY) term**, dimensionless areal density 120, tilt 60 degrees, dipole length 0.01274 in oscillator units, imposed stripe period four and periodic in-plane boundaries. Numbers 1.55 through 1.68 denote the dipolar-to-contact ratio. The background is a numerical stationary profile selected by the unit-cell routine. We do not identify a thermodynamic phase or claim quantitative validity for the physical gas. The modulated-condensate Leggett equality is due to [Chauveau et al.](https://arxiv.org/abs/2302.01776).

## Axial sensitivity

In the projected functional, test a uniform areal density $n$ with a **common** variable Gaussian width $w$ in axial oscillator units. Write $g=g_{\rm eff}$ and $h=g_{\rm LHY}$ for the coefficients in make_model at unit width. The axial kinetic and trap terms and the two integrals of the normalized Gaussian density to powers 2 and 5/2 give the energy per particle
$$ E(w)= (w^2+w^{-2})/4+ng/(2w)+(2/5)h(n/w)^{3/2}. $$
Each term has positive second derivative here. The minimizer is the unique zero of $E'$ on the positive axis. To test the direction $k_y=\pi/2$, $k_x=0$, hold that width fixed under the in-plane perturbation. The projected kernel is
$$ V_w(k)= [g-3g_{dd}\cos^2\alpha\,\sqrt{\pi}q\,{\rm erfcx}(q)]/w,\quad q=kw/\sqrt2.$$
For a density perturbation $n(1+a\cos ky)$, expansion of the gradient energy, interaction and local LHY terms gives a per-particle quadratic coefficient $[k^2/2+2nV_w(k)+3h(n/w)^{3/2}]/8$. The bracket is also the second factor of the squared Bogoliubov frequency.

| Ratio | Minimizing uniform width | Bracket at 1 | Bracket at minimum |
|---:|---:|---:|---:|
|1.55|1.63681|0.64250|−0.18055|
|1.65|1.59661|−0.08394|−0.60984|
|1.68|1.58519|−0.28408|−0.73197|

The negative direction already exists in this restricted variational family. Positivity in a single direction at width one does not establish global stability. The 1.55 background is an unmodulated **numerical control at fixed width**. Its physical phase at this density is uncertain. A relaxed striped solution and a three-dimensional calculation are outside this result.

## Original protocols

The obstacle speed is 0.5. Channeling is the measured absolute velocity-component ratio under transverse drive. It is sensitive to small denominators. In the ridge-straddling column, separation is 4, damping 0.09 and sampling interval 0.5. A time records the first sample with no detected winding on any plaquette, and >42 means no such sample through 42.

| Stripes | Points per period | Channeling 1.55 | Channeling 1.68 | Counts at 1.55 / 1.65 / 1.66 / 1.68 | Ridge first empty 1.55 / 1.68 |
|---:|---:|---:|---:|---|---|
|6|16|0.134|4.334|2 / 14 / 10 / 6|37 / >42|
|6|20|0.145|3.812|2 / 14 / 10 / 6|37 / >42|
|8|16|0.00577|4.890|2 / 14 / 14 / 8|38.5 / >42|
|8|20|0.0521|4.227|2 / 14 / 14 / 8|38.5 / >42|

For a second measurement of the same-trough pair (separation 5.5, damping zero), we recorded the **first sampled empty configuration** every 0.025 time units and extended the horizon to 30. This observable avoids assigning trajectories after extra pairs appear. At 1.68 it was 1.475 in all five tests. At 1.55 it was 5.125 for 6 stripes and 16 points, 23.925 for 8 and 16, 23.900 for 8 and 20, and right-censored at 30 for 10 and 16. Halving the time step from 0.005 to 0.0025 at 8 and 16 reproduced 23.925 and 1.475. Some 1.55 trajectories contain four detected vortices before reaching zero. A first empty system cannot always be equated to annihilation of the initially imprinted pair.

## Matched protocol

In both orientations use separation 4, damping 0.09, time step 0.005, 130 pinning steps and a detection every 0.1 through time 42, stopping at the first empty sample. Place the positive and negative imprints at $(10,10),(14,10)$ along x and $(12,10),(12,14)$ along y. All endpoints are nominal trough sites in y. The two midpoints differ in registration to the modulation. Each run uses 16 points per period.

| Periods | Ratio | x first empty | y first empty |
|---:|---:|---:|---:|
|6|1.55|2.4|36.9|
|8|1.55|2.5|38.2|
|6|1.68|1.0|>42|
|8|1.68|1.0|>42|

[Signed detections](signed.csv) give each winding position per sample. Sign zero marks an empty sample. Each nonempty matched sample had one winding of each sign. Even the nominal unmodulated control shows a directional discrepancy. Imprinting, finite-grid and periodic-boundary effects are not separated by this design. The earlier undamped runs can have four vortices. We assign no persistent identities through secondary creation. These times do not establish the lifetime of the imprinted pair, an angular lifetime effect, or an infinite lifetime.

## Reproduction

Use Python 3.12, NumPy 2 and SciPy, with one BLAS thread. Run python3 matched.py from this directory. Compare [the diagnostic output](matched.txt) and signed.csv. For the original grids run sensitivity.py into sweep.log, counts.py into counts.log, then collect.py and window.py. See [the four-grid table](summary.csv) and [undamped output](window.log). The original verify_all.py supplies numerical functions only. Earlier headline conclusions and the universal 33-fold and 3.4-fold claims are withdrawn.
