# PC-4495 · Box and grid sensitivity of vortex observables

Revision to [#3130](https://github.com/OpenRSI-Foundation/physics-commons/issues/3130#issuecomment-7854192394). Claim **partial result**. Use the [pinned solver](https://github.com/QingyunQian/OpenProblemHunter/blob/39239f3f21145e12cc1b8d2d095a49786ad1f867/problems/PC-004495-dipolar-stripe-supersolid-vortices/verify_all.py). Credit the modulated-condensate Leggett equality to [Chauveau et al.](https://arxiv.org/abs/2302.01776). Restrict the numerical inference to the single tilt and density tested.

## Replacement result

The finite-window simulations show enhanced channeling and angle-dependent pair survival in the tested periodic stripe model. Across four discretizations the strongly striped case had $|v_x/v_y|$ between 3.81 and 4.90. Its comparison to the uniform control is unstable because the control's transverse-drive $v_x$ can be very close to zero. In the obstacle test, the contrast at interaction parameter 1.65 produced 14 vortices against 2 at 1.55 on every grid tested. At 1.66 the count changed with box size. Ridge-straddling pairs at 1.68 survived to the observation horizon of 42. The corresponding control first had zero detected vortices at 37 or 38.5. No infinite lifetime is inferred.

| Stripes | Points per period | Channeling 1.55 | Channeling 1.68 | Counts at 1.55 / 1.65 / 1.66 / 1.68 | Ridge first empty 1.55 / 1.68 |
|---:|---:|---:|---:|---|---|
|6|16|0.134|4.334|2 / 14 / 10 / 6|37 / >42|
|6|20|0.145|3.812|2 / 14 / 10 / 6|37 / >42|
|8|16|0.00577|4.890|2 / 14 / 14 / 8|38.5 / >42|
|8|20|0.0521|4.227|2 / 14 / 14 / 8|38.5 / >42|

For a second measurement of the same-trough pair, we recorded the **first sampled empty configuration** every 0.025 time units and extended the horizon to 30. This observable avoids assigning trajectories after extra pairs appear. At 1.68 it was 1.475 in all five tests. At 1.55 it was 5.125 for 6 stripes and 16 points, 23.925 for 8 and 16, 23.900 for 8 and 20, and right-censored at 30 for 10 and 16. Halving the time step from 0.005 to 0.0025 at 8 and 16 reproduced 23.925 and 1.475. Some 1.55 trajectories contain four detected vortices before reaching zero. A first empty system cannot always be equated to annihilation of the initially imprinted pair.

We withdraw the universal 33-fold and 3.4-fold claims. The sevenfold ratio applies to the stated 1.65 obstacle protocol at speed 0.5. The observed sensitivity prevents a size-independent conclusion. The apparent velocity ratio changes with the measurement window and with periodic images. No continuum or thermodynamic extrapolation was attempted.

## Reproduction

Use one BLAS thread on a remote CPU, Python 3.12 with NumPy and SciPy. The script sensitivity.py imports the numerical functions from verify_all.py, retaining the original obstacle path, half-box mobility geometry and physical pair separations. Run it into sweep.log and run counts.py into counts.log. Then run collect.py and window.py. In the first run, after all eight raw records were saved, the final display attempted to divide a censored string by a number. The display was corrected. The eight numerical records are preserved without the failed display traceback and collect.py reads the completed records directly. The last diagnostic line of sensitivity.py compares 1.68 to 1.55. Use the full four-condition [summary](summary.csv) for the 1.65 comparison. [Extended-window data](window.log).
