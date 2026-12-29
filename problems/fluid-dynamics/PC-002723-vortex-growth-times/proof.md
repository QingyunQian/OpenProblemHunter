# A matched 40 percent onset test for active and inertial vortex flows

## Results at a matched enstrophy threshold

For the active system in a square of side \(13\pi\), with \(b=0.01,\ \lambda=7\), there is approximate superposition of the growth curves. A fit using a single nucleation time gives no improvement over the original time axis. The 40% threshold used for the inertial vortex gas occurs well before coherent ordering in these active runs. The two systems have very different drive dependence at that threshold.

I use \(\Omega=\langle\omega^2\rangle\), normalize **after** ensemble averaging and measure \(t_q\) at the first crossing of fraction \(q\) of the late mean. Equally spaced 0.25 time samples are linearly interpolated at crossings. The late mean uses the last 200 samples ending at 400. The factor of two sometimes included in enstrophy cancels. The time unit for the active model is that in the equation, with maximum linear growth \(a\). Each drive has ten runs from the same set of random seeds.

| \(a\) | late \(\Omega\) | \(t_{40}\) | \(t_{60}\) | \(t_{90}\) | \(t_{90}/t_{40}\) | mean late sixfold order | runs passing late order test |
|---:|---:|---:|---:|---:|---:|---:|---:|
| .76 | 6.232 | 16.25 | 77.25 | 131.47 | 8.09 | .840 | 9/10 |
| .79 | 6.745 | 16.11 | 80.34 | 197.20 | 12.24 | .906 | 10/10 |
| .82 | 7.058 | 18.29 | 62.97 | 186.73 | 10.21 | .764 | 10/10 |
| .85 | 6.937 | 12.34 | 79.43 | 256.10 | — | .461 | 1/10 |

The last row is a boundary control. Its late sample is a finite-time reference level, with no claim of an established lattice. I use the first three drives for the comparison, retaining even a run that misses the late order criterion. Repeating the calculation at .76 using only its nine ordered runs gives \(t_{40}=16.17\) and \(t_{90}=134.27\).

### Measuring the collapse

For each drive \(i\) let \(Y_i\) be the normalized history and \(Z_i(x)=Y_i(t_{40,i} x)\). I test \(0\le x\le14\) in increments of .05. The RMS deviation about the pointwise mean curve is .0374 in units of the stationary level. The largest pointwise range across drives is .1594. At \(x=8\) the three curves are .896, .778 and .854. With the same horizontal interval but **all three time scales set equal** to the arithmetic mean \(t_{40}\), RMS deviation is .0319. Thus an attractive overlay at this level of precision does not demonstrate a dynamical scaling law. A master curve with unique first passages would require all the ratios \(t_q/t_{40}\) to agree. The table shows the size of the departures.

Regressing \(\ln t_q\) against \(\ln a\) at these three drives gives slopes +1.55, −2.67 and +4.65 for 40, 60 and 90 percent. The corresponding 10–90 percent paired seed bootstrap ranges are [−1.54, 2.40], [−8.00, 1.99] and [.11, 6.32]. Each resample draws ten seed indices with replacement and applies the same draw to all drives. The code uses 1000 draws and omits two draws reaching beyond the time horizon from the curve-error statistics alone. This is a narrow interval of \(a\), with noisy first crossings. The table is a measurement of the dependence. A single reproducible power of the active drive is not resolved. In particular a −7.6 power at 40% would reduce the time at .82 to .56 of that at .76, whereas it increases slightly in this ensemble.

### Lattice versus an early rise in enstrophy

The core detector uses positive maxima and negative minima above twice the instantaneous rms vorticity in absolute value, on periodic eight-site neighborhoods. It refines positions by separate parabolic fits along the two axes. Use the polarity of the sum of the detected extremal values. For cores of this sign average \(e^{6i\theta}\) over the six nearest periodic neighbors of each and take the magnitude after averaging over cores, giving \(Q_6\). At least ten such cores, polarity fraction .95 and \(Q_6\ge .6\) are required, using the three time averages for the late test. A coherent episode requires these inequalities at every one of 80 consecutive samples. This is an operational finite-box lattice check. It cannot establish thermodynamic long-range order.

At .76, .79 and .82 the mean counts of selected cores late in the run are 11.93, 12 and 12. All 30 runs experience a coherent episode. The medians of the first such start times are 132.75, 184 and 151.25. In contrast, medians of individual first \(t_{40}\)'s are 16.79, 15.22 and 15.43. Demanding that individual 40% crossings persist for 80 samples increases the medians to 52.88, 62.13 and 22.75. The .85 control never passes the continuous order test. Turbulent fluctuations can exceed a fixed enstrophy fraction long before there is a single ordered set of cores. Consequently the numerical value assigned to nucleation is particularly sensitive to its definition here.

### Computation and resolution

A solenoidal real Fourier field with independent Gaussian stream-function coefficients for one of each conjugate pair at \(0<|k|\le1.5\) starts each member. Normalize the initial rms speed to .01. The code evaluates the velocity nonlinearity in rotational form \(\lambda\omega(u_y,-u_x)-b|u|^2u\), applies the orthogonal incompressibility projector and evolves the spatial mean too. It keeps the strict disk of radius \(N/4\) in integer modes for cubic dealiasing on \(N^2\) grid points. It integrates \(a-(1-k^2)^2\) exactly using an integrating factor with three-step Adams–Bashforth on the transformed nonlinear term, starting with repeated nonlinear history. The zero-horizontal-frequency conjugates are enforced explicitly. The production runs used \(N=64,\ \Delta t=.005\).

Two seeds per primary drive were repeated at \(N=80,\ \Delta t=.0025\). For these matched subsets the late enstrophies at the two resolutions are (6.272, 6.285), (6.745, 6.749), (7.054, 7.038) and late \(Q_6\)'s agree to .005. First crossings are appreciably less stable. The \(t_{40}\)'s change from 15.46, 24.15, 21.55 to 20.44, 14.86, 13.35. These two-seed checks establish the late regime much better than the precision of an onset exponent. They are a reason to avoid interpreting a small positive or negative fitted power as universal.

### Inertial comparison

For the inertial forcing convention of van Kan et al., \(\sigma=\nu_* k_2^2\) and the dimensionless instability drive is \(\gamma\), i.e. peak rate \(\gamma\sigma\) before viscous damping. The stochastic term is simultaneously weighted by \(1-\gamma\). The paper's Fig. 3 and Section 3 report \(\sigma t_{40}\propto\gamma^{-7.6}\) on [.8,1] and a weaker approximate power −2.2 for the duration from 40% to 90%. The verifier independently reads the chart calibration with representative marker heights at .8, .85, .9, .95 and 1. It obtains roughly 36,200, 21,800, 12,800, 9,600 and 6,600 in units of \(\sigma t\), slope −7.59. These are figure estimates with overlapping markers, not new inertial simulations. The two distinct powers explain why the final rise appears sharper at smaller drive even in the inertial collapse.

The empirical inertial threshold marks a change from random shielded-vortex production to rapid growth. In the active model even weak initial modes at \(k\simeq1\) grow in amplitude as \(e^{at}\) before strong advection intervenes. That linear stage has a scale set by the initial noise and \(a\), while selection and alignment of vortex cores require later nonlinear evolution. This is consistent with the observed separation of clocks. The experiment concerns the specified finite periodic regime and gives no critical law for approach to a melting boundary or for large-box coarsening.
