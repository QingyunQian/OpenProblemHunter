# Defect selection with an independent tetratic field

I get a strong charge imbalance and a much slower late growth of correlation lengths in both active extensions. The evidence for a plateau is over a finite time range. A small residual drift remains measurable, so these data do not establish a permanent arrest theorem.

## Model and controls

Write $`P=p_x+i p_y`$ for the polar field, $`Q=P^2`$ for its nematic component and $`H`$ for an independent complex tetratic field. They acquire phases of weights 1, 2 and 4 under rotations. With $`V_P=p_x\partial_x+p_y\partial_y`$, I simulate the dry continuum equations

```math
\partial_t P+v V_P P=(1-|P|^2)P+.30\Delta P+
 P^*\Delta(P^2)-g(P^*)^3(P^4-H),
```


```math
\partial_t H+(v/2)V_P H=.60\Delta H+.75(P^4-H).
```

The gradient terms express competition between polar and nematic alignment. The fourth harmonic can follow a different texture, diffuse, and feed back into the polar field. The local coupling has the torque symmetry of a penalty on $`|P^4-H|^2`$ with independent mobilities. Both advections are allowed by rotations and reflections. Their coefficients need not coincide on a substrate. Other symmetry-allowed couplings are set to zero. This is a specific extension of the single-field nematopolar setting, without a hydrodynamic solvent or conserved density.

| model | $`v`$ | $`g`$ | kick standard deviation |
|---|---:|---:|---:|
|0, active reference with passive tetratic readout|1.35|0|0|
|1, coupled|1.35|.08|0|
|2, coupled with weak noise|1.35|.08|.02|
|3, no advection|0|.08|0|

Model 2 receives independent mean-zero Gaussian increments per real component of $`P`$ at integer times, after that time step. This is weak pulsed disorder at the mesh scale. The noise is defined at the stated resolution, with the same pointwise amplitude upon refinement. The refinement checks robustness to the short-distance cutoff and is not a white-noise continuum extrapolation.

Use periodic squares with $`L=96,144,192`$ and lattice spacing 1. Start both fields at independent uniform phases and unit amplitude. Use explicit Euler, centered advection, five-point Laplacian and time step .05 through time 640. There are five seeds per main size and model, omitting the smallest passive box. The active extensions have additional tests at $`L=96`$ with three seeds for each of $`(\Delta x,\Delta t)=(1,.025),(.5,.0125)`$. Disorder is sampled anew at the grid scale. In total 67 trajectories give 536 measured snapshots.

## Definitions and checks

* For each field $`Z=P,Q,H`$, compute the angularly binned correlation $`\operatorname{Re}\langle Z^*(x)Z(x+r)\rangle/\langle|Z|^2\rangle`$ by FFT. Use the first half-height crossing with linear interpolation. A missing crossing below half the box is censored and shown as `nan`.
* Sum principal phase differences around each plaquette, obtaining integer winding $`w`$. The total over a torus is checked to be zero. Physical charges are $`w/2`$ in $`Q`$ and $`w/4`$ in $`H`$. A single elementary plaquette cannot reliably resolve more than one unit of phase winding. Connect like-signed occupied plaquettes within distance 3 using the periodic metric. Count connected cores by sign and summed multiplicity. A second radius 2 checks the nematic classification. Clusters of five or more are reported together as unresolved higher aggregates. This convention does not assign an elementary defect to every high-charge aggregate.
* For an independent aster check at $`L=144`$, repeat the trajectories and take the midpoint of each positive doublet of nematic plaquettes. Evaluate mean radial polarization $`\operatorname{Re}\langle(P/|P|)e^{-i\theta}\rangle`$ on radii 2 through 4 about that center. Values above .7 or below −.7 label outward or inward asters. A winding count alone would also count vortices.

These are director defects at the mesh and grouping scales. On any smooth loop with $`P\ne0`$, the continuous winding of $`P^2`$ is twice that of $`P`$, so its director charge is necessarily integral. Taking principal increments after squaring can omit a polar reversal across one edge, changing the plaquette winding parity. An apparent isolated half charge needs such unresolved structure, for example a narrow reversal wall, or a crossing of a zero where the lift fails. It is not an independent half charge of a smooth nonvanishing polar lift. $`H`$ need not admit a fourth root on the loop.

The imbalance is between physical charge **species**. Total signed winding stays zero. A lone negative half and a paired positive integer can coexist provided the total charge, including other cores, balances.

## Late statistics

Average times 400, 480 and 640 within a run, then average runs. Lengths are in physical simulation units and densities per $`10^4`$ square units. Errors are standard errors across independent seeds.

| model | $`L`$ | nematic length | $`-1/2`$ | $`-1`$ | $`+1/2`$ | $`+1`$ |
|---|---:|---:|---:|---:|---:|---:|
|0|96|9.51 ± .72|10.71|0|.15|5.28|
|0|144|8.65 ± .20|11.64|0|.03|5.66|
|0|192|9.77 ± .35|10.02|0|.11|4.74|
|1|96|10.48 ± .88|9.48|0|.15|4.12|
|1|144|9.17 ± .27|11.54|0|.03|5.47|
|1|192|9.88 ± .32|9.78 ± .74|0|.11|4.70 ± .34|
|2|96|10.37 ± .94|9.04|0|0|3.98|
|2|144|9.10 ± .14|11.16|0|.10|4.86|
|2|192|9.60 ± .49|11.18 ± .78|0|.07|4.96 ± .33|
|3|192|20.46 ± .98|1.32|.05|1.36|.04|

At $`L=144`$ all 176, 170 and 151 sampled positive integer cores in models 0, 1 and 2 respectively pass the outward-aster test. These are core observations across snapshots and can include repeats. The two passive integer observations give one of each radial sign. At $`L=192`$ changing the nematic connection radius to 2 leaves all four tabulated active charge densities unchanged to the reported precision.

For the independent tetratic field the corresponding densities at $`L=192`$ are

|model|$`-1/4`$|$`-1/2`$|$`-3/4`$|$`-1`$|$`+1/4`$|$`+1/2`$|$`+3/4`$|$`+1`$|larger aggregates, − and +|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
|1|17.92|2.41|.018|0|1.19|.090|.054|3.20|0, 1.54|
|2|20.87|2.88|.090|0|1.48|.054|.018|2.51|0, 2.82|
|3|.090|1.09|.018|.109|.090|1.18|.036|.072|.036, .018|

The negative elementary and positive composite preference also appears here. The precise split of a composite into adjacent windings is resolution dependent. At the finer mesh $`L=96`$ model 1 has nematic densities $`9.77,.12,1.69,3.98`$ in the order of the first table and length $`10.76\pm1.54`$. Model 2 has $`10.13,0,.72,4.70`$ and $`9.81\pm1.22`$. Thus small minority densities are particularly sensitive to the mesh. The sign preference persists. No precise ordering of the two active extensions by length is resolved.

## Growth test

At $`L=192`$ the nematic lengths at $`t=160,320,640`$ are $`9.25,9.63,10.12`$ in model 1 and $`9.00,9.37,9.72`$ in model 2, versus $`13.77,17.71,21.83`$ without advection. The late polar and tetratic lengths are $`10.13,6.62`$ and $`9.62,6.52`$ for the two active extensions. Doubling the box does not double the lengths, and the main species retain finite density. This supports a finite, approximately saturated length on the measured scales. On the other hand the model-1 negative-half density decreases from 12.48 at time 160 to 9.28 at 640. A slow further evolution is compatible with the experiment. Distinguishing an exact asymptotic plateau from arbitrarily slow growth needs a longer-time criterion.

## Reproduction

The archived [samples](samples.csv) have columns $`L,\Delta x,\Delta t`$, model, seed, time, the three lengths, then ten densities each for $`Q,H`$ and radius-2 $`Q`$. Each group lists negative and then positive multiplicities 1, 2, 3, 4, 5 or more. [Aster data](star.txt) contain the three coefficients $`g`$, noise and $`v`$, seed index, then counts for total, outward and inward at each of the last three times. [check.py](check.py) reproduces the statistics. For simulations run `python3 -IB generate.py` with a C++17 compiler named `g++`, followed by `python3 -IB star.py > star.txt`. The [driver](generate.py) compiles [the integrator](run.cpp) and records fresh snapshots. Floating-point trajectories and Gaussian generators can vary by toolchain.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
