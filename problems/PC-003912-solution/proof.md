# Initial shear as a predictor during a finite 24-unit active pulse

Frozen orientations here mean one constant-force pulse of length 24. The frozen high-shear fractions 28.79% and 26.92% compare with controls 25.09% and 24.16%. This protocol does not establish a quasistatic baseline.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9269#issuecomment-8107586381) finds long-band medians 4, 12, 25 and 37 in the first 160 packings with cutoff .025 for pulses of length 12, 24, 48 and 96.

For a fixed 24-unit prediction horizon, initial high input shear has a small but reproducible advantage over an independent shear map under frozen driving. At persistence 16 some advantage remains. At 4 or 1 it is no longer resolved over that control. The number of rearranging particles also falls markedly. These are separate effects. The forecast uses no later drive information. A comparison with a field accumulated during the drive shows that some information remains available retrospectively.

## Packing and drive

Use 196 overdamped soft disks in a periodic square at area fraction .94, half of each diameter 1 and 1.4. Draw positions independently and uniformly, then quench at zero drive with FIRE to total squared force below $`10^{-16}`$. In units of unit drag and contact stiffness,

```math
U=\tfrac12\sum_{i<j}[R_i+R_j-r_{ij}]_+^2,\qquad
\dot r_i=-\nabla_i U+.021\,u_i(t).
```

Distances use nearest images. The overlap quadratic has no attractive part. The drive is assigned by material label at the quenched positions $`(x_i,y_i)`$. This is a disordered, athermal, bidisperse preparation. The protocol studies isolated finite drive episodes from minima, without the stress history of a steady sheared ensemble.

With $`L`$ the side, generate a transverse field

```math
w_i=\sum_{m=b}^{b+1}
\begin{pmatrix}
a_m\cos(2\pi m y_i/L)+b_m\sin(2\pi m y_i/L)\\
c_m\cos(2\pi m x_i/L)+d_m\sin(2\pi m x_i/L)
\end{pmatrix}
```

using independent standard normal coefficients. Remove translation and normalize the particle RMS to one. The two wavelength bands use $`b=1`$ (long, wavelengths $`L,L/2`$) and 3 (shorter, $`L/3,L/4`$). At each integer time from 1 to 23 independently replace the entire field by a fresh draw with probability $`1-\exp(-1/\tau)`$. Thus the direction autocorrelation at integer lags is $`\exp(-s/\tau)`$ by survival of the field and inversion symmetry of fresh draws. The spatial law and instantaneous RMS remain fixed. All comparisons at a given band start from identical positions and first field within each of 960 independent samples.

Integrate by forward Euler with step .1 for 24 time units. Switch the drive off and requench to the same force criterion. The code maintains a pair list extending .201 beyond each contact distance, rebuilt whenever any particle has moved more than .10. See [glass.cpp](glass.cpp) for the deterministic protocol. Frozen here means a constant field during the whole episode. The finite-rate protocol does not take a quasistatic limit.

## Forecast and event definition

Use the original neighbors within 1.95. For any vector data $`z_i`$ compute

```math
A_i[z]=\arg\min_A\sum_{j\in\mathcal N_i}\|z_j-z_i-A\,r_{ij}^{(0)}\|^2,
```

where $`r_{ij}^{(0)}`$ points from $`i`$ to $`j`$. Predict the highest quarter of sites by $`(A_{xx}-A_{yy})^2+(A_{xy}+A_{yx})^2`$ for $`z=u(0)`$. This strips off rigid translations, rotations and dilatation. The control uses another independent draw on the **same** geometry, allowing for anisotropic sampling of the strain by local neighbors. A retrospective comparator uses $`z=\sum_{s=0}^{23}u(s)`$.

Evaluate the minimized residual per neighbor for the unwrapped displacement from the initial to the final *unforced* minimum. Tag values above .025 in squared small-diameter units. Connect tagged initial neighbors and keep components with at least two sites. This excludes isolated motion and reversible distortions. The statistic is the number of retained sites in the forecast divided by all retained sites, pooled over samples. A cluster counts in proportion to its size. Also report how many samples have any retained cluster.

The 10–90% onset span for retained sites exceeding residual .01 in the frozen pulse (at least five crossings) has medians 12 and 13 in the two bands. This describes the pulse. I withdraw any interpretation as a material avalanche time.

## Results

The parenthetical interval is a pointwise 95% percentile interval for the initial forecast. Resample **entire initial packings and their matched trajectories** 4,000 times, recomputing the pooled ratio each time.

| band | $`\tau`$ | samples with clusters | retained sites | initial forecast % | control % | retrospective % |
|---|---:|---:|---:|---:|---:|---:|
|long|∞|761|51366|28.79 (28.28–29.33)|25.09|28.79|
|long|64|704|44475|28.16 (27.59–28.76)|24.89|28.82|
|long|16|563|30016|27.16 (26.43–27.88)|25.07|28.16|
|long|4|342|11892|24.74 (23.54–25.95)|25.15|28.40|
|long|1|128|3838|24.00 (22.08–25.93)|25.22|27.15|
|shorter|∞|407|16173|26.92 (26.05–27.79)|24.16|26.92|
|shorter|64|379|14706|26.41 (25.47–27.29)|24.45|27.10|
|shorter|16|313|10959|26.13 (25.00–27.28)|24.11|27.34|
|shorter|4|172|4845|25.20 (23.87–26.52)|23.98|26.77|
|shorter|1|65|2149|23.92 (21.69–25.96)|23.64|24.80|

At 16 the paired advantage over control has intervals [1.12,3.05] and [.60,3.47] percentage points respectively. The change from frozen is resolved in the long band at 16 (interval [−2.31,−.99] points), while the shorter band interval [−1.60,.04] includes zero. At 1 the declines from frozen are resolved in both bands, [−6.72,−2.86] and [−5.19,−.91]. A value slightly below 25% alone is insufficient evidence of anticorrelation. At 4 the long-band retrospective gain over the forecast is 3.66 points with interval [2.18,5.07]. The corresponding shorter-band interval [−.10,3.28] still includes zero.

One way to understand the loss is to project the imposed displacement integral onto the initial field. In expectation, its projection divided by the frozen value is

```math
\frac1{24}\sum_{s=0}^{23}e^{-s/\tau}.
```

This follows exactly from redraws. Rapid decorrelation suppresses both the coherent input and how much of it the initial map can anticipate. The disk response and event selection are nonlinear, so the projection alone does not determine the measured overlaps.

## Robustness and relation to previous work

Raising the cutoff to .04 changes the frozen and $`\tau=1`$ forecast fractions to 30.05% and 22.79% (long), 27.41% and 23.75% (shorter). The same trend persists with a .05 integration step on the first 180 packings. For example, with cutoff .025 the long-band endpoint percentages in that subset are 28.68 and 22.14 at both steps. In the shorter band they are 27.41 and 23.64 at .1 and 27.38 and 24.24 at .05. The small rapid-drive subsample is noisy. The paired comparison uses [the additional coarse subset](subset.txt), regenerated by substituting `[(180,10)]` for the two run sizes in [check.py](check.py).

[Output](output.txt) uses 0 for infinite persistence. After the cutoff, band and persistence come retained sites, samples with clusters and the three overlap fractions. Interval pairs refer in order to the initial forecast, its advantage over control, its change from frozen and the retrospective gain over it.

This extends the frozen-field question of [Yielding in dense active matter](https://arxiv.org/abs/2512.03252). Previous [finite-persistence avalanche statistics](https://arxiv.org/abs/2512.00523) and [active–passive spatial control](https://arxiv.org/abs/2610.23696) motivate separating the prevalence of plasticity from conditional location prediction. Here the latter is tested on permanent changes after unloading. The numerical curve applies to the given pulse, spatial modes, density and redraw kinetics. Neither a universal critical persistence nor general behavior for continuously rotating active Brownian particles follows.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
