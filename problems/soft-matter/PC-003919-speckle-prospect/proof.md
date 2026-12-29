# Prospective localization of irreversible rearrangements with a speckle susceptibility map

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Answer

Yes for the following amorphous solid and loading history. A local **change** in a diffraction pattern under a small shear acts as a susceptibility probe. The prediction uses only intensities. It has modest, reproducible spatial skill across two system sizes and degrades at low photon counts.

### Definition fixed before outcome generation

Use a square periodic cell under homogeneous simple shear, divided into $m^2$ square cells in the original material frame, $m=4$ or 5. Each cell has side $4\sqrt{0.37\pi/0.95}$ in small-disk diameter units, about 4.42, and contains 16 particles on average. Consider a given specimen's first irreversible event detectable in the following staircase protocol.

* Apply a positive shear of 0.0005 and equilibrate. Obtain the optical map using just the initial and this loaded configuration. The location forecast is now fixed.
* Unload to zero and equilibrate. Then load successively to $0.001k$, $k=1,\ldots,60$, returning to zero after each step. Each change of the cell is affine and followed by full force relaxation at fixed cell. Continue from the preceding unloaded state.
* At each return to zero, let $\Delta_i$ be particle $i$'s unwrapped displacement from its initial state. Subtract the mean displacement of its original neighbors within 1.65 (excluding itself). An event is the first return at which the maximum norm of this cage-relative residual reaches 0.04. Its location is the **initial cell of the maximizing particle**. This definition rejects ordinary affine motion and requires persistence on unloading. It is an operational threshold that can miss smaller motions.
* An event upon unloading the probe itself has no positive forecast horizon. Separate it from the subsequent-event sample. Record no crossing by 0.060 as right censoring. Neither outcome is used to design the map.

The initial conditions, probe, event rule and estimator were implemented before running the outcome stage. The full list of predicted ranks for every specimen, including all controls, was written and hashed before starting that stage. The two processes regenerate identical preparations from the same seeds. There is no fitting set.

### Material and observation

The 192 small and 96 large preparations are independent random initial conditions for a 50:50 mixture of disks of radii 0.5 and 0.7. Volume fraction in two dimensions is 0.95. Interactions have energy $\frac12(R_i+R_j-r_{ij})_+^2$, with sheared periodic boundaries. Starting positions are independently uniform. Use damped inertial minimization with adaptive time step and velocity mixing (details in [probe.cpp](probe.cpp)) until the maximum particle force is below $10^{-9}$. There is no thermal noise. The particle count is $16m^2$. The only difference between the two cohorts is box size and independent random sampling. In particular the physical resolution stays fixed.

Model each particle as carrying an identical coherent point scatterer. At each cell center use a Gaussian illumination amplitude of width 1.8, cut off at radius 8. For offsets $u_j$ from the center in the unsheared frame, the modeled intensity is

$$
 I(q)=\left|\sum_{|u_j|<8}e^{-|u_j|^2/(2\cdot1.8^2)}e^{i q\cdot u_j}\right|^2 .
$$

This is a forward observation model. In the loaded state it corresponds to steering the beam center with the affine motion, transforming its profile affinely and sampling reciprocal vectors $H^{-T}q$ for the imposed shear matrix $H$. Thus affine motion alone leaves every intensity unchanged. This compensation uses only the known applied deformation. There are 16 angles $(l+0.23j)\pi/16$ with $l=0,\ldots,15$ for each wave number $6+4j,\ j=0,1,2$. The observable discards phase and averages response over the 48 intensities. Neighboring illuminated areas may overlap.

Take independent Poisson readings $n_{aq}$ of means $K I_{aq}$, where $a=0,1$ denotes before and during the small probe and $K=10^5$ is the primary count scale. With $S=n/K$, rank cells by decreasing

$$
 R=\frac{\sum_q [(S_{1q}-S_{0q})^2-(S_{1q}+S_{0q})/K]}
          {\sum_q (S_{1q}^2+S_{0q}^2)}.
$$

The numerator has expectation $\sum_q(I_{1q}-I_{0q})^2$ by the Poisson variance identity. Local brightness normalization reduces simple illumination contrast. No unbiasedness of the ratio is assumed. Motion relative to the imposed shear perturbs scattering phases and hence interference intensities. For a smooth reversible response the leading squared intensity change scales as probe strain squared times squared susceptibility. The test uses the measured change itself. No Hessian, neighbor list, particle coordinate or optical phase is available to the ranking function. Coordinates enter the forward simulator and the independent definition of ground truth.

### Evaluation

Periodic geometry and homogeneous loading are invariant under translations of the specimen. Any fixed geometry-only ranking therefore puts the event at a uniform rank, including after conditioning on an event in the prescribed window. The baseline probability of a hit in the first $m$ cells is $1/m$. The within-specimen AUC for an event ranked $r=1,\ldots,m^2$ is $(m^2-r)/(m^2-1)$, the probability of correctly ranking it against a uniformly sampled other cell. The geometry baseline has mean AUC 0.5.

| Disks | Total | Event at probe | Censored | Subsequent events | Median peak strain at event |
|---|---:|---:|---:|---:|---:|
| 256 | 192 | 5 | 3 | 184 | 0.012 |
| 400 | 96 | 4 | 1 | 91 | 0.010 |

| Disks | Mean AUC, 95% interval | Hit in top $m$, 95% interval | Baseline hit | Top cell alone vs chance |
|---|---:|---:|---:|---:|
| 256 | 0.608 [0.566, 0.649] | 0.386 [0.315, 0.457] | 0.250 | 0.092 vs 0.0625 |
| 400 | 0.666 [0.610, 0.720] | 0.374 [0.275, 0.473] | 0.200 | 0.132 vs 0.040 |

Intervals are percentiles of 10,000 bootstrap draws of **whole specimens** within each cohort. Permuting the full maps between specimens of the same size gives means 0.498 and 0.502. None of 9,999 permutations in either cohort reaches the observed AUC, for a one-sided Monte Carlo test value of 0.0001 using the plus-one correction. This preserves illumination overlap and the actual spatial distributions of both forecasts and outcomes. The primary evidence concerns spatial ranking and the top-region hit rate. For the smaller boxes the top-cell interval alone includes chance.

The effect extends to later events. In specimens whose first event occurs after peak strain 0.005 the AUCs are 0.599 (134 specimens) and 0.679 (64 specimens). At $K=10^4$ the full-sample AUCs are 0.602 and 0.636. At $10^3$ they are 0.489 and 0.620. With noiseless intensities they are 0.608 and 0.656. These controls reuse the same glasses. A low-flux probe can lose predictive power, and the primary count scale is per intensity unit, not per image.

### Scope

This answers the specified prediction question in a simulated amorphous solid with a forward model of local scattering. It provides a route to an optical measurement with affine compensation. Practical tests must also address finite-sized markers, multiple scattering, drifts, detector backgrounds and the available signal before yielding. The simulation makes no experimental claim. The observable predicts a region of elevated risk and has substantial errors. It does not uniquely identify the next failing particle or infer a microscopic yield threshold.

[References and source files](README.md) include the literature on optical precursors and on prediction via local yield stress. The new comparison tests a directly observable intensity statistic prospectively, without reconstructing single-particle coordinates to make the prediction.
