# Does the extra freedom in diameter space buy kinetic stability?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Yes in this model at the main temperature, with a larger advantage for optimizing local energy.** The size histogram changes appreciably. The long-wave objective does its intended structural job, but the resulting samples transform sooner. The weaker of the two size-rule advantages disappears within sampling error on hotter reheating.

## Four preparations of each state

Use a periodic square with $N=m^2$ mobile disks. The initial squared diameters $s_i$ are a shuffled uniform grid from 0.88 to 2.08 inclusive. In all four cells of the experiment $\langle s\rangle=1.48$ and $L^2=\pi N\langle s\rangle/(4\phi)$ with $\phi=0.94$. For minimum-image distance $r$ and $d=(\sqrt{s_i}+\sqrt{s_j})/2$ the pair energy is $[(d/r)^6-1]^2$ below $d$ and zero otherwise. This is a purely repulsive shifted Lennard-Jones core. Call the total energy $U$.

Generate a common disordered state from a square grid by 400 sweeps at temperature 1.5 with displacement half-width 0.13, then 100 downhill sweeps with width 0.035. A sweep attempts $N$ single-particle moves with replacement. Each Cartesian increment is uniform on the signed interval, accepted by Metropolis at positive temperature and by nonincrease at zero. This randomization protocol need not sample an equilibrium liquid.

Starting from that same state, run 160 **athermal** rounds. Each uses a position sweep downhill in $U$ (width 0.03 for 120 rounds, then 0.009) and $N/4$ attempts to update the sizes of two distinct uniformly chosen disks. Cross two diameter rules with two optimization targets.

* **Swap.** Exchange the pair of diameters. This leaves the entire empirical distribution invariant.
* **Free.** Transfer a signed amount uniform in $[-0.09,0.09]$ between the two squared diameters, clipping to their joint feasible interval $[0.81,2.25]$ for each. Only total area and the broad size box are fixed. Successive pair transfers permit continuous changes in every zero-sum direction in the interior.
* **Local.** Accept size changes decreasing $U$. For this interaction the penalty is a sum of local overlap costs.
* **Long wave.** Accept size changes decreasing $B+0.0002U$, where
$$
 B=\frac{1}{4N\langle s\rangle^2}\sum_{q\in\{(1,0),(0,1),(1,1),(1,-1)\}}
 \left|\sum_j s_j e^{2\pi i q\cdot x_j/L}\right|^2 .
$$
This is a long-wavelength packing-density proxy. The small energy penalty discourages extreme overlaps. Neither position moves nor final relaxation are constrained to improve $B$.

Accept size improvements greater than $10^{-12}$. End with 120 downhill position sweeps, 60 at width 0.015 and 60 at 0.004. **Matched cost** means $280N$ position trials and $40N$ diameter trials after common initialization, with both candidate scores evaluated at every diameter trial, using the same random stream per preparation seed. This counts the work of rejected proposals. Acceptance and CPU time need not be equal. At $N=64$ mean accepted size counts are 99, 462, 96, 422 in table order. The comparison is between algorithms at fixed work, not at equal distance traveled in diameter space.

## Transformations and structure

Freeze the resulting diameters permanently. Jump immediately to $T=1.9$ with displacement half-width 0.135 and a fresh random stream paired within the four preparations. Use unwrapped positions, subtract the center-of-mass displacement, and count the fraction $Q(t)$ displaced by less than 0.30 from their prepared positions. Use the first sampled $Q\le0.5$ as the transformation time $t_{50}$, sampling every ten sweeps. Also record a quarter-overlap time, and a half-time with displacement cut 0.22. For a late relaxation control start the displacement clock again halfway through the run with the same mixture. This comparison is imperfect if the late dynamics are still aging.

Order uses $\psi_i=\langle e^{6i\theta_{ij}}\rangle_j$ over neighbors closer than $1.28d_{ij}$. Report the mean local modulus and the modulus of the global mean. Report diameter CV as standard deviation divided by mean. The main cohort comprises 64 matched quadruples with seeds 101–164, $N=64$, 3,600 heating sweeps.

| Target, rule | $U/N$ | $B$ | local sixfold | global sixfold | CV | mean $t_{50}$ | median | late half-time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Local, swap | .2148 | .00306 | .6437 | .2371 | .1215 | 462.8 | 400 | 220.9 |
| Local, free | .1367 | .00262 | .6436 | .2280 | .1424 | 667.0 | 540 | 224.1 |
| Long wave, swap | .3025 | .00066 | .6263 | .2141 | .1215 | 354.2 | 345 | 195.9 |
| Long wave, free | .2203 | .00039 | .6403 | .2252 | .1307 | 430.3 | 365 | 219.7 |

All four main half-time measurements are uncensored in every quadruple. Final mean overlaps are .058, .094, .058, .067. Reheated energies are 1.86–1.91 per particle and global sixfold moduli 0.15–0.18. This supports using loss of memory as a kinetic transformation criterion. It does not establish full thermodynamic equilibration. Two free/local quarter-times are censored and truncated to the duration for contrasts.

The mean fractions in six consecutive diameter bins of width .1 starting at .9 are

| Rule | .9–1 | 1–1.1 | 1.1–1.2 | 1.2–1.3 | 1.3–1.4 | 1.4–1.5 |
|---|---:|---:|---:|---:|---:|---:|
| Both swaps | .109 | .172 | .188 | .203 | .219 | .109 |
| Free local | .149 | .135 | .192 | .219 | .152 | .154 |
| Free long wave | .122 | .152 | .196 | .204 | .211 | .115 |

## Paired differences and sensitivity

Use 10,000 bootstrap resamples of whole seed quadruples. Brackets below are pointwise 2.5 and 97.5 percentiles for the **mean paired difference**, in sweeps. They are descriptive Monte Carlo uncertainty, without a multiple-testing or finite-size correction. The hot cohort uses 32 new seeds at $N=64$, $T=2.5$, 2,400 sweeps. The large cohort uses 20 new seeds at $N=144$, $T=1.9$, 3,200 sweeps.

| Contrast in $t_{50}$ | Main | Hot | Larger box |
|---|---:|---:|---:|
| Free − swap, local | 204 [97,324] | 77 [0.6,154] | 151 [27,282] |
| Free − swap, long wave | 76 [22,131] | −1 [−33,33] | 143 [77,209] |
| Long wave − local, swap | −109 [−170,−51] | −39 [−86,9] | −115 [−216,−19] |
| Long wave − local, free | −237 [−352,−130] | −117 [−189,−48] | −123 [−272,5] |

In the main cohort the interaction (second row minus first) is −128 [−257,−7]. In the larger box it is −8 [−153,138]. Thus the **ranking of the gains** has much weaker support across sizes than their signs at 1.9. At the smaller displacement cut the main local advantage remains 84 [47,123] whereas the long-wave advantage becomes 16 [−12,43].

Subtracting each sample's late half-time gives free-minus-swap differences of 201 [96,315] and 52 [1,105] in the main cohort. A slower liquid alone would have produced comparable changes in the late clock. Still, diameter adjustment simultaneously changes the material, access to moves and the arrangement. These four protocols cannot attribute the gain purely to a histogram effect. In particular the local target's free-size gain occurs while the paired local sixfold change is −0.00006 [−0.00597,0.00619]. Meanwhile targeting $B$ lowers it by 0.00240 under swaps and 0.00223 under free sizes, despite shortening the main transformation times. Neither stronger sixfold order nor a smaller value of this particular low-wavevector score is necessary for the observed stability gain.

The [two motivating papers](README.md) discuss optimization and diameter dynamics. These data specify one preparation, two proposal kernels and a finite-time definition of transformation. There is no extrapolation to an ideal glass, no assertion of exact hyperuniformity and no assumption that the two finite sizes control long-range crystallinity.
