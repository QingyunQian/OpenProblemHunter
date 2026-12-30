# Angular omissions in a finite-site diffraction experiment

**Partial result.** The earlier fifth-cell lattice repeated frequencies. Its counts cannot isolate the angular effect. The experiment below replaces it throughout.

## Target and knowledge available to the solver

Use a cubic cell of edge 7.8 Å, identical ideal scatterers and kinematic intensities divided by the known single-site intensity factor. Four fractional positions are
$$
 (.097,.123,.167),\quad (.184,.302,.415),\quad (.371,.139,.338),\quad (.319,.369,.144).
$$
For each site make three decoys displaced 0.033 along one of the cell axes plus a separately sampled three-component jitter uniform on $[-0.008,0.008]^3$. The [program](verify.py) fixes the seed and ordering, and the [output](checks.txt) prints the library sites. The phaser receives the 16 possible sites as a set, four occupancies and the cell. This is a deliberately informative prior. Close pairs and all other combinations are allowed, with no scoring preference for a particular assignment. Exhaustive least squares tests all $\binom{16}4=1820$ subsets. The phases returned are the arguments of the winning structure factors where defined. A tie with the target counts as failure.

For each radius $R=3,5,8$ use the lexicographically positive integer triples $0<|h|\le R$, one per Friedel pair. Compute
$$
 I_A(h)=\left|\sum_{x\in A} e^{2\pi i h\cdot x}\right|^2.
$$
The true coordinates have denominator 1,000 and the triples including both signs are distinct modulo 1,000. More directly, the code checks that **all target intensities in each list differ** even rounded to nine decimals. It checks that every tested mask separates the noiseless target from every competitor. This rules out the prior frequency duplication. Independence of the measurement errors is a further assumption, and the intensities still depend on a common set of coordinates.

## Matched trials

For each axis $a$ in [001], [100], [110], [111], sort by $(h\cdot a)^2/(|h|^2 |a|^2)$ ascending (round the key to twelve decimals, break rim ties by list order). Retain the nearest integer to 20%, 50% or 80% of the list, with halves rounded up. The two omitted polar caps give one cone modulo inversion. In each comparison select the same count independently and uniformly without replacement on each exact $|h|^2$ shell. Thus the maximum observed squared radius $d_{\max}$ and the entire radial histogram match. Use $7.8/\sqrt{d_{\max}}$ Å for achieved resolution. For instance [111] at $R=8$ and 211 retained has $d_{\max}=62$ in both arms, below the nominal cutoff 64.

For each mask $M$, set $s_M$ to the RMS of the retained target intensities and add $s_M\xi_h/q$, where $q=0.5,1,2,4$ and the $\xi_h$ are independent standard normals. Negative background-subtracted samples are allowed. Use common standardized noise on shared reflections and reuse the realization over $q$. Each geometry uses 480 independent pairs with a fresh spread mask per pair. Rates for different noise levels are correlated.

For a competitor define $D=I_B-I_A$. The excess sum of squares, multiplied by $q>0$, equals $q\sum_M D^2-2s_M\sum_M D\xi$. Each denominator $\sum_M D^2$ is checked positive. Hence success occurs exactly when $q$ exceeds the maximum ratio $2s_M\sum_M D\xi/\sum_M D^2$. This shortcut scores the exhaustive solver. Both arms of the first pair of every geometry are cross-checked against direct minimization at $q=2$.

## Outcomes

At $R=5$, 51 of 257 retained, $d_{\max}=25$ and $q=2$, counts are out of 480. Differences and standard errors are in percentage points.

|axis|cone|spread|cone minus spread|paired SE|
|---|---:|---:|---:|---:|
|[001]|36|100|−13.333|2.221|
|[100]|52|97|−9.375|2.254|
|[110]|77|69|+1.667|2.377|
|[111]|103|113|−2.083|2.636|

The SE is 100 times the sample standard deviation of the paired indicator differences divided by $\sqrt{480}$. Zero estimated error at saturation gives no guarantee of certainty. The [complete output](checks.txt) includes all 144 conditions. At $R=8$, 211 retained and $q=2$, [001] yields 350 versus 468 and [110] yields 467 versus 461. The penalty varies with orientation even for a fixed crystal. Different axes need not share identical shell histograms with one another. These are conditional comparisons to each axis's matched control. A population result would need other structures, realistic angle sampling, position uncertainty, scattering and detector models and alternative phasers. See [MicroED data standards](https://journals.iucr.org/c/issues/2025/07/00/nh3003/) for experimental context.
