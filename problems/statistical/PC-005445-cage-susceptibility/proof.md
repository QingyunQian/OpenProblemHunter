# A planted-box estimator and explicit cage-selection sensitivity at reduced density 5.10

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Target and protocol

The finite-$d$ question calls for an estimation protocol. At finite time the quantity is operational and depends on how escape is handled. I report both the literal all-tag statistic and a fully specified in-cage statistic, including between-cage variation. I do not extrapolate either to an infinite-time plateau.

Set $\widehat\varphi=5.10$ (above the reference $\simeq4.81$ in Fig. 2 of the source), sphere diameter one. In a periodic box take $L^d=NV_d(1)/(d\widehat\varphi)$, where $V_d(1)$ is the unit-radius ball volume. Each side exceeds two. Draw uniform particle positions and uniform independent pair shifts conditioned on no overlap. Equivalently, plant the **relative** shifted vectors independently uniformly on the minimum-image cube outside the unit ball and store antisymmetric copies. Indeed conditional on any initial coordinates the translation of each independent shift preserves uniform measure, and the acceptance volume is independent of the coordinates. This samples the planted joint ensemble. Its disorder marginal is weighted by allowed volume. Equivalence to an unweighted finite-box quenched average is not assumed.

Hold shifts fixed. A sweep is $N$ random-with-replacement attempts at a uniformly chosen particle and axis. Use a uniform displacement in $[-0.7/d,0.7/d]$ and reject on any overlap. The symmetric hard-sphere Metropolis step preserves conditional equilibrium. Track unwrapped displacements relative to the centre of mass so rigid drift is excluded. Check every pair distance independently from stored vectors at all six checkpoints.

Take $Y=d|r|^2$ at sweep counts $160,320,\ldots,5120$ in powers of two. For each tag set $I_R=1$ if **all six** observations have $Y<R$. Primary cage convention $R=1$ means displacements smaller than $1/\sqrt d$ at the checks. Also use $R=2,\infty$. This common window selection allows the same cage sample at 2560 and 5120. It can miss departures followed by return. It also deliberately suppresses some valid large cages. Accordingly report the unselected answer and the retention probability alongside it. The pilot stopping at 640 still showed appreciable growth, so the longer run uses fresh seeds.

## Bias and uncertainty

In box $b$ record the three per-tag means of $(I_R,I_RY,I_RY^2)$ as $Z_b$. Tags within a box need not be independent. With $B$ independent boxes, let $m=B^{-1}\sum_b Z_b$ and compute
$$
 \Delta_R=m_1/m_0,\qquad F(m)=d(m_0m_2/m_1^2-1).
$$
This is the variance of the pooled displacement distribution divided by its squared mean and multiplied by $d$. In particular, averaging ratios formed separately in each cage would miss a between-cage term. For $R=\infty$ the three means reduce to one and the two ordinary moments. For a variance estimate in unnormalized units use $\Delta_R^2F(m)$.

For smooth moment functionals the leading plug-in bias is $\mathrm{tr}(F''(\mu)\mathrm{Cov}(Z_b))/(2B)$ by Taylor expansion at the population moments. For a literal expansion with a bounded inverse use a fixed small positive floor below the population first weighted moment. With fixed maximum lag displacements are bounded and the probability of hitting the floor is exponentially small. Here no run required regularization. Recompute leaving out box $b$, and report $B F(m)-(B-1)\overline{F_{-b}}$ which removes that leading term. The difference estimates finite-sample bias, not selection bias. Resample **boxes** 1999 times and take percentile 95% intervals of the plug-in estimate, with the same selection inside each resampled box. These are nominal sampling intervals, not coverage guarantees for rare unseen tails. Independent half-batches for the unfiltered ratio are also printed.

## Validation in five ensembles

Use the last two lags as a plateau diagnostic. Call the chosen window acceptable for a finite-lag estimate if both the mean and ratio move by less than 10% relative to the earlier value. This is a descriptive tolerance, not a test of time independence. The table shows retention, the two jackknife ratios for $R=1$, the later bootstrap interval, and later ratios for the two other cuts.

|d|N|B|keep|2560|5120|95%|$R=2$|all|
|---:|---:|---:|---:|---:|---:|---|---:|---:|
|3|96|56|.931|2.497|2.487|2.369–2.602|3.389|4.010|
|4|96|56|.981|2.943|2.980|2.862–3.092|3.712|4.805|
|3|144|36|.898|2.354|2.307|2.195–2.424|3.337|4.989|
|4|144|36|.949|2.514|2.595|2.489–2.696|3.438|4.639|
|5|176|32|.966|2.839|2.795|2.709–2.881|3.794|4.371|

For example, at $(4,96)$ the selected mean rises from 0.17712 to 0.18938. The ratio changes by about 1.25%. The plug-in at the later time is 2.97815 and the bias correction adds 0.00139. The unfiltered ratio rises from 3.778 to 4.805 and **fails** the plateau diagnostic. The upper 1% of observations contributes 31.2% of the unfiltered second moment. A small jackknife correction cannot diagnose that systematic change. For all five $R=1$ samples both diagnostics pass. The raw data summaries, including quantile cuts and acceptance rates, are in [checks](checks.md).

At each common $N$, the selected ratio increases from $d=3$ to $4$. The pronounced size shift for $d=4$ and the cutoff response preclude interpreting this as a universal slope. For comparison with a prediction for the unconditional ratio, use the unfiltered column only after its own plateau check passes. For a restricted-cage prediction apply exactly the same cutoff and drift convention to the comparator. If that distinction cannot be made, quote the sensitivity across definitions with the individual sampling intervals. These results validate a finite-$d$ estimation and rejection procedure, not an asymptotic $1/d$ coefficient.
