# PC-5445 · Contact-density calibration and a negative control for finite-time cage selection

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5445) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12111#issuecomment-8175911124) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/dc5d32823ca102d2b9703843b68250d033b85692/problems/statistical/PC-005445-cage-susceptibility)

## Target and protocol

The finite-$d$ question calls for an estimation protocol. At finite time the quantity is operational and depends on how escape is handled. I report both the literal all-tag statistic and a fully specified in-cage statistic, including between-cage variation. I do not extrapolate either to an infinite-time plateau.


## A sequence at fixed local density

In a finite planted box distinguish the nominal reduced density $\widehat\varphi_{\rm nom}=NV_d/(d L^d)$ from the contact value $\widehat\varphi_{\rm loc}=(N-1)V_d/[d(L^d-V_d)]$. Here $V_d$ is the unit-radius ball volume. The allowed volume for each independent shifted relative vector excludes a unit ball, so the latter value governs the mean number of neighbours in an infinitesimal contact shell. The old small-box comparison at nominal 5.10 is withdrawn. In this experiment set
$$
 L^d=V_d\left(1+\frac{N-1}{5.10d}\right),\qquad
 \widehat\varphi_{\rm nom}=\frac{5.10N}{N-1+5.10d}.
$$
This keeps the local density exactly 5.10. It targets nominal 5.10 only in the limit. For example the nominal values at $d=4$ are 4.632 and 4.855 for $N=192,384$ respectively. This removes one specific drift without asserting that all finite-size effects disappear.
Each side exceeds two. Draw uniform particle positions and uniform independent pair shifts conditioned on no overlap. Equivalently, plant the **relative** shifted vectors independently uniformly on the minimum-image cube outside the unit ball and store antisymmetric copies. Indeed conditional on any initial coordinates the translation of each independent shift preserves uniform measure, and the acceptance volume is independent of the coordinates. This samples the planted joint ensemble. Its disorder marginal is weighted by allowed volume. Equivalence to an unweighted finite-box quenched average is not assumed.

Hold shifts fixed. A sweep is $N$ random-with-replacement attempts at a uniformly chosen particle and axis. Use a uniform displacement in $[-0.7/d,0.7/d]$ and reject on any overlap. The symmetric hard-sphere Metropolis step preserves conditional equilibrium. Track unwrapped displacements relative to the centre of mass so rigid drift is excluded. Check every pair distance independently from stored vectors at all six checkpoints.

Take $Y=d|r|^2$ at sweep counts $160,320,\ldots,5120$ in powers of two. For each tag set $I_R=1$ if **all six** observations have $Y<R$. Primary cage convention $R=1$ means displacements smaller than $1/\sqrt d$ at the checks. Also use $R=2,\infty$. This common window selection allows the same cage sample at 2560 and 5120. It can miss departures followed by return. It also deliberately suppresses some valid large cages. Accordingly report the unselected answer and the retention probability alongside it. The revised size study uses fresh seeds.

## Bias and uncertainty

In box $b$ record the three per-tag means of $(I_R,I_RY,I_RY^2)$ as $Z_b$. Tags within a box need not be independent. With $B$ independent boxes, let $m=B^{-1}\sum_b Z_b$ and compute
$$
 \Delta_R=m_1/m_0,\qquad F(m)=d(m_0m_2/m_1^2-1).
$$
This is the variance of the pooled displacement distribution divided by its squared mean and multiplied by $d$. In particular, averaging ratios formed separately in each cage would miss a between-cage term. For $R=\infty$ the three means reduce to one and the two ordinary moments. For a variance estimate in unnormalized units use $\Delta_R^2F(m)$.

For smooth moment functionals the leading plug-in bias is $\mathrm{tr}(F''(\mu)\mathrm{Cov}(Z_b))/(2B)$ by Taylor expansion at the population moments. For a literal expansion with a bounded inverse use a fixed small positive floor below the population first weighted moment. With fixed maximum lag displacements are bounded and the probability of hitting the floor is exponentially small. Here no run required regularization. Recompute leaving out box $b$, and report $B F(m)-(B-1)\overline{F_{-b}}$ which removes that leading term. The difference estimates finite-sample bias, not selection bias. Resample **boxes** 1999 times and take percentile 95% intervals of the plug-in estimate, with the same selection inside each resampled box. These are nominal sampling intervals, not coverage guarantees for rare unseen tails. Independent half-batches for the unfiltered ratio are also printed.


## Independent check of contact geometry

For a trial axial displacement of magnitude $h$ define
$$
 D_d(h)=I_{\min(1,h^2/4)}(1/2,(d+1)/2),
\quad
 f(h)=D_d(h)-[1-D_d(L-h)].
$$
Here $I$ is the regularized incomplete beta function. Two unit balls separated by $h$ overlap in two equal spherical caps. Integrating the cross-sectional area proportional to $(1-x^2)^{(d-1)/2}$ between zero and $h/2$ gives the **nonoverlap** fraction $D_d(h)$. On the torus subtract the extra overlap with the axial periodic image at distance $L-h$, relevant in the smallest five-dimensional cell. Since $L>2$ there are no other overlapping images for these proposals. The newly excluded volume per neighbour is $V_d f(h)$. Independence under the planted equilibrium joint law and stationarity of the Markov chain therefore give exact average acceptance
$$
 \int_0^1 \left[1-\frac{5.10d}{N-1} f(.7z/d)\right]^{N-1} dz .
$$
This tests the local density calibration independently of the displacement estimator. It does not test equilibration inside one particular cage. At $(4,384)$ the prediction is .313854 and the simulation gives .313632 ± .001165. The output lists the checks for every cell.

## Size and time dependence

The table gives the 5120-sweep statistics. Ratios use the box jackknife correction. The interval is the nominal percentile interval for the $R=1$ plug-in statistic. The first four columns after $B$ use that same selection.

|$d$|$N$|$B$|retention|mean $Y$|ratio|95% interval|ratio $R=2$|raw ratio|
|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
|3|192|20|.791|.261|2.078|1.984–2.166|3.086|4.919|
|3|384|16|.799|.281|1.941|1.889–1.996|2.664|4.871|
|4|192|20|.833|.306|2.005|1.900–2.104|2.948|4.715|
|4|384|16|.819|.313|1.969|1.902–2.034|3.042|4.652|
|4|768|12|.827|.318|2.013|1.952–2.074|2.912|4.679|
|5|192|20|.850|.347|2.106|2.027–2.179|3.072|4.714|
|5|384|16|.866|.341|2.116|2.044–2.185|3.067|3.986|

To test residual size effects, compute differences of the plug-in moments under doubling and combine independent box jackknife errors in quadrature. From 192 to 384 the $R=1$ ratio changes by −.136 ± .056, −.036 ± .065 and +.011 ± .055 in dimensions 3, 4 and 5. At $d=3$ even the selected mean changes by +.0202 ± .0054. For $d=4$ the further increase from 384 to 768 changes the selected mean by +.0052 ± .0058 and the ratio by +.045 ± .048. The raw ratio changes by +.033 ± .267. The differences depend on selection. In particular at $d=3$ the $R=2$ ratio changes by −.422 ± .087. No percent-level size-convergence claim is made. [Appendix A of the reference study](https://arxiv.org/pdf/2312.07643#page=7) uses substantially larger systems to control finite-size effects.

The last two lag estimates use the same boxes and tags, so the uncertainty of relative growth is evaluated by paired box deletion. At $d=4,N=384$ the raw mean grows by 11.43 ± 1.73 percent between 2560 and 5120 sweeps. The selected mean grows by 3.68 ± 1.69 percent at $R=1$, while its ratio falls by 5.14 ± 2.27 percent. The last-lag ratio's box correction is only +.00062 there. Apparent stability after truncation cannot identify an unconditioned plateau.

## Does thresholding recover a known cage?

As a negative control take **no escapes**, with a single isotropic Gaussian cage of fixed variance. Draw the reference and six checkpoints independently from that cage, retaining the same reference for all differences. Scale so $Y=.42\,\chi_d^2/d$ marginally. The target ratio is exactly 2. This is a calibration case, not the interacting mean-field prediction at 5.10. At a single checkpoint the cap $R$ gives ratio
$$
 d\left[(1+2/d)\frac{P_0P_2}{P_1^2}-1\right],
 \quad P_j=\frac{\gamma(d/2+j,Rd/(2\cdot .42))}{\Gamma(d/2+j)} ,
$$
by truncated gamma moments. For the six-check rule a simulation of 30 independent batches of 20000 tags gives $R=1$ ratios 1.465 ± .003, 1.542 ± .003 and 1.596 ± .003 in $d=3,4,5$. With $R=2$ they are 1.876, 1.952 and 1.971. The raw controls give 2.000, 2.006 and 1.990. Thus the same selection creates an artificial dimension dependence even without any escape to remove. The unfiltered rule passes this control but is vulnerable to the observed finite-lag drift in the interacting boxes. None of the three columns is validated as a converged mean-field comparator here.

The included arrays Yd_N.npy use axes (box, lag, quantity), with cumulative acceptance in column zero followed by the tagged $Y$ values. Run python3 -B verify.py --simulate to recompute the planted trajectories from the supplied C++ source. The separate control program uses the archived arrays for size differences.


## Scope of the conclusion

Finite-time estimator diagnostics only. The size checks and a transport-independent acceptance formula address contact-density drift. They do not certify a converged caging plateau, select an unbiased escape rule or establish a comparison to the interacting mean-field prediction.

[Sources and reproduction](README.md)
