# A dose-dependent connectivity bound for wrapped phase plateaux in overlapping electron scans

Partial result for a loop-free path of two-pixel exposures on a 4 by 4 object. The joint likelihood factors in edge coordinates. Redundant two-dimensional scans remain open.

Under random phase filling of disconnected components, projection and joint maximum likelihood both approach $`\pi\sqrt5/4`$ RMS radians at zero dose. Constant filling gives 0.05030 here. The connectivity bound is independent of amplitude overlap $`o`$ at fixed bridging. At small overlap, the high-dose boundary of the 90% plateau scales as $`\Theta(o^{-2})`$ for both methods by a Gaussian limit, with finer paired sweeps below. Unlike separate Gerchberg–Saxton reconstructions in [Fig. 4 of arXiv:2408.10590](https://arxiv.org/pdf/2408.10590#page=9), neither method averages separately wrapped images. Such averaging reduces the random variance by the snapshot count, an effect absent from a single joint fit. The common plateau in this example depends on how missing phases are assigned.

## Geometry and matched likelihood

Visit a $`4\times4`$ field on a serpentine nearest-neighbor path numbered 0 through 15 (reverse direction on alternate rows). For reproducibility set the phase at path index $`i`$ to

```math
\phi_i=0.04(-1)^{\lfloor i/3\rfloor}+0.012[(7i\bmod5)-2]
```

in radians, with unit transmission magnitude. Illuminate pair $`(i-1,i)`$ with amplitudes $`(\sqrt{1-\alpha},\sqrt\alpha)`$ in path order and a known quadrature phase offset. Successive supports share a pixel. The normalized amplitude overlap is $`o=\sqrt{\alpha(1-\alpha)}`$, and the two-beam visibility is $`2o`$ before detector contrast loss. Increasing overlap here means increasing common amplitude, not changing the number of support sites.

Use a two-point Fourier readout with two known contrast classes, implemented for example by randomly routing each electron with equal probability to one of two recorded detector settings with symmetric output-bit errors. The bit error rates 0.04 and 0.31 give visibility factors 0.92 and 0.38. The resulting four independent Poisson means on edge $`i`$ are

```math
\mu_i(1+v_k\sin\delta_i)/4,\qquad v=2o(0.92,-0.92,0.38,-0.38),\qquad
\delta_i=\phi_i-\phi_{i-1}.
```

This is a sparse two-lobe ptychographic scan with a diffraction analyzer, not a circular-aperture model. The quadrature readout is one-to-one on the weak branch $`[-\pi/2,\pi/2]`$.

For dose $`d`$ per pixel take $`\mu_i=2d(1-f)`$ on the eight odd edges and $`2df`$ on the seven even connecting edges. In the geometric scan set $`f=1/2`$ and vary $`\alpha`$. For the bridge scan set $`\alpha=1/2`$ and vary $`f`$. In both experiments each interior pixel gets exactly $`d`$ in expectation. Supply the missing endpoint fluence by single-site shots (no phase information). The total expected delivery is $`16d`$. The count model, single-site shots and truth are common to the two reconstructions.

## Two nonlinear estimators

For a hit edge let $`c_k`$ be counts and $`n`$ their sum. Orthogonally project normalized measured intensities $`c/n`$ onto the physically allowed segment $`p(y)=(1+vy)/4`$, then project to phase differences via the weak branch:

```math
\hat\delta_{\rm proj}=\arcsin\!\left(\operatorname{clip}_{[-1,1]}\frac{4v\cdot c}{n\|v\|^2}\right).
```

The consistency projection integrates all edge differences to a single phase object. Because the overlap graph is a tree, every edge assignment integrates, so another such projection cycle cannot improve consistency. This is an intensity projection, not a claim about convergence of an iterative ePIE algorithm.

The joint Poisson fit maximizes $`\sum_{ik}c_{ik}\log(1+v_k\sin\delta_i)`$ up to constants. Fix $`\phi_0=0`$ in the estimate and subtract the true reference in the error. The change from pixel phases to edge differences is bijective in this gauge on the chosen branch. Hence the joint optimum separates exactly, despite the shared pixels. Maximize each concave log likelihood over $`y\in[-1,1]`$ by clipping at a boundary or solving $`\sum_k c_k v_k/(1+v_k y)=0`$. The code uses 33 bisections after multiplying by positive denominators. Both procedures are given the same weak-branch information on observed edges. No priors penalize large absolute reconstructed phases.

A zero-count edge supplies no likelihood information. Assign an independent uniform global phase to each disconnected component except the one containing the reference. This is a maximum-likelihood tie rule on the unconstrained component phases. The weak-branch choice fixes the twofold ambiguity only on measured edges. A smoothness prior across gaps changes this experiment. The code analytically averages the disconnected offsets, which also avoids simulating the unneeded suffix for error statistics.

## Where saturation comes from

Let $`e_j`$ denote the error with the reference removed, reduced to $`[-\pi,\pi)`$. Report $`R^2=\mathbb E\sum_j e_j^2/16`$ and $`C=\mathbb E\sum_{j=1}^{15}\cos e_j/15`$. The latter excludes the fixed pixel. For either method set

```math
q_j=\prod_{i=1}^j(1-e^{-\mu_i}),\qquad \bar q=\frac1{15}\sum_{j=1}^{15}q_j.
```

A missing link makes $`e_j`$ uniform. Conditional on connectivity its square lies in $`[0,\pi^2]`$. Therefore with $`R_0^2=15\pi^2/48`$,

```math
1-\bar q\le R^2/R_0^2\le1+2\bar q,\qquad |C|\le\bar q .
```

For example $`\bar q\le0.05`$ suffices to be within five percent of the zero-dose RMS. This is a conservative plateau test, not a fit. At equal edge fluence $`\bar q=b(1-b^{15})/[15(1-b)]`$, $`b=1-e^{-d}`$. Lower bridge fluence suppresses connectivity to distant sites. At $`d=4`$, $`\bar q`$ falls from 0.8653 to 0.1321 on reducing $`f`$ from 0.5 to 0.05. At fixed $`f`$, geometric overlap does not affect these hit probabilities. It affects the **conditional** errors.

Indeed the information in edge coordinates is diagonal with entries

```math
I_i=\frac{\mu_i\cos^2\delta_i}{4}\sum_k\frac{v_k^2}{1+v_k\sin\delta_i}.
```

The pixel information is the corresponding anchored weighted graph Laplacian. At high dose the likelihood MSE tends at leading order to $`\sum_{i=1}^{15}(16-i)/(16 I_i)`$ by integrating independent errors. Small phases give $`I_i\simeq0.4954\,\mu_i(2o)^2`$. Thus on decreasing geometric overlap the high-dose extrapolation encounters order-one errors at a dose scaling as $`o^{-2}`$. The actual wrapped RMS is bounded and cannot track that extrapolation. A detector with strictly positive counts but tiny visibility can lose phase precision even when every link is hit.

## Overlap scaling for both estimators

Use equal fluence and define the high-dose boundary as the supremum of doses with population RMS at least $`0.90 R_0`$. This definition does not assume monotonicity. Write $`v=2o u`$ and $`A=\sum_k u_k^2/4=0.4954`$. Hold $`\lambda=d(2o)^2`$ positive and fixed as $`o\to0`$. For each edge with true sine $`y_0`$,
```math
 S=v\cdot c \ \Longrightarrow\ N(\lambda A y_0,\lambda A),\qquad
 \sum_k v_k^2 c_k\longrightarrow\lambda A,\qquad n/d\longrightarrow1.
```
The second and third convergences are in probability by the Poisson variances. The first follows from independent Poisson normal limits. In particular, missing edges have vanishing probability. Uniformly for $`|y|\le1`$ the log likelihood relative to zero is $`Sy-\frac12 y^2\sum_k v_k^2c_k+O(no^3)`$, with remainder tending to zero in probability. Its limiting quadratic has a unique maximum on the interval. The projection divides $`S`$ by $`(n/d)\lambda A`$. Consequently both estimators converge jointly to the same random angle on each edge,
```math
 \arcsin\!\big(\operatorname{clip}_{[-1,1]}(y_0+Z/\sqrt{\lambda A})\big),
```
with independent standard Gaussians across edges. Bounded continuous squared circle distance transfers this to convergence of the risks.

As $`\lambda`$ decreases to zero in this *limiting experiment*, the recovered angles become independent fair signs times $`\pi/2`$. At odd path lengths the cumulative estimate is equally likely to be either of $`\pm\pi/2`$, and at positive even lengths either zero or $`\pi`$. With $`h_j=\phi_j-\phi_0`$, the corresponding expected squared errors are $`\pi^2/4+h_j^2`$ and $`\pi^2/2-\pi|h_j|+h_j^2`$. Since $`|h_j|\le0.128`$, eight odd and seven even terms divided by sixteen exceed $`0.9^2 R_0^2`$. A sufficiently small **fixed positive** $`\lambda`$ therefore gives the lower bound on the high-dose boundary. This double limit is distinct from zero dose at fixed overlap.

Conversely on any sequence with $`o\to0`$ and $`\lambda\to\infty`$ the same likelihood expansion divided by $`\lambda`$ converges uniformly in probability to $`A(y_0 y-y^2/2)`$, since the scaled remainder is $`O_P(o)`$. The normalized projection converges to $`y_0`$ as well. Both RMS values tend to zero. Thus no such sequence can belong to the plateau. At each fixed positive overlap consistency at high dose also follows from the Poisson law of large numbers and the unique fitted probabilities. The supremum is finite and scales as $`\Theta(o^{-2})`$ for small overlap. This argument bounds the actual wrapped-risk boundary without treating the information extrapolation as the estimator risk.

## What is wrapped before averaging

For Fig. 4 of [the random-phase TEM study](https://arxiv.org/pdf/2408.10590#page=9), the Gerchberg–Saxton method wraps each realization before averaging. The reported level scales as $`1/\sqrt{N_{\rm RPI}}`$. The maximum-likelihood reconstruction uses one shared phase object and lacks that realization-count effect. Our count projection also uses one pooled data set. Its limiting plateau agrees with likelihood because both use the same uniform tie rule, even on a completely unobserved field. Neither saturation alone nor its height establishes a GS-specific mechanism.

A direct control is to split each edge dose equally among $`s`$ independent snapshots, reconstruct each separately with the same reference, take principal pixel phases, and average these real numbers. At zero dose each non-reference estimate is uniform with variance $`\pi^2/3`$. For the ordinary squared error of this average before a final wrap, the exact all-pixel expectation is
```math
 R_0^2/s + \frac1{16}\sum_{j=1}^{15}h_j^2 .
```
A final wrap can only reduce this expression because the true phases are small and we use nearest representatives. Alternatively, averaging the individually wrapped **errors** gives exactly $`R_0^2/s`$ in expectation for the mean-square statistic, since each error is centered uniform. The latter is a diagnostic requiring truth. Assigning phase zero to every unmeasured component root gives RMS 0.05030 at zero dose for the stated object, the square root of the second term alone. Thus a small RMS can arise from a fill convention with no recovered information.

## Matched runs

The full sweep in the output uses 2400 independent repetitions per point, seeded and paired between methods. Here $`C`$ is for likelihood. Values rounded to two or three decimals are descriptive Monte Carlo results. The final columns of the output include the largest standard error of the two mean squares and $`C`$, and the sum of edge informations. Standard error for an RMS follows by dividing the corresponding mean-square standard error by twice the RMS.

| $`d`$ | $`f`$ | $`o`$ | projection RMS | joint RMS | $`C`$ |
|---|---|---|---|---|---|
| 0.125 | 0.50 | 0.500 | 1.752 | 1.754 | 0.000 |
| 4 | 0.50 | 0.500 | 1.605 | 1.678 | 0.070 |
| 16 | 0.50 | 0.500 | 1.077 | 1.140 | 0.511 |
| 16 | 0.50 | 0.400 | 1.310 | 1.336 | 0.368 |
| 16 | 0.50 | 0.218 | 1.645 | 1.651 | 0.097 |
| 16 | 0.05 | 0.500 | 1.596 | 1.648 | 0.103 |
| 64 | 0.50 | 0.500 | 0.499 | 0.500 | 0.877 |

For an operational onset take the first sampled dose on descending from 64 giving projection RMS at least $`0.90R_0`$. On the stated grid it is 4 at balanced overlap and bridging, 16 for the smallest overlap with balanced bridging, and 16 for the weakest bridging at balanced overlap. The grid does not locate a sharp threshold. More precise dose resolution can be obtained directly using the supplied sweep. The projection can outperform likelihood under wrapped loss at low counts, since likelihood maximization is not risk minimization. The plateau by itself is not evidence of successful recovery or a phase transition. Wrapping caps accumulated errors and the unresolved component phases make the limiting level exact under the declared gauge rule.

## Increased dose resolution

The extra runs use 4,800 samples per point and the same counts for the two estimators. For orientation $`0.9R_0\simeq1.581`$. The following **brackets of sampled values** have a low-dose endpoint above the threshold and a high-dose endpoint below it in both columns.

| overlap | doses | projection RMS | likelihood RMS |
|---|---|---|---|
| 0.500 | 4, 8 | 1.623, 1.434 | 1.675, 1.524 |
| 0.400 | 6, 9 | 1.611, 1.519 | 1.637, 1.552 |
| 0.300 | 10, 16 | 1.616, 1.510 | 1.625, 1.528 |
| 0.218 | 18, 26 | 1.619, 1.543 | 1.624, 1.549 |

The sampled values near the threshold are noisy. In particular the 0.500 projection RMS at dose 5 is 1.579 and the 0.400 likelihood RMS at dose 8 is 1.585. The maximum standard error column is about 0.02 in mean-square units there, giving RMS errors around 0.006. The brackets illustrate the shift and are not confidence intervals or estimates of an exact universal prefactor.

## Context and sources

The random TEM comparison in arXiv:2408.10590 motivates the plateau question. I use a signal statistic alongside phase error in the spirit of arXiv:2507.19476 and compare a count projection with a Poisson objective (see also arXiv:2512.12401). This contribution gives a solvable overlap geometry, bounds and paired simulations. I found no earlier Commons answer.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6813) · [arXiv 2408.10590](https://arxiv.org/abs/2408.10590) · [arXiv 2507.19476](https://arxiv.org/abs/2507.19476) · [arXiv 2512.12401](https://arxiv.org/abs/2512.12401)
