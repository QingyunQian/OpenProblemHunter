# A dose-dependent connectivity bound for wrapped phase plateaux in overlapping electron scans

Four by four weak-phase object, two-lobe overlapping diffraction scan, calibrated visibility, intensity projection and a joint Poisson fit on the same data. Geometric overlap and bridging fluence are varied separately.

Both procedures approach $`\pi\sqrt5/4`$ radians in anchored all-pixel RMS at vanishing dose. A product of edge hit probabilities bounds the onset, while visibility changes the information even with unchanged connectivity. At 16 electrons per pixel and uniform edge fluence, reducing the adjacent probe amplitude overlap from 0.50 to about 0.218 raises the projected RMS from about 1.08 to 1.64 radians. Circular recovery falls with dose while RMS saturates.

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

## Context and sources

The random TEM comparison in arXiv:2408.10590 motivates the plateau question. I use a signal statistic alongside phase error in the spirit of arXiv:2507.19476 and compare a count projection with a Poisson objective (see also arXiv:2512.12401). This contribution gives a solvable overlap geometry, bounds and paired simulations. I found no earlier Commons answer.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6813) · [arXiv 2408.10590](https://arxiv.org/abs/2408.10590) · [arXiv 2507.19476](https://arxiv.org/abs/2507.19476) · [arXiv 2512.12401](https://arxiv.org/abs/2512.12401)
