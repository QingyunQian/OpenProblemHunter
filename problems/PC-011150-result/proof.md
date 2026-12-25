# A parameter-free onset-speed bound excludes smooth diffusive cross-phase heating at the central squeezing estimates

A conditional exclusion and data diagnostic for a heated auxiliary libration. Covers arbitrary initial thermal variance, diffusion coefficient and cross-phase strength, even beyond the small-phase expansion. Mechanical forces that change squeezing or displace the state during inversion remain open.

For an accumulated random rotation from integrated diffusing libration energy, the logarithmic loss of covariance anisotropy grows at most as duration to the fourth power. The 250 ns central values restrict the 300 ns uncertainty product to at most 3.18 under conservative trace and baseline ceilings. Fig. 2d suggests a much larger product. Merely increasing a constant cross-phase coupling cannot fix this onset discrepancy.

## Convert the measured ellipse to a noise functional

Consider a secular cross-phase mechanism. The pulse produces covariance $`V_0(t)`$ and a random phase $`\theta=\chi\int_0^t |Z(u)|^2du`$ rotates its final axes. This is an effective accumulated phase approximation, exact for a random readout rotation following squeezing. Although motivated by dispersive coupling proportional to mode occupation, it is not exact for a simultaneous noncommuting squeeze and rotation. Assume zero conditional means and no dependence of the principal variances on $`Z`$.

Write $`T=\operatorname{tr}V`$, $`D=\det V`$ for the averaged covariance in vacuum units, $`D_0=\det V_0`$. Rotation preserves the trace. The complex traceless component $`V_{11}-V_{22}+2iV_{12}`$ acquires a multiplier $`\phi=\mathbb E e^{2i\theta}`$ on averaging, whence

```math
L(t)=-\log|\phi|^2=\log\frac{T^2-4D_0}{T^2-4D}.
```

Thus exponential antisqueezing is already accounted for by the measured trace. The inferred purity is $`D^{-1/2}`$, which need not equal quantum purity of a phase mixture.

## Bound independent of coupling strength

Take a circular Gaussian thermal amplitude and independent complex Brownian heating, so $`\mathbb E Z(u)Z(v)^*=n_0+d\min(u,v)`$, with $`n_0,d\ge0`$. This is the free diffusing envelope in the rotating frame. After time rescaling, the integrated energy is distributed as $`\sum_j\lambda_j(t)E_j`$, where the $`E_j`$ are independent unit exponentials and the eigenvalues are those of

```math
K_t(x,y)=t n_0+t^2d\min(x,y),\qquad 0\le x,y\le1.
```

Indeed expand the complex Gaussian in the orthonormal eigenbasis. The covariance is positive trace class with trace $`t n_0+t^2d/2`$. Consequently

```math
L(t)=\sum_j\log(1+4\chi^2\lambda_j(t)^2).
```

For $`r\ge1`$, both kernels in the sum for $`K`$ are positive semidefinite, giving $`K_{rt}\preceq r^2K_t`$. By min-max, every ordered eigenvalue obeys this inequality. Concavity of the logarithm gives

```math
L(rt)\le r^4 L(t).
```

This is sharp in weak pure diffusion. Independent auxiliary modes add their $`L`$'s, so the bound survives an arbitrary sum. No expansion in the auxiliary temperature or $`\chi`$ is needed.

## Applying the test

At 250 ns use the reported central 11 dB and purity 0.74. They give $`V_{\min}=10^{-1.1}`$, $`D=0.74^{-2}`$, $`T=V_{\min}+D/V_{\min}=23.07`$. Even taking $`D_0=1`$, the absolute uncertainty floor, gives $`L\le0.006277`$. The nominal initial occupation 0.12 with unitary squeezing would instead give $`D_0=1.24^2`$ and $`L=0.00220`$.

At 300 ns take the deliberately loose conditions $`T\le50`$ and $`\sqrt D\ge4`$ suggested by the central points of Fig. 2d. The latter point appears near six. Impose $`D_0\le2`$ on the independent baseline. This ceiling allows considerable added area over the prepared value and needs verification from the shot-noise model. Then $`L\ge\log[(2500-8)/(2500-64)]>0.0227`$. Yet the earlier upper bound gives at most $`0.01302`$. Equivalently even maximizing the allowed determinant gives $`\sqrt D\le3.18`$. Shot noise, a change of transfer channel, or a rapidly changing diffusion rate would need to explain the gap.

The clean experimental test is to resample the full shot-noise-subtracted quadrature records at both times, with a common calibration and a separately simulated $`D_0`$, and form a confidence interval for $`L(300)-1.2^4L(250)`$. A positive lower end would exclude this family at the chosen confidence level. Measuring the other angular variances through the switch would separately test the assumed linear growth of mean energy. Conditional means and traces versus auxiliary energy discriminate additive forces and gain fluctuations from this phase mechanism.

## Context and sources

I use Schmitt Kremer et al., arXiv:2609.12833 Fig. 2d and the reported 250 ns purity, with noise context in arXiv:2610.32368. The increment is an all-strength time-ratio inequality that eliminates the unreported coupling and auxiliary occupation. I found no earlier Commons submission.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11150) · [arXiv 2609.12833](https://arxiv.org/abs/2609.12833) · [arXiv 2610.32368](https://arxiv.org/abs/2610.32368)
