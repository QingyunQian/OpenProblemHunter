# Linewidth-dependent continuation of one threshold in a seven-cylinder array

[The review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9212#issuecomment-8107015357) finds the line pole at β = 0.01, 0.1 and 0.3, and the passive pole 1.537492 − 0.386848i at β = 0.5 and 1.0, holding the center and real threshold fixed. At least 13 index roots meet the narrow pole for β = 0.01 in that check. An endpoint diagnosis therefore needs the gain law and a tracked branch.

The gain law matters even at essentially identical real-axis threshold data. For flat index gain the continued mode reaches a broad passive pole, displaced in real frequency and easy to misidentify. For a narrow dispersive gain line it reaches the gain singularity with no passive pole there. These are numerical results for a reproducible realization in the regime of [Andreasen et al., Sec. 3.2.c](https://arxiv.org/pdf/1001.4671), where the passive match at index 1.05 was left unresolved. The coordinates and gain law here are specified independently. I do not reconstruct unreported coordinates from the old figures or infer the fate of every pole from one trajectory. [Ge et al.](https://arxiv.org/abs/1106.3051) studied pole motion and extra thresholds in one dimension with spatially varying gain. Here the spatial mask stays fixed in two dimensions.

## Outgoing problem

Use cylinder radius and background wave speed as units, $`e^{-i\omega t}`$ and the scalar axial electric field of parallel, nonmagnetic cylinders. All seven interiors have index $`r=1.05+b`$ and the exterior has index one. This fixes a bounded uniform pump on the rods. The centers are independent uniform proposals in $`[-6,6]^2`$ retained sequentially if farther than 3.5 from all previous centers. The generator, seed 3458 and coordinates are in [check.py](check.py) and [output.txt](output.txt). Write $`k=\omega`$. In each homogeneous region $`(\nabla^2+n^2 k^2)E=0`$. Continue from positive real $`k`$ into the fourth quadrant using outgoing $`H^{(1)}`$ with its usual negative-real-axis cut.

Use regular $`J_m`$ and outgoing $`H_m^{(1)}`$ about each center, with angular factor $`e^{im\theta}`$. Match field and normal derivative at unit radius. Eliminating the interior amplitude gives the scattered coefficient per unit regular incident coefficient, with $`a=|m|`$, $`H=H^{(1)}`$,


```math
T_m=\frac{J_{a+1}(k)J_a(rk)-rJ_{a+1}(rk)J_a(k)}
{rJ_{a+1}(rk)H_a(k)-H_{a+1}(k)J_a(rk)}.
```


Graf translation from center $`j`$ to $`i`$ gives, for $`i\ne j`$,


```math
B_{im,jn}=H_{n-m}(k|R_i-R_j|)e^{i(n-m)\arg(R_i-R_j)},\qquad B_{im,in}=0.
```


A source-free outgoing solution satisfies $`(I-TB)c=0`$. Truncate to $`|m|\le l`$ and use $`M=S^{-1}(I-TB)S`$ with diagonal $`S_m=1.1^a/a!`$ to balance high orders. Diagnostics below refer to these coordinates. The threshold is a real solution of $`\det M=0`$ for positive gain $`g`$, initialized near $`(k,g)=(1.66,0.29)`$. No requirement of lowest threshold is imposed.

## Continuation and endpoint test

Set $`f=g/g_t`$ where the subscript refers to the computed threshold for each law. Both laws are linear in $`g`$ at the index level. The spectral variable $`z`$ for the corrector depends on the law.

1. Flat gain $`b=-ig`$, $`z=k`$. This is a band model. At any finite regular point the zero-gain equation reduces by continuity to the passive equation. In particular losing a numerical match by searching only near the real axis does not establish loss of a passive endpoint.
2. Dispersive gain

```math
b=g\chi(k),\qquad \chi(k)=\frac{2\beta k_c}{k^2-k_c^2+2i\beta k},
\qquad k_c=1.66000949,\quad\beta=0.01.
```

The center was chosen near the first threshold, so $`\chi(k_c)=-i`$. In this case set $`z=b`$ and invert exactly,

```math
k(z,f)=\sqrt{k_c^2-\beta^2+2\beta k_c g_t f/z}-i\beta.
```

Use the branch with positive real part. This variable stays regular all the way to $`f=0`$ if $`z`$ stays away from zero as it does here. At positive $`f`$ the original gain law is checked again after inversion.

For $`F(z,f)=M(k,b)`$ take near-null unit left and right singular vectors $`u,v`$. Differentiating $`Fv=0`$ gives the predictor

```math
z'=-\frac{u^\dagger F_f v}{u^\dagger F_z v}.
```

The code uses centered steps of $`10^{-6}`$, predicts at the next $`f`$ and corrects both components of the determinant with a two-real-variable root solver. Its magnitude is evaluated from log determinant with clipping far from the relevant scale. The independent residual is $`\sigma_{\min}(F)`$. I check the next singular value, the projected derivative denominator, adjacent right-vector overlap in absolute value, and the sign of $`d\operatorname{Im}k/df`$. This distinguishes a smooth near encounter from a jump to another root and checks for further real-axis crossings.

## Results

The threshold pairs are approximately $`(1.6600094925,0.2900593004)`$ and $`(1.6600094901,0.2900593010)`$ respectively. The poles along the two tracks are

| $`f`$ | flat $`k`$ | dispersive $`k`$ |
|---:|---:|---:|
|1|1.66000949|1.66000949|
|.75|1.67427524 − .07971069i|1.66001252 − .00244326i|
|.5|1.67317669 − .17052930i|1.66000874 − .00492317i|
|.25|1.64600653 − .27986940i|1.65999781 − .00744146i|
|0|1.53749198 − .38684804i|1.65997937 − .01000000i|

For the flat law the last row solves the ordinary passive problem. For the dispersive law the endpoint in the inverse coordinate is $`z_0\simeq0.00243425-0.28112275i`$. It solves $`M(k_+,z_0)v=0`$ at $`k_+=\sqrt{k_c^2-\beta^2}-i\beta`$. The passive test instead gives $`\sigma_{\min}(M(k_+,0))\simeq0.894516`$. The sampled simple root in $`z`$ gives the local mechanism by the implicit function theorem,

```math
k(f)=k_+ + \frac{\beta k_c g_t}{z_0\sqrt{k_c^2-\beta^2}} f + O(f^2).
```

Indeed the radicand is analytic near $`(z_0,0)`$ and the $`z`$ derivative of $`k`$ vanishes there. Gain tends to zero while the index increment on the branch has a nonzero limit. The line singularity disappears from the zero-pump material law. Thus setting $`g=0`$ first and taking the pole limit are inequivalent here.

### A false passive assignment and numerical controls

Starting at $`1.66`$ and correcting from the previous root with 20 flat-gain steps and no predictor gives another *genuine* passive pole $`1.601702-0.353615i`$ with residual below $`10^{-13}`$. Continue both candidates upward independently with spacing 0.01. On this grid the complex separation falls from 0.07230 to 0.04021 at $`f=.19`$ then rises to 0.05427 at .30. The imaginary parts exchange order between .15 and .16 while the real parts stay split. This near approach shows why even a well converged passive solve can give the wrong assignment. Neither a degeneracy nor a second threshold is seen there.

For $`l=8`$, 80 downward steps, the following extrema include the endpoints.

| diagnostic | flat | dispersive |
|---|---:|---:|
|max residual|$`9.2\,10^{-14}`$|$`3.6\,10^{-13}`$|
|min next singular value|.09235|.33731|
|min derivative denominator magnitude|2.6959|4.2239|
|min adjacent overlap|.99986|.99999998|
|max predictor correction|.000267|$`5.0\,10^{-8}`$|
|min imaginary slope|.18619|.00970|

Residuals and corrections are rounded up and minima down. Every sampled subthreshold pole lies strictly below the axis. At nine checkpoints per law, a circle of radius .008 in $`z`$ gives determinant winding +1 from 24 samples with largest principal phase increment below .335 radians. At $`f=0`$ for the second law this checks the regularized $`z`$ equation. The run with 40 steps agrees on the endpoints. Increasing $`l`$ from 4 to 6 moves the flat passive endpoint by less than $`5\,10^{-7}`$ and from 6 through 10 by less than $`3\,10^{-10}`$. The dispersive passive-test singular value changes by under $`10^{-7}`$ from 6 through 10. Both thresholds are stable within $`10^{-8}`$ over that latter range. These are convergence and local isolation checks, without interval certification between samples. There is no evidence of a repeated crossing on either track. The distinct dispersive endpoint follows from resolving the singular gain limit, independently of real-frequency mode counting.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
