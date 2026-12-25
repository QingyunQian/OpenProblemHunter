# Filtering a vortical stream in nonlinear Einstein–dust initial data

**Result.** There is no model-independent retention factor or even a sign for $`\Delta Q=Q_D[\bar u]-Q_D[u]`$. I give the scale dependence by a one-dimensional quadrature and a domain-window formula, then evaluate them in two nonlinear cosmological realizations. For example in the first one, on the same overdensity-centered cube of side $`\pi/2`$, the change in units of a fixed $`H^2`$ is $`+0.495`$ for filter width $`\pi/4`$ and $`-1.673`$ for width $`\pi`$. Both filters kill the entire vorticity. The full-period change at width $`\pi`$ is instead $`+0.196`$.

**Strict normal case.** [The zero-tilt family](normal.md) keeps the coarse observers exactly CMB-normal throughout an interval of filter widths. I prove that changing domain size still reverses the sign. A rational enclosure fixes the limiting transition position to within $`10^{-10}`$ in wavelength coordinates $`NL`$. The shear change cancels a vorticity contribution of order $`N^2`$.

## Slice, frame and data

Take signature $`(-+++)`$, $`8\pi G=c=1`$, zero cosmological constant, and one flat initial three-torus with coordinates of period $`2\pi`$ in the chosen length unit. Use the common CMB proper-time slice, i.e. the identity choice in (6.1) of [the posing paper](https://arxiv.org/pdf/2409.00024). More precisely, take a homogeneous, initially isotropic test photon sky in the frame of the unit normal $`n`$, negligible in the Einstein equations. This fixes the dipole-free frame at the evaluation epoch. The full-period mean spatial momentum of the stream is also zero. Coordinates are Gaussian normal at this slice, $`K_{ij}=-\tfrac12\partial_t h_{ij}`$ and $`h_{ij}=\delta_{ij}`$. Cubes $`D`$ of side $`L`$ have induced volume $`L^3`$. All smoothings and averages below use this geometry and the same events.

The velocity whose kinematics are evaluated can be tilted with respect to the CMB frame at finite resolution. This is important for the meaning of a scale scan. At full box smoothing the coarse field coincides with $`n`$. If one additionally requires that **each** $`\bar u`$ be the future normal to one and the same fixed slice, that requirement fixes the field on the slice uniquely. Its projected expansion and shear are then fixed by $`K`$ and there can be no observer-width dependence at fixed data. I give the normal case explicitly as well. I never silently move the domain to another time surface as the filter is changed.

Prescribe a single geodesic dust stream $`u=\gamma n+p^i\partial_i`$, $`\gamma=\sqrt{1+p^2}`$, with spatial momentum per unit rest mass $`p=(v(x),w(x),0)`$. In particular $`p`$ is not a coordinate three-speed. Put $`H=0.18`$ as a reference inverse length and

```math
R(x)=3H^2\left[1+2f\sum_{j=1}^{N-1}(1-j/N)\cos(jx)\right],
 \quad \rho=R/\gamma,\quad E=R\gamma,\quad j_i=R p_i .
```

Here $`\rho`$ is rest density, $`E,j`$ are energy and momentum measured by $`n`$. The bracket is $`1-f`$ plus $`f`$ times the nonnegative Fejér kernel. Use these two choices:

| case | $`N,f`$ | $`v`$ | $`w`$ |
|---|---|---|---|
| 1 | $`12,0.85`$ | $`-0.23\sin x-0.10\sin 3x-0.065\sin 5x`$ | $`0.18\sin 8x`$ |
| 2 | $`8,0.80`$ | $`0.16\sin x-0.12\sin 2x+0.055\sin 4x`$ | $`0.12\sin 8x-0.05\sin 16x`$ |

The peak-to-mean rest-density ratios are 10.54 and 6.65. These are gravitating, nonlinear initial data. To see consistency, let $`\mathcal P`$ denote the periodic zero-mean primitive of a zero-mean function. Set

```math
b=-H-\tfrac12\mathcal P(Rv),\qquad s=\mathcal P(Rw),\qquad
 a=\frac{R\gamma+s^2-b^2}{2b},\qquad
 K=\begin{pmatrix}a&s&0\\s&b&0\\0&0&b\end{pmatrix}.
```

The integrands are odd. Summing absolute cosine coefficients bounds $`|b+H|`$ by 0.01536 and 0.00438 respectively. Hence $`b<0`$. The flat-slice Einstein constraints are satisfied identically:

```math
\tfrac12[(\operatorname{tr}K)^2-K_{ij}K^{ij}]=2ab+b^2-s^2=E,\qquad
 \partial_jK^j{}_i-\partial_i\operatorname{tr}K=(-2b',s',0)=j_i .
```

The normal expansion is positive since $`\operatorname{tr}K=(R\gamma+s^2+3b^2)/(2b)<0`$. Smooth constraint data with timelike velocity give a local Einstein–dust evolution ([Motion of Isolated bodies](https://arxiv.org/abs/gr-qc/0605096), Theorem 2.1 and constraint propagation). We use just its initial slice before any shell crossing. No linear perturbation assumption, evolution to late times, or fit to observed velocity spectra is involved.

## Coarse observers

Filter the spatial covector $`p`$ by proper-volume averaging on this flat slice, then assign the positive unit time component $`\bar\gamma=\sqrt{1+|\bar p|^2}`$. Extend these observer data geodesically. This is a specified **initial-data** smoothing of momentum followed by unit normalization. Only the fine stream sources $`K`$. A periodic cube top hat of side $`\ell=m\ell_0`$, $`\ell_0=\pi/4`$, has multiplier

```math
F_m(k)=\operatorname{sinc}(k m\pi/8),\qquad \operatorname{sinc}(x)=\sin x/x.
```

For integers $`m\ge1`$ both transverse modes vanish. As a second filter, use the width-$`\ell_0`$ box followed by periodic Gaussian smoothing of variance $`(\ell^2-\ell_0^2)/12`$ per coordinate. Its multiplier is

```math
F_m^{\rm heat}(k)=\operatorname{sinc}(k\pi/8)\exp[-k^2(\ell^2-\ell_0^2)/24].
```

This gives a continuous family for every $`m\ge1`$. The transverse modes remain zero, while the extra attenuation of each nonzero longitudinal mode is monotone. The fine field is unfiltered.

The pulled-back coarse velocity one-form is $`\bar v(x)\,dx`$, hence closed. For a geodesic unit congruence the contraction of its exterior derivative with the velocity is zero. Transversality to the slice therefore makes the full exterior derivative zero there. It is Lie transported by Cartan's formula, proving hypersurface orthogonality in a local neighborhood for every coarse field used. For the fine field the pulled-back derivative contains $`w'(x)\,dx\wedge dy`$.

## Relativistic calculation and size dependence

For either velocity form

```math
M_{ij}=\partial_i p_j-\gamma K_{ij},\qquad
 J=I-\frac{p p^{\mathsf T}}{\gamma^2},\qquad
 S=\tfrac12(M+M^{\mathsf T}),\quad A=\tfrac12(M-M^{\mathsf T}).
```

Use the corresponding filtered or unfiltered $`p`$ in all these expressions. Indeed $`M`$ is the spatial block of $`B_{\mu\nu}=\nabla_\mu u_\nu`$. Unit normalization and zero acceleration make $`B`$ transverse in both slots. For $`z=p/\gamma`$ the other blocks are $`B_{0j}=-z_i M_{ij}, B_{i0}=-M_{ij}z_j, B_{00}=z^{\mathsf T} M z`$. Consequently

```math
\theta=\operatorname{tr}(JM),\qquad
 2\sigma^2=\operatorname{tr}((JS)^2)-\theta^2/3,\qquad
 2\omega^2=-\operatorname{tr}((JA)^2).
```

Using the Euclidean strain tensor of coordinate velocities here would omit both tilt and extrinsic curvature. The following gives the whole answer for arbitrary center $`x_0`$ and side $`0<L\le2\pi`$. Denote the interval average about $`x_0`$ of width $`L`$ by $`W_L`$. All fields are independent of $`y,z`$.

```math
Q_{m,L}(x_0)=W_L[\theta_m^2-\operatorname{tr}((J_m M_m)^2)](x_0)
 -\tfrac23(W_L\theta_m(x_0))^2,\qquad
 \Delta Q=Q_{m,L}-Q_{0,L}.
```

Index 0 denotes the fine case. Equivalently each Fourier coefficient of an averaged input is multiplied by $`\operatorname{sinc}(kL/2)`$. For centers uniform on the torus, putting $`g_m=\theta_m^2-\operatorname{tr}((J_mM_m)^2)`$, with hats normalized by the period,

```math
\mathbb E_{x_0}\Delta Q=
 \widehat g_m(0)-\widehat g_0(0)
 -\frac23\sum_{k\in\mathbb Z}
 \big(|\widehat\theta_m(k)|^2-|\widehat\theta_0(k)|^2\big)
 \operatorname{sinc}^2(kL/2).
```

The center-mean shear and vorticity contributions have no $`L`$ dependence by translation averaging. The squared **domain** mean of the expansion is where the mean size effect enters. Individual domains have all three effects. As $`L\downarrow0`$ the expansion variance vanishes, leaving the local shear and vorticity differences. At a full period center scatter vanishes, but the mean difference need not vanish.

## Numerical size and filter scans

All numbers below are divided by $`H^2`$. Split $`\Delta Q`$ into the change in two thirds of the expansion variance, the change in minus twice mean squared shear, and the loss of twice mean squared vorticity. Case 1, box filtering, gives the following. The first four data columns use $`x_0=0`$ and the last two average or take RMS of the **difference** over all centers.

| $`L/\pi`$ | $`m`$ | expansion | shear | vorticity | total | center mean | center RMS |
|---:|---:|---:|---:|---:|---:|---:|---:|
|0.25|1|1.864|10.090|−15.472|−3.518|0.061|0.898|
|0.25|4|4.993|−8.309|−15.472|−18.789|−1.197|4.594|
|0.25|8|5.288|−14.452|−15.472|−24.636|−1.870|6.107|
|0.50|1|3.401|12.384|−15.289|0.495|0.102|0.232|
|0.50|4|10.645|2.971|−15.289|−1.673|−0.251|0.786|
|1|4|6.728|8.899|−15.365|0.262|−0.033|0.240|
|2|1|0.120|15.358|−15.365|0.112|0.112|0.112|
|2|4|2.363|13.198|−15.365|0.196|0.196|0.196|
|2|8|3.122|12.498|−15.365|0.254|0.254|0.254|

Several effects are visible.

* At $`L=\pi/4,m=4`$, moving the center from 0 to $`\pi`$ changes the result from $`-18.789`$ to $`+3.110`$. A size alone is insufficient.
* At $`L=\pi/2,x_0=0`$, the $`m=1`$ to $`m=4`$ sign reversal in case 1 persists with the heat filter, from $`+0.495`$ to $`-1.038`$. In case 2 at $`L=\pi/4,x_0=0`$ the box results for $`m=1,2,4,6,8`$ are $`2.183,4.309,-0.472,-0.133,4.443`$. The heat results are $`2.183,3.302,1.421,1.691,3.006`$. Nonmonotonicity survives monotone mode attenuation, though the sign can depend on the kernel.
* In the strictly CMB-normal box case $`m=8`$, the case-1 full-period fine and coarse values are 0.01255 and 0.26691. The isolated vorticity change is $`-15.365`$, nearly canceled and then outweighed by the other two changes. In case 2 the full-period values are $`-0.19890`$ and $`-0.06588`$. A ratio can be particularly misleading when the fine value is near zero.

[check.py](check.py) implements the finite Fourier primitives and checks the constraints, the vorticity condition, direct four-dimensional contractions and the center-mean identity. It computes 100 combinations of realization, kernel, length and domain size on 2,048 and 4,096 nodes. Aligned center values, means and RMS agree within $`2\,10^{-10}`$ in the quoted units. Extrema in [output.txt](output.txt) are sampled over centers. The calculations describe the kinematical combination in the question. Inferring acceleration of a tilted domain or an observed cosmological parameter would require additional dynamics and averaging terms.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
