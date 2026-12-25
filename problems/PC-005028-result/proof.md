# A phase-sensitive bound on pulsed second-harmonic energy with a sharp thin-layer limit

Partial result for normal-incidence scalar stacks and lossy scalar two-dimensional patterns. The general three-dimensional vector bound is conditional on a uniform field estimate.

Explicit constants hold for lossy one-dimensional stacks at normal incidence and lossy scalar two-dimensional patterns. For lossless stacks the original geometric-series bound requires $`k|\chi|L/2<1`$ at each frequency. A new, weaker exponential bound below covers all passive scalar stacks at normal incidence. The unrestricted three-dimensional vector problem remains open. For a unit-energy pump spectrum $`s`$ of support width $`B`$ and collection width $`W`$, the bandwidth factor in the upper bound is $`\int_{\rm window}(|s|*|s|)^2\le\min(B,W)`$. A second bound preserves spectral phase cancellation in the direct term. For a subwavelength stack of available thickness $`L`$ in forward transmission the leading $`L^2`$ coefficient is sharp and depends on the complex self-convolution, including its zeros.

## Coherent channel formula

Use the unitary temporal Fourier convention, positive-frequency amplitudes plus conjugates for physical fields, and no depletion. First use power-normalized input and output amplitudes. An input of energy $`U`$ has spectrum $`\sqrt U\,s(u)`$ with $`\int |s|^2du=1`$. At sum frequency $`w`$ let $`v=w-u`$. In a reciprocal structure the output amplitude divided by $`U`$ is

```math
\frac{1}{\sqrt{2\pi}}\int s(u)s(v)K_m(w;u,v)\,du,\qquad
K_m=c_w\int_\Omega m(x)D_w(x)\cdot d_{wuv}(x)[F_u(x),F_v(x)]\,dx .
```

Here $`m`$ is one binary material pattern shared by every frequency, $`F`$ is the linear field for a unit incoming wave, $`D`$ the reciprocal field launched through the detector port, and $`c_w`$ the source-to-port normalization. The effective tensor $`d`$ uses the positive-frequency product convention. This follows by Fourier transforming the quadratic polarization and applying Lorentz reciprocity at each output frequency, using the linear structure including its output-frequency scattering. The integral counts both orderings of unequal frequencies. A single ordered term at equal frequencies must not be doubled. Integrate the squared modulus over the detection window $`J`$ to obtain $`U_{\rm out}/U^2`$.

If the three fields obey uniform $`L^{p_i}`$ bounds on the material, $`\sum 1/p_i=1`$, Hölder gives

```math
|K_m|\le M(w;u,v)=|c_w|\,\|d_{wuv}\|_\infty B_D(w) B_F(u) B_F(v).
```

Any permutation can be used and the minimum taken. This gives the weighted bound

```math
\frac{U_{\rm out}}{U^2}\le\frac{1}{2\pi}\int_J\left[\int |s(u)s(w-u)| M(w;u,w-u)\,du\right]^2dw.
```

In particular for $`M\le M_*`$ the right side is at most $`M_*^2\min(W,B)/(2\pi)`$, by Cauchy-Schwarz at each $`w`$ and Young's inequality $`\||s|*|s|\|_2\le\|s\|_1\|s\|_2\le\sqrt B`$. If there is no compact support, use $`\|s\|_1^2`$ for $`B`$ when finite. A flat spectral magnitude on an interval of width $`B`$ gives a triangle of peak one. For a centered window the integrated squared triangle is

```math
2[h-h^2/B+h^3/(3B^2)],\qquad h=\min(B,W/2).
```

Thus even collection of the whole generated band gives $`2B/3`$ in this factor. An incoherent sum of pair intensities has the wrong continuum normalization and misses the cross terms.

## Explicit Maxwell constants with no minimum layer width

Take a stack in $`0<z<L`$ in vacuum, uniform transversely with periodic normalization area $`A`$, at normal incidence, one scalar polarization. The background-subtracted linear susceptibility inside material is $`\chi_j`$, $`k_j=j/c`$, with $`j`$ denoting angular frequency. The nonlinear coefficient $`d_{wuv}`$ is the material value of $`P^{(+)}/\epsilon_0`$ per positive-frequency field product. Let $`Z=2\epsilon_0 c A`$, so the power of positive-frequency amplitude $`a`$ is $`Z|a|^2`$. For convenience in the formulas below take the reciprocal and pump fields of **unit electric** incident amplitude. Then $`|c_w|=k_w/(2\sqrt Z)`$. Indeed the outgoing Green function maps a polarization divided by $`\epsilon_0`$ to $`ik_w/2`$ times the reciprocal overlap up to port phase. Two incident amplitudes contribute $`1/Z`$ and conversion to the output port supplies $`\sqrt Z`$.

Write $`S=\{m=1\}`$. For a field $`F_j`$ incident from either side, $`F_j^0`$ the vacuum wave,

```math
F_j(z)-F_j^0(z)=\frac{i k_j}{2}\int_S e^{ik_j|z-z'|}\chi_j F_j(z')\,dz'.
```

Power absorbed is bounded by unit incident flux, so $`k_j\,\mathrm{Im}\chi_j\int_S |F_j|^2\le1`$. It is also bounded by extinction $`k_j\mathrm{Im}\int_S(F_j^0)^*\chi_j F_j`$ by nonnegative scattered power. Thus

```math
\|F_j\|_{2,S}\le B_j=\min\{1/\sqrt{k_j\mathrm{Im}\chi_j},\sqrt L|\chi_j|/\mathrm{Im}\chi_j\},
\quad \|F_j-F_j^0\|_\infty\le H_j=k_j|\chi_j|\sqrt L B_j/2 .
```

If $`q_j=k_j|\chi_j|L/2<1`$, one can also use $`H_j=q_j/(1-q_j)`$ by the integral equation, even without loss, and bound $`B_j`$ by $`\sqrt L(1+H_j)`$. There is also a loss-independent estimate for this **one-dimensional scalar** geometry, valid even when $`q_j\ge1`$. From the outgoing side, a unit incident solution has terminal data given by a transmitted vacuum wave of amplitude at most one, by passivity and identical leads. For left incidence, variation of constants for $`F''+k^2 F=-k^2\chi m F`$ gives
```math
 |F(z)|\le 1+k|\chi|\int_z^L m(s)|F(s)|\,ds .
```
The propagator uses $`\sin k(s-z)/k`$ in the source term. Backward Gronwall gives $`|F|\le\exp(k|\chi|L)`$. Reflect the coordinate for incidence from the right. Thus $`B_j=\sqrt L\exp(2q_j)`$ and $`H_j=q_j\exp(2q_j)`$ are always valid by direct substitution in the outgoing integral. This can be very loose at large thickness, but needs no smallness or layer-width hypothesis. It does not extend the scalar transfer argument to arbitrary lateral patterning. Take the better available estimates. Define $`D_j=1+H_j`$. An explicit coefficient is

```math
M=\frac{k_w |d_{wuv}|}{2\sqrt Z}
\min\{LD_uD_vD_w,B_uB_vD_w,B_wB_uD_v,B_wB_vD_u\}.
```

These are simultaneous necessary inequalities on the three linear fields in the same stack. They allow arbitrary interfaces and multiple scattering. They need not be tight at resonant thicknesses.

## A stronger bound for complex envelopes

Choose forward output referenced at $`L`$. The vacuum product is $`e^{i k_u z+i k_v z+i k_w(L-z)}=e^{ik_w L}`$. It is independent of the splitting of $`w`$. Subtract this direct term before bounding the remaining seven terms of the three-field product. The material length $`\ell=\int m`$ is shared across pairs. Define

```math
A_0(w)=\int d_{wuv}s(u)s(v)\,du,\qquad
A_1(w)=\int |d_{wuv}s(u)s(v)|[D_uD_vD_w-1]\,du .
```

The absolute amplitude, stripped of the temporal and port factors, is between $`\ell(|A_0|-A_1)_+`$ and $`\ell(|A_0|+A_1)`$. Consequently

```math
\frac{U_{\rm out}}{U^2}\le\frac{L^2}{8\pi Z}\int_J k_w^2 (|A_0(w)|+A_1(w))^2dw .
```

Use the smaller of this amplitude cap and the preceding one separately at each frequency. If $`d`$ and $`\chi`$ are bounded on fixed compact bands, then $`A_1=O(L)`$ uniformly by the small-kernel estimate. Taking a full slab for the lower bound proves the supremum is

```math
\frac{L^2}{8\pi Z}\int_J k_w^2 |A_0(w)|^2dw+O(L^3).
```

On a band where the complex convolution vanishes the upper estimate improves to $`O(L^4)`$. This feature is lost if the mask is allowed to depend on the input pair or absolute values are taken immediately. For nonconstant background fields the same argument keeps the complex pair integral pointwise in $`x`$ before integrating its magnitude over the design domain.

## More general patterns and a regularity issue

For two-dimensional scalar electric polarization with a compact design region in a homogeneous background, unit incident profiles bounded on $`\Omega`$ and a prescribed reciprocal channel, use the extinction estimate

```math
B_j=\|F_j^0\|_{2,\Omega}|\chi_j|/\mathrm{Im}\chi_j.
```

The outgoing Helmholtz volume kernel $`G_j=(i k_j^2/4)H_0^{(1)}(k_j|x-x'|)`$ has a square-integrable logarithmic singularity. Therefore the scattered supremum is bounded by

```math
H_j=|\chi_j|B_j\sup_{x\in\Omega}\|G_j(x,\cdot)\|_{2,\Omega}.
```

The final supremum can be bounded by a radial integral over the disk of radius $`\mathrm{diam}(\Omega)`$. Use $`\|F_j^0\|_\infty+H_j`$ for the third factor in the general inequality. This gives a continuum area-dependent bound for arbitrary binary patterns in that polarization. In a finite three-dimensional voxel Maxwell model with minimum cell volume $`v_*`$ one may instead use $`\|F\|_\infty\le B/\sqrt{v_*}`$ for piecewise constant fields under a passive discretization. It is a model-dependent bound. In a vector continuum, a uniform $`L^3`$ estimate on each field also suffices, for example from a convergent volume-equation Neumann series if the specified multiplication-and-Green operator has $`L^3`$ norm uniformly below one. Three $`L^2`$ estimates alone would allow concentration on shrinking sets and do not justify the triple product.

## Numerical check

The program integrates products of the forward and backward waves of a uniform slab analytically. In units with $`c=1`$ take $`\chi=0.70+0.23i`$ at the sampled frequencies, constant nonlinear factor, three pump lines $`0.9,1,1.1`$ of amplitudes $`1,1,-1/2`$. At output 2 the two cross terms cancel the diagonal direct term. The program sums all five output intensities on a common discrete frequency grid, dropping only normalization factors common to both sides of the ratio. For $`L=0.002`$ the true integrated signal is about 98 percent of the phase-aware cap. It also checks the integrated triangular bandwidth factor by quadrature.

## Context and sources

I use the undepleted-pump setting of Mohajan et al. (arXiv:2307.06414) and the linear passivity principle of Miller et al. (arXiv:1503.03781). The additional steps are the common-mask separation, reciprocal channel estimate and coherent bandwidth bound, tested against exact film integrals. No earlier Commons answer found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5028) · [arXiv 2307.06414](https://arxiv.org/abs/2307.06414) · [arXiv 1503.03781](https://arxiv.org/abs/1503.03781)
