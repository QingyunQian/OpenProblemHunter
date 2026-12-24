# Smooth conversion from a product input to one slab mode

This is an existence result for a finite channel set at a fixed frequency. The dielectric is real, positive, smooth and uniaxial, with no pattern of disconnected paths. Transmission means power in specified forward propagating modes of an internal cut. Reflection and radiation are allowed losses from that block. I will obtain an exact transmission block $`\tau U_8`$ for any sufficiently small fixed $`\tau>0`$, where $`U_8`$ is the unitary discrete Fourier matrix. In particular every unit-power superposition delivers at least $`\tau^2`$ across the cut.

## 1. An exact invariant Maxwell sector

Use vacuum wavenumber one, time dependence $`e^{-it}`$ and unit permeability. Write $`r=(x,y)`$, $`\Delta_\parallel=\partial_x^2+\partial_y^2`$. Use

```math
\varepsilon=\operatorname{diag}(1,1,1/a),\qquad
 a(r,z)=a_0(z)+b(r,z),\qquad a_0=1-w.
```

Here $`w(z)=\tfrac14\exp(1-1/(1-z^2))`$ for $`|z|<1`$, zero otherwise. Take $`b`$ real smooth, small and supported in one bounded open box with $`x<0`$, $`|z|<1/2`$. The slab continues through the connected internal cut $`x=0`$. We can keep $`0<a\le1`$.

For any scalar solution

```math
L_a u:=u_{zz}+u+a\Delta_\parallel u=0
```

put $`E=\nabla u_z+e_z u`$, $`H=-i\nabla u\times e_z`$. Then $`\nabla\times E=iH`$ and $`\nabla\times H=-i\varepsilon E`$. Indeed $`E_z=u_{zz}+u=-a\Delta_\parallel u`$ and the two in-plane components of $`E`$ are the corresponding derivatives of $`u_z`$. This works also for variable $`b`$. Thus the construction uses an exact polarization sector with no independent polarization labels. Elliptic regularity gives smooth fields throughout.

## 2. Exactly one guided profile

A mode $`u=e^{iK\cdot r}\phi(z)`$ of the planar slab has

```math
[-\partial_z^2-1+\beta^2 a_0(z)]\phi=0,\qquad |K|=\beta>1.
```

At $`\beta=1`$ the operator is $`-\partial_z^2-w`$. It has a negative eigenvalue, by testing a function equal to one on the support and tapering over very long intervals. It has at most one by Neumann bracketing at $`\pm1`$: the exterior half-lines are nonnegative and the second Neumann level on $`[-1,1]`$ is at least $`\pi^2/4-1/4>0`$. Nor is there a bounded zero resonance. Such a solution would impose Neumann endpoints on the middle interval, whose lowest eigenvalue is strictly negative by the constant test and whose second is positive.

The operator increases by at least $`3/4`$ times the increase of $`\beta^2`$. For $`\beta^2>4/3`$ it is strictly positive. The unique negative branch therefore crosses zero exactly once, below the essential spectrum there. Write $`\beta`$ for the crossing and normalize its positive decaying eigenfunction by $`\int a_0\phi^2=1`$. Simplicity follows also from the one-dimensional Wronskian. For every guided direction the vertical field component is **the same profile** $`\beta^2 a_0\phi`$ times the in-plane wave. The remaining components follow by Maxwell differentiation, with no additional independent data.

## 3. Input and cut spaces

Above the slab specify the incident, downward part by its $`E_z`$ angular amplitudes on a reference $`xy`$ plane. Use smooth product spectra $`f_i(p_x)g_j(p_y)`$ in small boxes about

```math
p_{ij}=(p_i,q_j),\quad p_i\in\{-0.15,-0.30,-0.45,-0.60\},
 \qquad q_j\in\{0.10,0.35\}.
```

All momenta are strictly inside the radiation disk and away from zero. For the scalar potential the incident amplitudes are divided by $`|p|^2`$ and propagated with vertical momentum $`-\sqrt{1-|p|^2}`$. Thus the physical input component is a $`4\times2`$ tensor product, including **every** combination. The boxes can be disjoint in frequency. In position these are extended overlapping functions, for example translates in frequency of the same smooth spectral bumps. Orthogonality for power follows by Fourier transformation in the transverse plane. The incoming normal power density per spectral component of $`u`$ is proportional to $`\sqrt{1-|p|^2}|p|^2|u_{\rm in}|^2`$. Normalize each channel to unit power, which does not change the product span.

At $`x=0`$ use forward guided angular packets near

```math
K_l=(\sqrt{\beta^2-\eta_l^2},\eta_l),\qquad
 \eta_l=-0.07+0.02l,\quad 0\le l<8.
```

Take smooth disjoint frequency bumps in $`\eta`$, each normalized in guided power. For a scalar mode the $`x`$ flux integrated over $`z`$ is proportional to $`K_x\beta^2\int a_0\phi^2`$, by the above $`E,H`$. It is positive, smooth and bounded away from zero on the selected bands. The cut's $`E_z`$ data span eight $`y`$ profiles times one $`z`$ profile. This is a redistribution to $`8\times1`$. The eight target channels are tested by the usual power projection. In fact all the right-moving guided output, including unmatched angles, uses this one $`z`$ profile. Linear independence of the eight projections implies linear independence of the full guided outputs.

## 4. Exact scattering near the uniform slab

Let $`u^0`$ be the solution for the incident beam with $`b=0`$. It has no guided output because its transverse frequencies are inside the radiation disk. Write $`G`$ for the outgoing solution operator of $`L_{a_0}`$ with a compactly supported right hand side. The exact equation is

```math
u=u^0-G(b\Delta_\parallel u).
```

Here $`\Delta_\parallel G`$ restricted from and to the fixed box is bounded on $`L^2`$. The following details justify the use of this local assertion even though the slab itself is infinite.

Fourier transformation in $`r`$ gives the one-dimensional outgoing Green kernel for $`\partial_z^2+1-|p|^2a_0`$. At high $`|p|`$ the opposite operator is bounded below by $`3|p|^2/4-1`$, so multiplication by $`|p|^2`$ after inversion is bounded by Plancherel. On a bounded frequency set away from the guided circle the kernel on bounded $`z,z'`$ is bounded. To see this, solve from the ends with outgoing exponentials (decaying for $`|p|>1`$) and divide their product in the appropriate order by their Wronskian. For $`|p|<1`$ conservation of the imaginary Wronskian flux excludes a nonzero purely outgoing homogeneous solution. At $`|p|=1`$ the no-resonance test above applies. For $`|p|>1`$ the only zero is the simple guided one. Near it the singular part is a smooth numerator over $`|p|^2-\beta^2-i0`$, up to sign, by the simple eigenvalue with nonzero derivative $`\int a_0\phi^2`$. With a smooth radial cutoff this distribution has bounded inverse Fourier kernel on bounded $`r-r'`$ and bounded $`z,z'`$. Indeed its principal value acts on a smooth radial numerator by subtracting the value at the pole, and the delta contribution is a finite circle integral. Multiplication by $`|p|^2`$ makes no difference there. A bounded kernel on the fixed pair of boxes is sufficient.

Consequently the equation for $`\Delta_\parallel u`$ on the box is invertible by a Neumann series when $`\|b\|_\infty`$ is sufficiently small. This gives an exact outgoing solution and analytic dependence on finite modulation coefficients.

For a source $`F=L_{a_0}u`$ multiply by $`\phi`$ and integrate in $`z`$. The guided amplitude $`U=\int a_0\phi u\,dz`$ satisfies

```math
(\Delta_\parallel+\beta^2)U=\int\phi F\,dz .
```

For the reference radiation field this projection vanishes by the separated equations and integration by parts. For a source at $`x<0`$, Fourier transformation in $`y`$ gives the forward coefficient at the cut as the Fourier integral of $`\phi F`$ at $`K=(\sqrt{\beta^2-\eta^2},\eta)`$ divided by $`2iK_x`$, up to fixed Fourier conventions. Thus the derivative of transmission at zero is obtained **exactly** by setting $`F=-b\Delta_\parallel u^0`$.

## 5. One distributed perturbation controls the whole block

First consider the plane-wave limits of the input and receiver packets. Apart from nonzero normalization constants, the 64 complex derivative functionals on real $`b`$ have kernels

```math
e^{i(p_{ij}-K_l)\cdot r}\,\phi(z)\,u^0_{ij}(z),
```

where $`u^0_{ij}(z)`$ is the vertical scattering solution of the incident mode. It does not vanish identically on any open subinterval by ODE uniqueness. The factor from $`-\Delta_\parallel`$ is nonzero.

The 64 in-plane difference frequencies are distinct even up to sign. All first coordinates are negative. The second coordinate $`q_j-\eta_l`$ determines $`(j,l)`$ because the two ranges are disjoint and each has distinct entries. Then the first determines $`i`$. Therefore the real and imaginary parts of these kernels are 128 independent real functions on **any** open box in the core. Indeed, include the negative frequencies, use independence of exponentials on an open rectangle (or restrict to a generic line), and then use nonvanishing of the vertical factors.

For an explicit common support choose one nonnegative smooth bump positive inside such a box, flat at its faces. Multiply each of the 128 real kernel functions by this same bump. The real derivative matrix for these trial modulations is a positive definite weighted Gram matrix, allowing for the known nonzero channel factors. There are no pixels, stripes reserved for individual modes, or separate cores.

Now replace the plane waves by the stated smooth narrow packets. After dividing out nonzero packet integrals, the kernel functions converge uniformly on the box to the plane-wave kernels by continuous dependence of the ODE and propagation factors. This holds also for unit-power packets by taking rescaled nonnegative spectral bumps and absorbing their normalizations. The same finite derivative matrix remains invertible for sufficiently narrow **fixed** packets. No zero-bandwidth limit is taken in the actual device.

The exact transmission map on the resulting 128 real coefficients has value zero at the origin and an invertible real derivative into $`\mathbb C^{8\times8}`$. By the inverse function theorem it realizes every sufficiently small matrix, in particular $`\tau U_8`$ with $`\tau>0`$ and $`(U_8)_{lj}=e^{2\pi ilj/8}/\sqrt8`$ using any numbering of the input pairs. The dielectric stays positive and smooth. Every input column couples to every selected output. This proof uses the derivative to prove local surjectivity of the **full** scattering problem. It never identifies the Born approximation with the exact output.

## 6. Connected readout and scope

The ideal cut is a single cross-section of the slab. One can read $`U`$ there from the tangential electric field since $`\int\phi E_z\,dz=\beta^2 U`$ by integration by parts. The receiver weights in $`y`$ are rapidly decaying since the angular windows avoid grazing, and $`\phi`$ decays exponentially. The fields on the cut are bounded or at most polynomially growing, as follows also from the outgoing kernel construction. Multiplying the readout weights by one smooth window on a sufficiently large **finite connected rectangle** changes all 64 entries arbitrarily little. For operator error below $`\tau/2`$ the smallest singular value stays above $`\tau/2`$. This is a finite collection aperture in the same slab, with no new reflecting walls imposed.

Power radiated away or outside the matched channels is not counted as useful transmission. The result asserts finite positive efficiency, without a uniform bound as mode number increases or a high-efficiency design claim. The common volume modulation and the electromagnetic fields are spatially smooth. Frequency separation of overlapping beams is not spatial segmentation.

The optional program performs vertical matching for the displayed slab and checks the signed-frequency Gram matrix and Fourier interpolation in an auxiliary smooth Gaussian window. The proof uses compactly supported modulation and the exact local inverse theorem, independent of this conditioning example.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
