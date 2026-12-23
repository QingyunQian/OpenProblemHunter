# A finite-wavevector contrast bound in the positive-temperature soft-core Bose gas

A microscopic modulation estimate on an explicit open region in the prescribed order of limits. It concerns the full equilibrium density correlations.

Let $`b=nR^3,\ g=mV_0R^2/\hbar^2,\ t=T/V_0`$. For $`b>10^6`$, $`1<g<2`$, $`0<t<1`$ there is a fixed annulus of nonzero dimensionless momenta with a positive lower bound on $`\sum_q\langle|N_q|^2\rangle/N^2`$, uniform as pinning is removed. Equivalently a fixed smooth band pass of the density has rms contrast bounded below relative to mean density, even as $`b`$ grows. I also bound the tensor response from above using any selected Bragg peak.

## Units and witness

Use $`R,V_0`$ as length and energy units, $`V`$ the dimensionless volume, $`b_L=N/V`$, $`u(x)=1/(1+|x|^6)`$. Write $`N_q=\sum_j\exp(iq\cdot x_j)`$ in these units. For $`s=|q|>0`$

```math
\widehat u(q)={2\pi^2\over3s}
 [e^{-s}-e^{-s/2}(\cos(\sqrt3s/2)-\sqrt3\sin(\sqrt3s/2))].
```

Indeed the radial sine integral has integrand $`r\sin(sr)/(1+r^6)`$ with prefactor $`4\pi/s`$. Closing the exponential integral above gives residues $`-z^2 e^{isz}/6`$ at the three upper roots. In particular $`\widehat u(0)=2\pi^2/3`$. At $`s_*=4\pi/\sqrt3`$, $`d=-\widehat u(s_*)>0.02`$. Pin with $`W=\sum_{i=1}^3\cos(s_*x_i)/3`$, so the physical period is $`2\pi R/s_*`$ along each axis. Write $`\xi=\eta/V_0`$, $`0<\xi<1`$.

Use the pure condensate with normalized orbital $`V^{-1/2}(1+\cos(s_*x_1)/2)^{1/2}`$. Its kinetic cost per particle is at most $`s_*^2/(16g)<4`$, by direct differentiation. Its interaction energy is

```math
{N(N-1)\over2V}(\widehat u(0)-d/8).
```

The pin costs at most $`N`$. Conversely the canonical kinetic-minus-entropy contribution of any state is at least $`-20 V`$. Indeed bound the free canonical partition function by the free excited-mode grand partition function at unit fugacity (the zero mode takes the remainder uniquely). Its log is at most

```math
\sum_{k\ge1}{1\over k}\sum_{q\ne0}e^{-k|q|^2/(2gt)}.
```

For a decreasing Gaussian the sum over nonzero lattice points in each coordinate octant is bounded by the corresponding orthant integral when all coordinates are nonzero. Treating the coordinate planes and axes separately gives a volume term $`V(gt/(2\pi))^{3/2}\sum k^{-5/2}`$ and $`O(V^{2/3}+V^{1/3})`$. This proves the loose bound for large boxes.

## Shell estimate

For the exact Gibbs state with potential energy $`U`$ this implies

```math
\langle U\rangle\le {N^2\over2V}(\widehat u(0)-d/8)+6N+20V.
```

On the other hand $`2VU=\sum_q\widehat u(q)|N_q|^2-VNu_L(0)`$ and $`u_L(0)\to1`$ by summability. Subtracting the zero mode and using $`b>10^6`$ gives, for large boxes,

```math
\sum_{\widehat u(q)<0}|\widehat u(q)|\langle|N_q|^2\rangle/N^2\ge 0.002 .
```


One cannot simply truncate using $`|N_q|\le N`$ because the number of terms grows with volume. For any unit cube centered at $`p`$ majorize its indicator by $`e\,e^{-|q-p|^2}`$. Expanding the particle pairs and taking absolute values in the periodized inverse transform bounds its structure sum by

```math
C V\sum_{i,j} u_L(x_i-x_j).
```

Indeed the absolute inverse Gaussian transform is bounded by a constant times $`u`$ uniformly in the shift. The last pair sum is $`2U+Nu_L(0)`$, hence each cube has expected normalized structure sum at most an absolute constant. The exponential multiplier envelope is summable over the unit cubes, so some absolute radius $`M`$ makes the contribution above $`M`$ at most $`0.001`$. By continuity the negative part vanishes on a fixed ball of radius $`r>0`$. Since $`|\widehat u|\le 2\pi^2/3`$, the annulus $`r\le |q|\le M`$ carries normalized weight at least $`0.001/(2\pi^2/3)`$. This gives the same bound on the expected spatial mean square of the density divided by $`b_L`$ after a smooth compact frequency filter equal to one there and zero near zero, by Parseval. All estimates pass to successive lower limits without assuming convergence.

## Independent constraint on the same twisted ensemble

In physical units write $`a_G=\langle N_G\rangle/N`$ for a nonzero reciprocal vector and $`\hat G=G/|G|`$. The curvature tensor at zero, multiplied by $`m^2/(\hbar^2 L)`$, satisfies

```math
\rho_{s,L}\preceq (m N/L^3)(I-|a_G|^2\hat G\hat G^t).
```

For a twist $`s e`$ use as Gibbs trial state the zero-twist state conjugated by a phase with one-particle gradient $`-s(e\cdot\hat G)|a_G|\hat G\cos(G\cdot x-\arg a_G)/L`$. This gradient integrates to a periodic sine. Entropy and potentials are unchanged. Time reversal cancels all linear terms, the cosine mean is $`|a_G|`$ and its second moment is at most one. The variational bound agrees at zero, giving the inequality by differentiation (finite torus, bounded potentials, the linear momentum perturbation is relatively form bounded with bound zero and the heat traces are analytic locally, also directly by Gaussian winding sums). This passes to the requested limits if they exist. It supplies no lower bound.

## Context and sources

The physical mechanism is a negative Fourier lobe as in the soft-core literature discussed in the proposal. I use a product vector for only one side of a free-energy comparison. The contrast conclusion is for the interacting canonical ensemble, with a tail bound to keep its wavevectors in a fixed window.

[Proposal #5025](https://github.com/OpenRSI-Foundation/physics-commons/issues/5025) · [Source 1](https://github.com/OpenRSI-Foundation/physics-commons/issues/5025)
