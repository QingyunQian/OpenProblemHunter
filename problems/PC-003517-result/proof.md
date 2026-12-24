# A necessary horizontal band for signed inertial heat transport on faster steady branches

Necessary horizontal localization of the signed inertial contribution at each plate for a faster-than-one-third steady branch.

If $N=Nu\ge cR^{1/3+\epsilon}$ with $R=Ra$, a positive fixed fraction of the near-wall heat flux must come from the inertial Stokes response between horizontal frequencies $c^\prime N^2/\sqrt R$ and $CR^{1/4}\sqrt N$. The unsigned wall dissipation estimate is auxiliary.

## Layer and frequency restrictions

Use height one, thermal units, temperature $`0\le T\le1`$, velocity $`u`$ and upward component $`w`$. Horizontal brackets are normalized averages. The steady equations give

```math
N=\langle wT-\partial_zT\rangle,\quad
 \int_0^1\langle|\nabla T|^2\rangle=N,\quad
 \int_0^1 D(z)\,dz=R(N-1),\quad D=\langle|\nabla u|^2\rangle
```

by averaging and testing with temperature and velocity. Average the first identity in the bottom strip of width $`\delta=2/N`$. The convective part contributes at least $`N/2`$ by the maximum principle. The top estimate is identical with distance measured inward.

Use a smooth radial horizontal low pass equal to one through radius one and zero beyond two, scaled to $`k_-=\alpha N^2/\sqrt R`$ and $`k_+=B R^{1/4}\sqrt N`$. The low part of $`w`$ at the first scale has horizontal rms at height $`z`$ bounded by $`C k_- z^{3/2}\sqrt{RN}`$, integrating incompressibility and the no-slip condition. The high part above the second scale paired with $`T`$, averaged in the strip, costs at most $`C\sqrt R N/(\delta k_+^2)`$, by Parseval and the two dissipations. These are at most $`N/8`$ each for small $`\alpha`$ and large $`B`$. We have $`N\le C\sqrt R`$ directly from the same layer identity and $`|w|_{\rm rms}\le\sqrt{z RN}`$. Thus the cutoffs can be ordered with $`k_+\ge 4k_-`$. Denote the difference of the two low passes by $`P`$. We obtain

```math
\delta^{-1}\int_0^\delta\langle T P w\rangle\,dz\ge N/4 .
```


## Wall kernel

Let $`\mathcal W(F)`$ be the normal velocity of the no-slip Stokes solution forced by $`F`$. For a smooth annular piece at frequency $`k\ge 2`$, input height $`s`$, output height $`z`$, its kernel has horizontal convolution $`L^1`$ norm bounded by

```math
C k^{-1}\min(1,k^2 z^2)e^{-c k|s-z|}.
```

Here and below annular cutoffs have uniformly bounded derivatives after rescaling.

For detail, elimination of pressure gives the clamped operator $`(\partial_z^2-|\xi|^2)^2`$ with right side $`|\xi|^2 F_z+i\xi\cdot\partial_z F_h`$ in each Fourier mode. Move the source derivative to the Green function. Scale heights by $`k`$ and write $`a=|\xi|/k`$ in a compact positive interval. The whole-line inverse kernel is $`(1+a|x-y|)e^{-a|x-y|}/(4a^3)`$. Correct its value and first derivative at each end of $`[0,k]`$ by the two functions $`e^{-ax},xe^{-ax}`$ and their reflections. The four-by-four boundary matrix has invertible diagonal blocks with bounded inverses and exponentially small off-diagonal blocks for large $`k`$. On bounded $`k\ge2`$ it is uniformly invertible by positivity of the clamped operator and compactness. The inverse off-diagonal blocks are exponentially small for large $`k`$, also after any fixed number of $`a`$ derivatives, by the same block inversion. Boundary data decay exponentially in the input distance from the corresponding end. Consequently the corrected kernel, including one input derivative and up to two output derivatives, is bounded by $`C e^{-c|x-y|}`$, also after a fixed number of frequency derivatives on the scaled annulus. The mixed third derivative has bounded one-sided values at coincidence, which suffices for Taylor's estimate. Clamping gives the additional factor $`\min(1,x^2)`$ for zero output derivatives. Restoring units yields $`k^{-1}`$ after the two forcing derivatives. Integration by parts in scaled horizontal frequency four times gives the asserted integrable spatial kernel, and periodization does not increase its convolution norm.

## Summation without a nonlinear logarithm

By the steady equation

```math
w=\mathcal W(R T e_z)-\mathrm{Pr}^{-1}\mathcal W(u\cdot\nabla u).
```

Decompose $`P`$ into smooth dyadic annuli between constant multiples of $`k_-,k_+`$. These scales tend to infinity under the hypothesis. Each buoyancy piece costs at most $`C R\delta^2`$ in the flux by the kernel estimate and the temperature bound. Their sum is $`O(R\log R/N^2)=o(N)`$. Thus the inertial part, with the displayed minus sign, must supply at least $`N/5`$ for large $`R`$.

Let $`f(s)=\langle|u\cdot\nabla u|\rangle`$. Summing the kernel bounds **after** averaging over output height gives

```math
\sum_k {1\over\delta}\int_0^\delta
 k^{-1}\min(1,k^2z^2)e^{-ck|s-z|}\,dz
 \le C{\delta^2\over s}\, e^{-c' k_-(s-2\delta)_+}.
```

Indeed for $`s\le 2\delta`$ the dyadic sum of $`\min(k^{-1},k\delta^2)`$ is $`O(\delta)`$. For larger $`s`$ sum $`\delta^2 k e^{-cks/2}`$ geometrically. Thus it is enough to control $`\int f(s)/s`$. On every initial interval $`[0,h]`$ Cauchy–Schwarz and the one-sided Hardy inequality give

```math
\int_0^h f(s)/s\,ds\le
 \left(\int_0^h\langle|u|^2\rangle/s^2\,ds\right)^{1/2}
 \left(\int_0^h D\right)^{1/2}\le 2\int_0^h D.
```

The endpoint term at $`h`$ in integration by parts has favorable sign. Take $`h=2\delta+C_0\log R/k_-`$ with $`C_0`$ large. Beyond $`h`$ the exponential costs at most $`R^{-3}`$ times the global bound $`2RN`$. The inertial flux lower bound therefore implies $`\int_0^h D\ge c\,\mathrm{Pr}\,N^3`$. Since $`N\lesssim\sqrt R`$ the asserted width follows. The same estimates apply at the other plate. This requires no bound on the aspect ratio.

## Context and sources

The problem is motivated by [Wen, Goluskin and Doering](https://arxiv.org/abs/2008.08752). The use of frequency-localized Stokes estimates is related to [Choffrut, Nobili and Otto](https://arxiv.org/abs/1412.4812). Here the nonlinear term is isolated with its sign and localized at each wall using the steady clamped Green kernel.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3517) · [arXiv 2008.08752](https://arxiv.org/abs/2008.08752) · [arXiv 1412.4812](https://arxiv.org/abs/1412.4812)

## Baseline valid for every steady solution

For $N\ge2$ let $h=2/N$ and $E=\int_0^h D(z)\,dz$. Integrating the flux identity gives $\int_0^h\langle wT\rangle dz\ge Nh-1=1$. No slip and Cauchy–Schwarz give $\langle w^2\rangle(z)\le zE$, hence

$$1\le\int_0^h\sqrt{zE}\,dz=\tfrac23 h^{3/2}\sqrt E,\qquad E\ge9N^3/32.$$

Reflection gives the other plate. The restriction $N\ge2$ simply keeps the strip inside the cell. This elementary bound already uses a thinner strip in the large-flux regime (it also implies $N=O(\sqrt R)$ by total dissipation). At fixed Prandtl number the later strip estimate alone therefore provides no new localization. The substantive condition is the **sign and horizontal frequency band of the inertial contribution**, which does not follow from this unsigned integral.
