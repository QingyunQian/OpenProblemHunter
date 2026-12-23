# Quantitative stationary-law selection near first-shell forcing, uniformly in viscosity

An approximate uniqueness theorem for fixed fully supported noise with square symmetry and a small higher-mode tail. It yields exact Gaussian selection in a joint limit with arbitrary relative rates.

Normalize spatial measure to one, use orthonormal real modes, and take first-shell noise coefficients of common magnitude $`b>0`$. Assume equal magnitudes in each sine/cosine pair and under square symmetries. Write $`h=\sum_{|j|>1}(|j|^2-1)b_j^2\le1`$. For each polynomial of the four first-shell velocity coefficients the stationary expectation differs from that of four independent $`N(0,b^2/2)`$ variables by at most $`C_{P,b} h^{1/4}`$, simultaneously at every viscosity. Higher modes have mean squared $`H^2`$ norm $`O(h)`$. Thus every inviscid subsequential law satisfies these same estimates.

## Stationary estimates

Use vorticity $`\omega`$ and the normalized torus integral. Curl rotates the real sine/cosine coordinates with factor $`|j|`$. Write $`\omega=v+w`$ for the first shell and the rest. Velocity energy and vorticity enstrophy balances give

```math
2\mathbb E\|\omega\|_2^2=\sum b_j^2,\qquad
 2\mathbb E\|\nabla\omega\|_2^2=\sum |j|^2 b_j^2.
```

In particular $`\mathbb E\|w\|_{H^1}^2\le C h`$ by subtraction. This is the asserted velocity estimate. All fixed moments of $`\|\omega\|_2`$ are bounded uniformly. Indeed for $`X=\|\omega\|_2^2`$ the drift divided by viscosity is $`-2\|\nabla\omega\|_2^2+\sum|j|^2 b_j^2`$ and the quadratic variation rate divided by viscosity is at most $`C_b X`$. The drift of $`(1+X)^m`$ is bounded above in these units by $`C_{m,b}-c_m(1+X)^m`$, by Poincaré. This yields the stationary bounds by increasing concave truncations of the Lyapunov function, flat at infinity, and Fatou.

## Products of clipped Casimirs

Use finite linear combinations $`F`$ of products of spatial integrals $`\int f(\omega)`$ with smooth compactly supported $`f`$. The stationary identity after dividing by viscosity is

```math
\mathbb E\left[DF(\omega)\Delta\omega+\tfrac12\sum_j D^2F(\omega)[g_j,g_j]\right]=0,
 \qquad g_j=b_j\operatorname{curl} e_j .
```

Here $`DF\,\Delta\omega`$ uses integration by parts. Advection vanishes individually by incompressibility. To justify the identity one can apply finite-dimensional Itô to spatial Fourier truncations of the solution, then pass to the limit at fixed viscosity. For the Laplacian term use $`H^1`$ convergence, bounded continuous $`f''`$, and integrable $`\|\nabla\omega\|_2^2`$. For transport, $`u\cdot\nabla\omega`$ is integrable in expected spatial $`L^2`$ norm since $`\|u\|_\infty\le C\|\omega\|_{H^1}`$. Pair the projected transport with bounded derivatives converging in $`L^2`$. The chain rule follows by spatial approximation. Noise terms pass by the trace sum and bounded derivatives. The same velocity and vorticity quadratic Itô identities above use the usual two-dimensional energy equality and enstrophy equality for trace-class vorticity noise.

Let $`F_M`$ be a fixed polynomial in $`\int f_{2,M}`$ and $`\int f_{4,M}`$ applied to the vorticity, where $`f_{k,M}(s)=s^k\chi(s/M)`$ and $`\chi`$ is smooth compactly supported, one on $`[-1,1]`$, $`M\ge1`$. All bounds through three derivatives are polynomial in $`M`$. We claim for the four-dimensional generator $`\mathcal L=-v\cdot\nabla_v+(b^2/2)\Delta_v`$

```math
|\mathbb E\mathcal L(F_M|_{\rm shell})(v)|\le C(1+M)^C\sqrt h .
```

Indeed dropping higher noise costs $`O((1+M)^C h)`$ by the trace bound. Replacing $`\omega`$ by $`v`$ in the remaining second derivatives costs at most $`C(1+M)^C\mathbb E\|w\|_2`$ since the first-shell modes are bounded. The Laplacian terms are products of bounded integrals and one factor $`-\int f''(\omega)|\nabla\omega|^2`$. Replacing the gradient square first costs at most a polynomial in $`M`$ times $`\mathbb E(\|\nabla w\|_2^2+2\|\nabla w\|_2\|\nabla v\|_2)`$. After this, replacing function arguments costs at most a polynomial times $`\mathbb E(\|w\|_2\|v\|_2^2)`$ by finite dimensionality. These are all $`O_b(\sqrt h)`$ apart from the polynomial factors. On the first shell $`\Delta v=-v`$, giving the claim.

Removing the cutoff on the shell costs $`O_{P,b,k}(M^{-k})`$ for every fixed $`k`$, since the derivatives already agree for $`\|v\|_\infty<M`$ and the shell has all the uniform moments. Taking $`M=h^{-\alpha}`$ for sufficiently small fixed positive $`\alpha`$ and then $`k`$ sufficiently large gives error $`O(h^{1/4})`$ for the uncut polynomial.

## Why these tests determine the shell

Write the two real coefficient-pair squared radii as $`U,V`$. The shell function is a sum of cosines of amplitudes $`\sqrt{2U},\sqrt{2V}`$ in the two directions. Hence

```math
\int v^2=U+V,\qquad \int v^4=\tfrac32(U+V)^2+3UV.
```

By uniqueness at positive viscosity the stationary law is invariant under translations and square rotations. This gives independent phase rotations and interchange on squared radii. The Gaussian target has the same symmetries. Group averaging any polynomial therefore reduces it to a symmetric polynomial in $`U,V`$, generated by the two displayed integrals. For a homogeneous averaged polynomial $`P`$ of positive degree $`m`$, $`\mathcal L P=-mP+(b^2/2)\Delta_v P`$. The Laplacian is invariant and of lower degree. Subtract the exact Gaussian identity and induct on the degree. This gives the claimed error also for velocity, since curl on this shell is orthogonal.

Uniform moments pass the finite-dimensional estimates to all subsequential laws. In any joint limit $`h\to0`$ with $`b`$ fixed, the Gaussian is moment determinate, and the complementary velocity tends to zero in mean square in $`H^2`$. The full velocity laws therefore converge weakly in $`H^2`$ in this joint regime. No interchange of two pre-existing limits is needed.

## Context and sources

I use the stationary balances and Euler invariants in the setting surveyed by [Kuksin and Shirikyan](https://arxiv.org/abs/1712.09830). The additional point is that two spatial Casimirs and their products resolve the directional split of the lowest shell, yielding a closed approximate Gaussian recursion.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5676) · [arXiv 1712.09830](https://arxiv.org/abs/1712.09830)
