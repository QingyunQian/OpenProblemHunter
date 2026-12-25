# Selecting density or velocity at the end of a nonvacuum quantum Euler cascade

Component inflation relative to the full initial norm for both Madelung formulations. I distinguish an endpoint bound from a bound throughout the transfer.

Either component alone can exceed any prescribed factor at the final time while the other is bounded by twice the full initial norm. Both can also grow at the same endpoint. For near-plane-wave cascades of Giuliani and Scandone with fixed parameters, both become large together somewhere in a short interval ending at the growth time, so neither stays uniformly small along those transfers.

## Statement and normalization

Fix $`m>0`$, $`0<\varepsilon\le1`$, $`s>1`$ and $`d\ge2`$. Use

```math
i\partial_t u=-(\varepsilon/2)\Delta u+\varepsilon^{-1}|u|^2u,\qquad
 \rho=|u|^2,\quad v=\varepsilon\nabla\arg u,\quad \Lambda=\sqrt\rho\,v .
```

Differentiating the phase and modulus gives the two equations in the question. Work in two variables and extend constantly in any remaining coordinates. All solutions constructed below are smooth and arbitrarily close to a constant in modulus on the entire transfer interval. A global single-valued phase modulo a time-dependent constant exists there.

The two claims about a single large component hold simultaneously for the two norm conventions: density and square-root density can be selected together, or the two velocities together. The constants in the proof may depend on the fixed parameters.

## The linear splitting with a nonlinear error bound

After a spatially constant phase rotation write $`u=\sqrt m+w`$, $`\|w\|_{\ell^1_{\rm Fourier}}\le\delta`$ small. Then the leading perturbations in the four variables in order $`\rho,\sqrt\rho,v,\Lambda`$ are

```math
2\sqrt m\,\Re w,\quad \Re w,\quad
 \varepsilon m^{-1/2}\nabla\Im w,\quad \varepsilon\nabla\Im w .
```

Each error in its indicated Sobolev space is at most $`C\delta\|w\|_{H^s}`$. Indeed products obey the tame bound obtained by placing the Sobolev weight on one Fourier factor and summing the other in $`\ell^1`$. For the $`j`$th power the constant grows at most polynomially in $`j`$ by the triangle inequality on frequencies. Expand modulus and argument analytically around $`\sqrt m`$. For $`\Lambda`$ one can use $`\varepsilon\Im[(\bar u/|u|)\nabla u]`$. In the product of an undifferentiated and a differentiated factor, the derivative and $`s-1`$ weights together cost at most the largest input frequency weight to power $`s`$, up to a polynomial in the number of factors. This avoids a separate smallness hypothesis on the derivative. Constants in $`\rho,\sqrt\rho`$ have bounded norms. On nonzero frequencies $`\|\nabla f\|_{H^{s-1}}`$ and $`\|f\|_{H^s}`$ are comparable.

## A paired finite resonant cascade

We recall precisely the finite input from [CKSTT, Section 2](https://arxiv.org/pdf/0808.1742). Their rectangle-closed generational set in $`\mathbb Z^2`$ supports an orbit of the cubic resonant system constant on each generation after removal of the common mass phase. For any desired ratio one can choose the set so that

```math
W_{N-2}/W_3\ \text{is arbitrarily large},\qquad W_j^2=\sum_{a\in\Lambda_j}|a|^{2s}.
```

Proposition 2.1 gives this between first and last. Each intervening family preserves the sum of the two squared lengths by resonance, so adjacent squared weights differ by factors at most $`2^{s-1}`$ in either direction. Losing four steps does not affect unboundedness. Proposition 2.2 gives, **after fixing this finite set**, a solution concentrated as closely as desired on generation three initially and on generation $`N-2`$ at a finite terminal time. Each dominant coefficient is of order one and the others can be chosen arbitrarily small. In the sign convention of the opposite Schrödinger equation use complex conjugation. These are the only non-elementary cascade inputs.

Translate the set by a sufficiently small rational vector $`a`$ and include the negative of the translated set and the origin. Choose $`a`$ so the three sets are disjoint and no nontrivial right-angle triple uses multiple sets. Indeed a triple $`x,y,z`$ with vertex $`y`$ gives $`(x-y)\cdot(z-y)=0`$. Each point has translation coefficient $`1,-1`$ or $`0`$. If both differences have nonzero translation coefficients, the quadratic coefficient is nonzero. If exactly one does, the remaining fixed nonzero difference gives a nonzero linear coefficient. The exceptions form finitely many proper algebraic loci. Triples with coinciding adjacent points are the trivial mass terms. Clear denominators by a common dilation. Rectangle closure and the large homogeneous weight ratio persist.

In interaction coordinates the cubic resonant sum at output $`j`$ has indices $`a-b+c=j`$ with $`(a-b)\cdot(c-b)=0`$. Its trivial part is $`(2\mathcal M-|z_j|^2)z_j`$ where $`\mathcal M=\sum|z_j|^2`$ is constant. Removing $`2\mathcal M`$ by a common phase leaves the two copies dynamically independent with a separately rotating origin of modulus $`\sqrt m`$. Take **identical**, not conjugate, coefficients on reflected modes. They solve the same equation and can be simultaneously phase-rotated relative to the origin. Multiply both copies by $`\alpha>0`$ and dilate their time by the factor $`\varepsilon/\alpha^2`$ relative to the unit-coupling model. Their total Wiener norm is at most $`C_{\rm set}\alpha`$ by conservation of mass. At the final time choose their common phase relative to the zero mode to be $`0,\pi/2`$ or $`\pi/4`$ on the dominant generation. Equal coefficients on opposite frequencies produce cosines with just this common phase.

## Realization in the full equation

Keep the finite set, accuracy of the toy orbit and $`\alpha`$ fixed for now. Place all labels on the sublattice $`D\mathbb Z^2`$ for a large integer $`D`$, using the undilated index $`j`$ as coordinate. Strip the free phase $`\exp(-i\varepsilon D^2 |j|^2 t/2)`$. The exact interaction equation contains the resonant sum just described plus terms oscillating with nonzero integer multiples of $`\varepsilon D^2`$. On every fixed transfer interval $`[0,T]`$ the exact amplitudes initialized by the resonant ones differ by $`O_T(D^{-2})`$ in $`\ell^1(\langle j\rangle^s)`$.

Here are details ensuring that large physical derivatives cause no difficulty. The weighted sequence space is a convolution algebra, so the interaction vector field is uniformly locally Lipschitz there, including all oscillations of modulus one. Evaluated on the resonant trajectory the omitted terms have finite support and continuously differentiable amplitudes independent of $`D`$. Integration by parts bounds their time primitive by $`C_T D^{-2}`$. The integral equation, a bootstrap within distance one of the bounded trajectory and Gronwall's inequality give the assertion up to $`T`$. Higher weighted norms propagate by the tame product bound. All estimates here use the index before dilation. Passing to physical $`H^s`$ costs at most $`C D^s`$.

Take the last multiple $`T_D`$ of $`4\pi/(\varepsilon D^2)`$ at or before $`T`$. Then every free phase is one and the finite resonant solution differs from its terminal value by $`O_T(D^{-2})`$. After the phase rotation at the origin the nonconstant term is exactly the chosen dominant cosine sum up to the small off-generation and approximation errors. The zero-mode error is included in the same estimates.

## Order of choices

First choose a weight ratio $`R=W_{N-2}/W_3`$ large compared with the prescribed amplification $`K`$, allowing fixed norm constants. Next choose the toy accuracy so the off-generation contributions at both endpoints have homogeneous norm at most $`\eta W_3`$ before multiplying by $`\alpha`$, for arbitrarily small $`\eta`$. This is possible because the set is finite. Choose $`\alpha`$ small enough that the nonlinear splitting error relative to the dominant initial scale is at most $`C C_{\rm set}\alpha(R+1)<\eta`$. Finally take $`D`$ so large that all approximation errors after division by $`\alpha D^s W_3`$ are below $`\eta`$ and this scale tends far above the fixed background. The full initial norms are between positive constant multiples of that scale by the real/imaginary splitting. The chosen components at $`T_D`$ are bounded below by a constant times $`R`$ times that scale. For phase zero or $`\pi/2`$ the unselected components are at most a fixed background plus $`C\eta`$ times the initial scale, hence below twice the initial norm for sufficiently small $`\eta`$. Phase $`\pi/4`$ makes both large. No limit exchanges with a growing resonant transfer time are used.

## What happens during the transfer

Here is a separate statement for [Giuliani and Scandone, Theorem 1.3](https://arxiv.org/pdf/2410.21080). Fix the parameters including the plane-wave wavevector. A Galilean transformation removes that wavevector, translating space and changing velocity by a fixed constant. This affects the two full norms by at most fixed multiplicative constants plus a constant (for $`\Lambda`$ use the additional fixed multiple of $`\sqrt\rho`$). With a fixed carrier the relative $`H^s`$ amplification remains unbounded. Their Wiener distance to the orbit tends to zero uniformly. Suppose $`M=\|u(T)\|_{H^s}\gg\|u(0)\|_{H^s}`$ with this property.

On an interval of sufficiently small **fixed** length $`b`$ ending at $`T`$, the free evolution backwards from $`u(T)`$ has $`H^s`$ error at most $`C b M`$ by Duhamel and the same tame bound, since the Wiener norm stays bounded. The time $`T`$ exceeds $`b`$ for large growth by Gronwall. Rotate the terminal zero mode to positive real. Over this interval the zero coefficient changes by at most $`Cb`$ by its Fourier equation. Thus rotating by a fixed phase suffices for the splitting estimates with error $`O((b+\delta)M)`$, where $`\delta`$ is the uniform Wiener distance. For the free solution the difference of squared real and imaginary Sobolev norms on nonzero frequencies is

```math
\Re\sum_{j\ne0}\langle j\rangle^{2s}\widehat u_j(T)\widehat u_{-j}(T)
                 e^{i\varepsilon |j|^2\tau},\qquad 0\le\tau\le b .
```

Its time average is $`o(M^2)`$: truncate at a large fixed frequency, where the Wiener bound controls the low part, and above it use $`2/(b\varepsilon |j|^2)`$ and Cauchy–Schwarz. By continuity this average occurs at some instant. The sum of the squared norms there is $`M^2-O(1)`$. At that instant both components have size comparable to $`M`$ after taking $`b`$ small and the target amplification large. The fixed carrier adds only a lower-order term in $`\Lambda`$ because $`\|\sqrt\rho\|_{H^{s-1}}=o(M)`$ by interpolation. The same argument applies to the mirrored solutions with arbitrarily small Wiener distance. Consequently the endpoint alternatives do not imply uniform smallness during the evolution.

## Context and sources

Giuliani and Scandone establish growth of the combined norm. I use the finite resonant model and existence statements of Colliander, Keel, Staffilani, Takaoka and Tao (CKSTT), Propositions 2.1 and 2.2, with mirrored frequency sets and a zero-mode reservoir. A separate local argument applies directly to the near-plane-wave solutions of Theorem 1.3 of Giuliani and Scandone.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10080) · [arXiv 2410.21080](https://arxiv.org/abs/2410.21080) · [arXiv 0808.1742](https://arxiv.org/abs/0808.1742)
