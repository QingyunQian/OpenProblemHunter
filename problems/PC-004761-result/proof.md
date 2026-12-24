# A Maxwell aperture with one retained singular function that needs every propagating lane

An exact mode-count criterion for prescribed isolated single-mode guides (non-mixing couplers with diagonal transfer), with a continuous-aperture family requiring arbitrarily many additional modes under that non-mixing restriction (partial result).

When couplers are restricted to isolated, non-mixing waveguides (diagonal transfer in the lane basis), for each $`m\ge2`$ the target $`D=\tfrac12 I+\tfrac12 P`$ has $`C=1`$ retained singular mode yet all $`m`$ propagating lanes ($`m-1`$ additional modes) are necessary and sufficient, with exact unit-power transmission on the retained function. A second rank-one example ($`D=P`$) shows that even a discarded singular-value tail is unnecessary for $`m-1`$ overhead among diagonal transfers. By contrast, when couplers are allowed to mix lanes laterally, $`T=P`$ already satisfies $`\|T-D\|=1/2<\epsilon`$ and carries $`u`$ at unit power, so a passive combiner and splitter around a single propagating guide reaches $`C=1`$ with zero overhead. General attainability and excess bounds for arbitrary Maxwell-realizable couplers with lateral mixing remain open.

## Physical prescription

At fixed free-space wavelength feed from the right toward the left along straight parallel perfectly conducting rectangular guides crossing a transverse cut. Use broad and narrow dimensions $`3\lambda/4,\lambda/3`$. Only TE10 propagates, since the transverse cutoff wavenumbers are $`\pi\sqrt{(j/a)^2+(k/b)^2}`$. A lane carries the continuous sine profile across the broad coordinate with its associated magnetic field, normalized to unit forward power. Use equal reference-plane phases at both ends. Each open lane is a uniform length giving unit transmission (choose an integer guided wavelength). A removed lane is filled across the cut by solid conductor and the corresponding ports are terminated reflectively. Conducting separation persists through the couplers. These are exact Maxwell boundary conditions. Each open channel uses one forward propagating mode at the cut.

Write $`e_i,f_i`$ for corresponding orthonormal input and output profiles on the disjoint rectangular apertures. Optional further orthogonal lead ports can be terminated on their own side. Extend all maps by zero there. This also embeds the example in a countably infinite power-port space by appended terminated leads. No evanescent field is counted as a power-normalized input.

## Exact criterion

For specified independent lane transmissions chosen from a finite physical catalog including removal, represent the target in these port bases by D. Set the required minimum transmitted power fraction $`\theta`$ on the retained input span with isometry V. For a choice of diagonal coefficients T the tests are

```math
\begin{pmatrix}\epsilon I&T-D\\(T-D)^*&\epsilon I\end{pmatrix}\succeq0,\qquad V^*T^*TV\succeq\theta I.
```

They are necessary and sufficient by the operator norm and the minimum Rayleigh quotient. For exact retained amplitudes add $`TV=DV`$. Enumerate subsets in order of cardinality and their catalog settings. The first passing cardinality K gives precisely $`K-C`$ additional modes, with impossibility if none pass. To see $`K\ge C`$, any lower rank has a kernel vector in the retained span. A quick lower bound counts the union of indices with column norm or row norm of D above tolerance, since omitting a lane zeros both. The tests are finite for the stated targets. The opposite direction uses its own port bases.

## Sharp excess with exact retained transmission

Identify matching ports and let $`u=(1,\ldots,1)/\sqrt m`$, $`P=uu^*`$. Choose

```math
D=\tfrac12 I+\tfrac12P,\qquad \epsilon=\tfrac12+\frac1{10m},\qquad \theta=1.
```

These finite-rank kernels are explicit sums of the continuous port profiles. Only the uniform singular mode is retained. Under the isolated-guide (diagonal-transfer) restriction, every column of $`D`$ has squared norm $`1/4+3/(4m)>\epsilon^2`$. Consequently all $`m`$ lanes are required even by tolerance alone. Taking every lane open gives $`T=I`$, error $`1/2`$, and exact unit transmission on $`u`$. Thus $`m-1`$ extra modes are needed—unbounded at fixed $`C=1`$—**provided couplers cannot mix lanes**.

**Role of the non-mixing restriction.** This overhead depends essentially on forbidding lateral lane mixing. If couplers are permitted to mix the $`m`$ lanes, the rank-one transfer $`T=P=uu^*`$ achieves operator-norm error $`\|T-D\|=\|-\tfrac12(I-P)\|=1/2<\epsilon`$ while transmitting $`u`$ exactly at unit power ($`Tu=u`$). Physically, a passive lossless $`m`$-to-$`1`$ combiner and $`1`$-to-$`m`$ splitter wrapped around a **single** propagating guide realizes $`T=P`$ with $`K=C=1`$ and zero additional modes across the cut. Determining attainability and sharp mode excess for general Maxwell-realizable couplers with lateral mixing remains open.

## Rank-one variant

Take $`D=P`$, $`\epsilon=1/2`$, $`\theta=1/4`$. For any diagonal T within tolerance, the average real diagonal entry is at least $`1/2`$ by testing u. It is also the average real expectation over an orthonormal basis of the orthogonal complement, by taking the trace and subtracting the u term. That average is at most $`1/2`$. Equality and $`\|(T-P)u\|\le1/2`$ force $`Tu=u/2`$, so every entry is $`1/2`$.

This setting is realizable by an identical lossless dielectric section in each guide. At guided quarter-wave thickness with TE impedance ratio $`z=2-\sqrt3`$, matching the two interfaces gives transmission magnitude $`2/(z+1/z)=1/2`$. Indeed the quarter-wave transfer matrix has diagonal zero and off-diagonals $`iz,i/z`$ in lead units. Choose the interior propagation constant equal to the external one divided by z by increasing permittivity, and compensate the phase with uniform lead length. Uniform transverse filling leaves the TE10 subspace invariant at each step by tangential matching, so the widened spectrum inside the insert creates no mixing. Place inserts before the single-mode cut. This example allows amplitude error as specified. It requires every lane even among arbitrary diagonal transmissions.

## Context and sources

Miller's thickness argument (2209.03552) motivates the distinction between mode count and basis compatibility. The prescribed-coupler setting here is narrower than freely designed multilayers (2608.26298) and gives an exact feasibility calculation with conducting separators.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4761) · [arXiv 2209.03552](https://arxiv.org/abs/2209.03552) · [arXiv 2608.26298](https://arxiv.org/abs/2608.26298)
