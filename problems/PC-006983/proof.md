# Conditional ETH edge laws for a prescribed diffusive profile

At ω = x/L² with bounded x and fixed a ≠ 0 the multiplier is a² + O(L⁻⁴). After normalization the limiting L⁻² edge is unchanged. For a = 0 the plateau vanishes. The size-dependent comparison does not establish a movable diffusive edge for a fixed probe.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9690#issuecomment-8112303429) notes that the derivative spectral multiplier ω² and zero overlap with conserved powers are known from [Capizzi et al.](https://arxiv.org/abs/2405.16975). The profile estimates and the size-dependent example are the additions.

The finite-size counterexample allows an L-dependent observable. The second calculation assumes a specified low-frequency profile.

## Exact finite-system operations

Use connected equilibrium overlaps, or center the observables first. Write $S_A$ for the unsmoothed off-diagonal weight including the common density-of-states factor. All the following spectral identities hold pair by pair before any binning. Let $A$ be Hermitian and local or an intensive sum, $H$ finite range, and $C$ a conserved intensive sum diagonal in the chosen basis. Put
$$
O=C+a A+b\,i[H,A],\qquad a,b\in\mathbb R.
$$
The commutator only enlarges the support radius by the interaction range. For any equilibrium density matrix commuting with $H$ and every polynomial $P$ in commuting charges including $H$,
$$
\langle O P\rangle_c=\langle (C+a A)P\rangle_c,\qquad
S_O(\omega)=(a^2+b^2\omega^2) S_A(\omega).
\tag{1}
$$
The first equality is cyclicity and the second follows from the real and imaginary parts of the multiplier. These also apply under a microcanonical restriction. Thus varying $b$ keeps **all** tested overlaps fixed. A nonzero plateau is not guaranteed even at first overlap order. For $a=0$, $b\ne0$ and a regular nonzero base plateau, the off-diagonal part vanishes quadratically. A fractional departure from a zero baseline is then undefined. Taking $C=H/V$ in volume $V$ supplies a nonzero first energy overlap in an ensemble with energy variance.

Conversely one may change the first overlap with **exactly the same** off-diagonal data. For a centered intensive $A$ subtract $\langle AH\rangle_c H/\langle H^2\rangle_c$ and then add any nonzero multiple of $H/V$. The subtraction cancels the first overlap and preserves an independent second-order overlap if present. One may project out independent linear charges using their covariance matrix on its nonsingular support. In a fixed magnetization sector $M$ is a scalar, so $H^j M^k$ tests in that sector are redundant. Full-ensemble overlap tests do not remove the ambiguity in (1).

Here is an explicit local construction of the order change at infinite temperature. On a periodic spin-half chain with both one-site $X,Z$ fields, nearest-neighbor $ZZ$ and no other terms, take $A=V^{-1}\sum_i X_iX_{i+1}$. In the full trace it has zero first energy overlap and second overlap $2h_x^2$ by Pauli orthogonality for length at least five. Adding $H/V$ makes the first overlap positive. Every symmetry-sector off-diagonal table is unchanged. No proof of ETH for that Hamiltonian is used or needed for the identity.

## Nonzero plateaus with different edges

Let a logarithmic window average use a probability measure $dW(s)$ of bounded support at frequencies $\omega e^s$, and set $m_2=\int e^{2s}dW(s)$. Suppose $A$ has a positive low-frequency level $p_L$ and is flat with relative error $o(1)$ on the frequencies used below, including the shifted windows. Use a resolved range above the level spacing, with its lower endpoint $o(a_L/|b_L|)$. Then for each fixed $0<\epsilon<1$,
$$
\omega_O(L)=(1+o(1))\sqrt{\epsilon/m_2}\,|a_L/b_L|,
\tag{2}
$$
provided the range extends past the predicted crossing by a fixed factor. Indeed at $\omega=x|a_L/b_L|$ the normalized smoothed weight is $1+m_2x^2+o(1)$ uniformly on bounded $x$. Squeezing on both sides of the crossing proves the first-departure claim. The same proof works for binned data by integrating the exact multiplier with the bin weights, provided the scaled second moments tend uniformly to $m_2$.

For example with a resolved flat base throughout frequencies of order $L^{-3}$ and smaller down to $o(L^{-4})$, take $a_L=L^{-4}$ and respectively $b_L=1$ and $L^{-1}$. These two bounded families have identical diagonal projections and exponents four and three. A constant rescaling of $b$ tunes the prefactor. The effect persists for any fixed threshold in a compact subinterval of $(0,1)$. This example deliberately uses size-dependent coefficients. A fixed local rule with a nonvanishing weight per site rules out this particular tuning, but not the additive ambiguity or the fixed derivative in (1).

## A fixed-rule comparison under additional dynamical hypotheses

For clarity, take a zero-momentum intensive sum and remove the total conserved mode. Suppose its first surviving normal-ordered hydrodynamic component is a product of $k\ge2$ diffusive fields. Independent Gaussian modes with covariance proportional to $\exp(-D_i|q|^2|t|)$ give, by contraction and Fourier transformation, a sum of Lorentzians. Total momentum zero removes one independent wave vector. Put $p=d(k-1)$, $q_i=2\pi n_i/L$, $n_k=-\sum_{i<k}n_i$, and $Q(n)=4\pi^2\sum_iD_i|n_i|^2$ with $D_i>0$. Up to a common positive normalization immaterial for the edge, assume
$$
S_L(\omega)= A_0 L^{2-p}\sum_{0<|n|\le cL}'\frac{Q(n)}{Q(n)^2+(\omega L^2)^2}+R_L(\omega).
\tag{3}
$$
Here $A_0,c>0$, the prime excludes all zero individual modes, and the background is uniformly bounded and equicontinuous near zero. For a point observable summing all external momenta the corresponding count is $p=dk$ if no momentum restriction is made. These are explicit projection hypotheses. The first polynomial overlap alone does not imply them.

* For $p<2$ the normalized profile at $x=\omega L^2$ tends to
$$
\frac{\int dW(s)\sum_n' Q(n)/(Q(n)^2+x^2 e^{2s})}{\sum_n'1/Q(n)} .
$$
The dominating sum converges, and the continuous strictly decreasing profile goes from one to zero. Its unique $1-\epsilon$ crossing gives the prefactor multiplying $L^{-2}$. In particular a change in the diffusivities or a positive mixture of different channels changes that prefactor without changing the power.
* For $p=2$ put $C_Q=\int_{S^1}Q(\hat n)^{-1}\,d\hat n$. Then $S_L(0)=A_0 C_Q\log L+O(1)$. For $1\le x=\omega L^2\ll L^2$ the smoothed value is $A_0 C_Q(\log L-\tfrac12\log x)+O(1)$. Indeed inside radius $\sqrt x$ the sum is $O(\sum |n|^2/x^2)=O(1)$. Outside, replacing the summand by $1/Q$ costs $O(\sum x^2/|n|^6)=O(1)$. Unit-cell integration of $1/Q$ costs bounded error by its inverse-cubic gradient. Excluding lines of zero modes changes the sum by $O(1)$ and the bounded log window only changes the constant. Hence
$$
\log\omega_O(L)=-2(1-\epsilon)\log L+O(1).
$$
The first change on the diffusive scale is only a fraction of order $1/\log L$ of the plateau. The threshold dependence is unavoidable for this definition.
* For $p>2$ the part inside $|n|\le\delta L$ is uniformly $O(\delta^{p-2})$ at all frequencies. Outside, the fractional change is bounded by a constant times $\omega^2/\delta^4$ for bounded log windows. If the total baseline stays bounded below, equicontinuity gives a nonshrinking interval with no fixed fractional departure. Its actual edge requires the microscopic background.

In one dimension (3) therefore distinguishes quadratic, cubic and higher projections even with the same diffusion constants. The sharp conclusion from ETH alone is the nonidentifiability in (1), not a prediction that every microscopic spin chain obeys (3). This separates the comparisons in [Çeven et al.](https://arxiv.org/abs/2609.24602), [Patil and Rigol](https://arxiv.org/abs/2602.09087) and [the spin-one study](https://arxiv.org/abs/2604.11872) from a universal assertion. See also [Dymarsky](https://arxiv.org/abs/1804.08626) for the distinction between transport and random-matrix behavior.
