# Exact gapped sectors containing thermofield doubles

**Scope matters.** The question asks for membership in the ground *space* and a gap above that sector. It places no bound on degeneracy. For this formulation, even clustering is unnecessary. The following construction has many independent constraints and an exactly unit gap. The ground fraction goes to zero on square samples. The ground dimension is still large. This does not prove a unique-parent or bounded-degeneracy statement or rapid mixing of a Gibbs sampler.

Take a two-dimensional lattice with the usual bounded geometry, uniform finite local dimension and bounded sum of interaction strengths through each site, finite range, and fixed finite $\beta$. Pair the copies at the same site. The construction works for noncommuting interactions.

1. At any specified site of dimension $d\ge2$ there is an exponentially localized orthogonal projector annihilating the TFD, with kernel fraction $1/d^2$.
2. On side-$L$ squares with site dimension $d$, one may impose $m=\lfloor L^{1/2}\rfloor$ independent **commuting** quasi-local projector constraints simultaneously, with exact kernel fraction $d^{-2m}$, a gap of one and uniformly rapid interaction decay. The same proof works on other samples admitting that packing. A single site suffices on arbitrary shapes.

The ingredient is quantum belief propagation applied at **half** inverse temperature, as a congruence on the unnormalized square root. The joint construction below avoids assuming that separately dressed single-site projectors commute.

## Local change of the square root

Put $\tau=\beta/2$ and $B_s=e^{-\tau H_s}$. On a bounded local path with derivative $V$, let $F_s$ be obtained from $V$ by the energy-difference multiplier
$$
 f(\omega)=\frac{\tanh(\tau\omega/2)}{\tau\omega/2},\qquad f(0)=1.
$$
At $\beta=0$ use the bare pair projections directly. For positive $\beta$ the divided-difference derivative in an energy basis gives
$$
 B_s'=-\frac{\tau}{2}\{F_s,B_s\}.
$$
Indeed the ratio of the difference of exponentials to their sum is minus the indicated hyperbolic tangent. Consequently $B_s=O_s B_0 O_s^\dagger$ with $O'_s=-\tau F_s O_s/2$, $O_0=I$. This is the standard belief-propagation differential equation. It implies the exact vector relation, without normalization,
$$
 |B_s\rangle\rangle=(O_s\otimes\overline O_s)|B_0\rangle\rangle,\qquad
 |B\rangle\rangle=(B\otimes I)|\Omega\rangle .
$$

Here are uniform estimates needed below. $F_s$ is a probability average of $e^{itH_s}V e^{-itH_s}$. The averaging density is a mixture of $(\nu_j/2)e^{-\nu_j|t|}$ with $\nu_j=(2j+1)\pi/\tau$ and weights $8/(\pi^2(2j+1)^2)$, $j\ge0$. The Fourier transform follows by logarithmically differentiating the product for $\cosh$ over its imaginary zeros, or summing the partial fractions of $\tanh$. Thus $\|F_s\|\le\|V\|$ and the time tail is exponentially small.

For $V$ confined to a fixed neighborhood of one site, conditional expectation onto its radius-$r$ ball gives $F_s^{[r]}$ of no greater norm and error $Ce^{-\kappa r}$. To see this, below time $r/(2v)$ apply the finite-range Lieb–Robinson estimate to the evolved local operator and average exterior unitaries. Equivalently sum the individual-site commutator bounds outside the ball, with polynomial volume growth absorbed by reducing the exponent. Above that time use twice the norm times the averaging tail. All constants can be chosen uniformly along paths with bounded local strengths. They may depend strongly on temperature.

## One constraint

Delete the terms touching site $j$, and restore them along the linear path of length one. In the deleted model the TFD belongs to the space $E$ with the pair at $j$ fixed to the normalized maximally entangled vector. Its dimension fraction is $1/d^2$. At the endpoint put $D=O_1\otimes\overline O_1$. Both $D$ and its inverse have norms at most $\exp(\tau\|V\|)$, by the evolution equations for the propagator and inverse. Using the radius-$r$ filter instead gives $D_r$ with the same bounds and $\|D-D_r\|\le C'e^{-\kappa r}$ by variation of constants.

Use the orthogonal projection onto $(DE)^\perp$. Its radius-$r$ version is supported in the doubled ball since $E$ is free everywhere else. The two projections differ exponentially little. In fact for invertible $X,Y$ the distance from a unit vector of $XE$ to $YE$ is at most $\|X-Y\|\|X^{-1}\|$ by using the same preimage. Interchanging $X,Y$ bounds the other directed distance, and their sum bounds the projection difference. Telescoping successive approximants gives an exponentially decaying interaction about the center. The exact projection is nonzero, annihilates the exact purification, and has spectrum $\{0,1\}$.

## Many constraints, with exact commutation

Choose $m$ centers mutually separated by more than $3r$ with $r=\lfloor L^{2/3}\rfloor$. A grid has order $L^{2/3}$ available places, sufficient for large $L$. Delete all interactions touching these centers simultaneously, and let $E$ impose all $m$ bare pair constraints. Restore the terms on one path with derivative $\sum_j V_j$, grouping by center. Filter each $V_j$ with the **same current full Hamiltonian**. Linearity of the filter gives the exact total generator as their sum. Truncate each filtered term to its own radius-$r$ ball. The approximate propagator now factors across disjoint balls, even with path ordering. Write $D$ for the exact doubled propagator and $Y$ for the tensor product of truncated doubled propagators.

There are volume-independent constants with
$$
 \|D^{\pm1}\|,\|Y^{\pm1}\|\le e^{Cm},
 \qquad \|D-Y\|\le C m e^{Cm-\kappa r}.
$$
Indeed the doubled generators have norm at most a constant times $m$ and differ by at most $Cm e^{-\kappa r}$, so integrate the difference between two propagators. Constants may be enlarged. The projections $P,Q$ onto $DE,YE$ therefore satisfy
$$
 \|P-Q\|\le C m e^{2Cm-\kappa r}=O(e^{-\kappa' L^{2/3}}).
$$
This step is why the number of centers is chosen smaller than the truncation radius.

The orthogonal projection $Q$ is the product of commuting local ground projections, one per ball. Each complementary constraint $h_j$ is uniformly exponentially localized about its center by the single-center projection estimate, comparing the truncated generator at $r$ with the one at any smaller radius along the same full path. Thus $H_0=\sum_j h_j$ has gap one and ground space $YE$.

For large $L$ use the unitary polar part $U$ of $PQ+(I-P)(I-Q)$. The latter intertwines $Q$ with $P$ and differs from identity by $(P-Q)(2Q-I)$. Its singular values are within $\|P-Q\|$ of one. Hence $UQU^\dagger=P$ and $\|U-I\|\le2\|P-Q\|$. Set
$$
 H_{\rm par}=U H_0 U^\dagger .
$$
This preserves the commuting projections and the exact spectrum, and gives ground space $DE$ containing the actual TFD. Each corrected projector differs from the ball projector by at most $4\|P-Q\|$. Collect even the sum of all global corrections as one term of norm at most $4m\|P-Q\|$, rapidly decreasing in the sample diameter. Together with the ball telescoping series this gives a uniform interaction bound faster than any inverse power, including after summing terms incident to a site. Finite exceptional sizes may use any $m$ distinct centers and a unitary rotating the bare sector to contain the TFD, with the uniform constants enlarged on those sizes.

This construction uses the allowance of rapid quasi-local tails and the absence of a ground multiplicity restriction. The filters are generally nonunitary. They transport selected subspaces, and one cannot infer a volume-independent condition number for a simultaneous change of all sites from the proof.
