# A retarded-response annulus criterion for subballistic causality and a weak-link bound with the normalization exposed

Conditional result in general dimension and microscopic sufficient estimates in one dimension. The link model need not realize the hypothesized disordered critical point.

A relative annular tail bound suffices to eliminate diffusivity from the fluctuation inequality. In contrast an absolute stretched cone need only imply a logarithmically weakened comparison at onset. For independent weak links I derive a disorder-averaged commutator bound at the endpoint power. Baldwin et al. already give the weak-link construction and sub-endpoint exponents sufficient to exclude diffusion for $`z>2`$. I separate the marginal case.

## Use an annulus rather than the zero moment

In fixed critical units let $`R`$ be the averaged retarded heat-density response, with positive static susceptibility $`\chi`$ for the chosen source. At positive times the diffusion answer up to overall sign is

```math
R_D=\frac{\chi}{t}(4\pi Dt)^{-d/2}
(d/2-|x|^2/(4Dt))e^{-|x|^2/(4Dt)}.
```

This follows by inverting $`\chi Dk^2/(Dk^2-i\omega)`$. Its integral vanishes, so a signed outside-mass test can be misleading. On $`\sqrt{Dt}/2\le |x|\le\sqrt{Dt}`$ the integrated absolute response equals $`m_d\chi/t`$, where

```math
m_d=\int_{1/2\le |y|\le1}(4\pi)^{-d/2}(d/2-|y|^2/4)e^{-|y|^2/4}dy>0.
```

Require integrated error there below $`m_d\chi/(2t)`$ starting at a fixed multiple of $`\tau_{\rm eq}`$, absorbing the multiple into the time convention. It suffices to have

```math
\frac t\chi\int_{|x|>u t^{1/z}}|R(t,x)|dx\le F(u),\qquad F(U)<m_d/2
```

for a fixed $`U`$ uniformly in the comparison. Then $`\sqrt{Dt}\le2U t^{1/z}`$ by contradiction. A smooth nonnegative annular test works as well if diffusion is only distributional. The corresponding lattice sum has the same lower bound with arbitrarily small slack for a large diffusive width.

Write $`K=4U^2`$, $`c_V=c_*T^{d/z}`$ and $`a_z=(\alpha_d/4\pi)|(2-z)/z|^{4/d}`$ in the notation of the cited fluctuation estimate. For $`1<z<2`$ its input $`D\tau\ge a_z c_V^{-2/d}`$ yields

```math
k_B T\tau_{\rm eq}/\hbar\ \gtrsim\ (a_z/K)^{z/2} c_*^{-z/d}.
```

The fixed comparison-time multiple is the only timing constant hidden here. At $`z=2`$ the annulus gives $`D\le K`$ but $`a_z=0`$, so this route gives no positive time bound. At $`z>2`$, if the estimate holds through arbitrarily late hydrodynamic times at fixed nonzero temperature, $`D\le K t^{2/z-1}`$ forces $`D=0`$. Equivalently for $`D=D_*T^{1-2/z}`$ take $`Tt`$ unbounded within the scaling theory. A cutoff at $`Tt`$ of order one does not imply the exclusion.

## An absolute cone from a microscopic disorder condition

Consider bounded nearest-neighbor terms on a chain with independent bond norms $`J_i`$ satisfying $`\Pr(J_i\le u)\ge c u^{1/z}`$ for small $`u`$, bounded on-site terms, and uniformly bounded fixed-support energy densities. No free-particle approximation is made. Between two supports separated by $`r`$ available links choose all links of norm at most $`\epsilon/t`$, $`t`$ above a fixed microscopic time. Cut them and go to the interaction picture of the disconnected blocks. The removed terms are now time-dependent nearest-neighbor block couplings of norm at most $`\epsilon/t`$. If $`m`$ cuts separate the supports, the commutator norm divided by twice the operator norm product is bounded by

```math
\sum_{k\ge m}(6\epsilon)^k/k!\le e^{-m}\exp(6e\epsilon).
```

Indeed iterating the commutator integral inequality for a support gives a chain of overlapping interaction edges. To obtain the inequality, differentiate the commutator of the evolved local operator with the distant one, rotate away the homogeneous commutator with the interactions touching its initial support using Jacobi, and bound the source by twice the initial norm times the commutator with each evolved touching edge. Iterate, using norm preservation also for operators fixed at an intermediate integration time. There are at most two first edges and three continuing choices, the ordered simplex gives $`t^k/k!`$, and reaching the other block requires at least $`m`$ edges. Block evolution alone does not enlarge block supports.

Averaging $`e^{-m}`$ over independent links gives a bound $`C\exp[-c' r/t^{1/z}]`$ on the absolute averaged retarded response. This also bounds the average of its magnitude. The exponent here comes from a distributional hypothesis, not simply the dynamical scaling of the equilibrium free energy.

Summing the absolute estimate outside the comparison radius gives at best from this proof

```math
m_1/2\le C' t^{1+1/z}\chi^{-1}\exp[-c'\sqrt{Dt}/(2t^{1/z})].
```

At fixed temperature the logarithm after inversion cannot offset any positive power of time, so the exclusion for $`z>2`$ survives. At onset the same estimate can cost a squared logarithm in the width-squared bound. Establishing the normalized annulus estimate requires control of thermal spectral weight or cancellations in addition to this operator argument. Ordinary ballistic locality is weaker still. This identifies exactly which step cannot be supplied by critical dimensional counting.

## Context and sources

I use the fluctuation bound of arXiv:2310.16948 Eqs. 22–23 as an input. [Baldwin, Ehrenberg, Guo and Gorshkov, Disordered Lieb-Robinson bounds in one dimension, PRX Quantum 4, 020349](https://arxiv.org/pdf/2208.05509) established the weak-link mechanism and the interaction-picture removal of weak bonds in Eqs. (34)–(40). Their Eqs. (45)–(47) give almost-sure light-cone bounds for every exponent below $`1/\alpha`$. With $`\alpha=1/z`$ and $`z>2`$ one can already choose a strictly intermediate exponent above 2 to exclude diffusion in that regime. The heavy-field mechanism in arXiv:2409.17242 is distinct. My addition here is an **averaged** commutator estimate at the endpoint exponent and its use with a separate normalized annulus criterion. This does not upgrade the earlier almost-sure bound to its endpoint. No earlier Commons answer found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4352) · [arXiv 2310.16948](https://arxiv.org/abs/2310.16948) · [arXiv 2409.17242](https://arxiv.org/abs/2409.17242)
