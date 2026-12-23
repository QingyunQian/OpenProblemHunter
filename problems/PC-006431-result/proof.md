# Domain monotonicity forces zero mass and vanishing interior capacity for every strictly sub-Euclidean round datum

A reduction for the exact no-surrounding-horizon infimum. Both comparison domains can be smooth concentric balls in a single spherically symmetric metric. The individual infima still range over unrestricted admissible exteriors.

For each round datum of radius $`r`$ and $`H=2a/r`$ with $`0<a<1`$, monotonicity would force mass zero. Moreover every minimizing sequence would make the capacity of a fixed interior subball in the standard filled extension tend to zero, with an explicit mass-capacity inequality. A positive capacity floor for even one datum would disprove monotonicity.

## Nested homothetic data

Fix $`0<a<1`$ and set $`R=r/\sqrt{1-a^2}`$. Use a round three-sphere cap with metric $`ds^2+f^2 g_{\mathbb S^2}`$, $`f=R\sin(s/R)`$. The first sphere $`f=r`$ on the ascending side has $`f'=a`$ and bounds the inner ball. Continue over the equator. On the descending side use area radius $`u=f`$ and mass function

```math
m(u)=u(1-(f')^2)/2,\qquad g={du^2\over 1-2m(u)/u}+u^2g_{\mathbb S^2}.
```

The scalar curvature is $`4m'(u)/u^2`$ by the warped product formula. The original cap has $`m_0(u)=u^3/(2R^2)`$.

For any sufficiently small $`\delta>0`$ put $`\mu=\delta r(1-a^2)/2`$. Replace $`m_0`$ on the descending side by a smooth maximum of $`\mu`$ and $`m_0`$, equal to their maximum outside $`|m_0-\mu|<\mu/4`$. Explicitly add to $`\mu`$ the convolution of the positive part with an even smooth probability mollifier supported in $`(-\mu/4,\mu/4)`$ evaluated at $`m_0-\mu`$. This is nondecreasing. In the transition $`u`$ is comparable to $`(R^2\mu)^{1/3}`$ and $`m\le 3\mu/2`$, so $`2m<u`$ there for small $`\delta`$. Elsewhere the inequality is immediate between the equator and $`u=2\mu`$. Near $`2\mu`$ we have exact Schwarzschild. Turn smoothly through its throat by the even proper-distance solution $`f''=\mu/f^2`$, $`f(0)=2\mu`$, $`f'(0)=0`$ in a shifted coordinate. Continue out to $`u=\delta r>2\mu`$, where $`f'=a`$.

This gives the required nested balls with smooth metrics including the two turning spheres. The ambient metric can be continued to infinity. The inner and outer boundary problems individually admit the ascending Schwarzschild exteriors of masses $`\mu/\delta`$ and $`\mu`$. They have no compact immersed minimal surface by the maximum of area radius on such a surface and the strict mean convexity of its level sets. The throat used **between** the balls is not part of either of these proposed competitors.

## Logical consequence

Denote the unrestricted mass by $`B(r,a)`$. Scaling all lengths gives $`B(\delta r,a)=\delta B(r,a)`$ since the horizon condition is preserved both ways. Filling by the first cap and applying the corners positive mass theorem gives $`B(r,a)\ge0`$ (outward mean curvatures agree using the same direction). Monotonicity for this inclusion would give $`B(r,a)\le\delta B(r,a)`$ and hence zero. Thus even the subproblem for these homothetic inclusions is equivalent to vanishing, not just to some upper estimate on the inner mass. In the purely rotational one-ended class the ascending radius cannot have a critical point without a forbidden minimal orbit. The mass is then nondecreasing to ADM, so the Schwarzschild values are exact in that class.

## Quantitative necessary degeneration in unrestricted exteriors

Glue the fixed inner cap to any admissible exterior, calling the corner metric $`g`$. Fix a nonempty closed smaller concentric ball $`K`$ in its interior and a cutoff $`0\le\chi\le1`$ supported inside the cap, one near $`K`$. Take a smooth nonnegative potential $`W`$ compactly supported in the interior, at most the cap scalar curvature divided by eight and equal to a fixed $`w>0`$ on the support of $`\nabla\chi`$. Use capacity normalized as the infimum of $`\int|\nabla v|^2`$ for $`v=0`$ near $`K`$, tending to one at infinity. Then

```math
\operatorname{cap}_g(K)\le 4\pi\max(1,\|\nabla\chi\|_\infty^2/w)\,m_{\rm ADM}(g).
```


Indeed minimize $`E(u)=\int(|\nabla u|^2+Wu^2)`$ with $`u-1`$ in the homogeneous decaying energy space. Existence follows from the Hilbert space projection argument using the Sobolev inequality on this fixed AF manifold (Euclidean outside up to uniform equivalence, compact core controlled by local Poincaré with overlap to an exterior annulus). Truncation and the strong maximum principle give $`0<u\le1`$. The weak equation $`\Delta u=Wu`$ gives matching normal flux at the corner. Standard scalar transmission regularity here also follows by tangential difference quotients in Gaussian coordinates: the divergence coefficients are uniformly Lipschitz with all tangential derivatives Lipschitz, so tangential differentiation iterated in the local energy estimate gives all tangential derivatives in local $`H^1`$. Recover normal derivatives on each side from the equation. Thus the trace is smooth and the normal derivatives agree.

The metric $`u^4g`$ has nonnegative scalar curvature on both sides by the conformal formula. The mean curvatures still match by the common derivative. On the end $`u`$ is harmonic and tends to one, with outward flux $`E(u)`$ by testing against $`u-1`$ and integrating the equation. Equivalently the coefficient of $`-1/|x|`$ is $`E(u)/(4\pi)`$ in AF coordinates. For the flux computation of ADM one only needs $`u-1=O(|x|^{-1+\epsilon})`$ and the corresponding one-derivative bound for arbitrarily small $`\epsilon>0`$, obtained by comparison with radial power barriers and rescaled interior estimates (the limit one follows from the decaying $`L^6`$ norm and the same interior estimates). The ADM change is $`-E(u)/(2\pi)`$ by substitution in the surface integral. Miao's theorem therefore gives $`E(u)\le2\pi m_{\rm ADM}(g)`$. Finally use $`(1-\chi)u`$ as capacity test and the squared triangle inequality. Cutoffs at infinity give the same bound in the compact-transition convention.

Thus a sequence realizing zero must collapse this fixed filled capacity. No comparison with the capacity of the entire boundary in the reverse direction is assumed.

## Context and sources

[Jauregui, Section 4](https://arxiv.org/abs/1806.08348) discusses possible failure of monotonicity due to horizons in the intervening region. Here the intervening geometry forces an arbitrarily large factor comparing the same data up to scale. The unrestricted lower bound uses [Miao's positive mass theorem with corners](https://arxiv.org/abs/math-ph/0212025).

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6431) · [arXiv 1806.08348](https://arxiv.org/abs/1806.08348) · [arXiv math-ph/0212025](https://arxiv.org/abs/math-ph/0212025)
