# Sharp selection-corrected seed fractions with common growth and pairing delays

[PC-8586 · Identifiability of light and heavy black-hole seeds with high-redshift LISA mergers](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8586) · Partial result

## A joint delay screen

The seed and accretion histories reviewed by Volonteri et al. motivate treating growth as a nuisance history. Consider the fraction of **components** of merging binaries born heavy, with mixed binaries allowed. Given measured source attributes $x=(m_1,m_2,z,\chi_1,\chi_2)$, label the origins $a,b$ independently light or heavy. At the start of the common uncertain growth interval take the log masses reachable from label $j$ to fill $[l_j,u_j]$. Include prior growth here. At redshift $z$ let a common pairing-to-merger delay $t$ range over $[0,T(z)]$. Allow independent log-growth rates in $[g_i^-,g_i^+]$ conditional on label, spin and environment, with $0<g_i^-\le g_i^+$. Assume every combination at fixed delay is reachable. Reject spin-incompatible labels first.

For given labels intersect the delay range with both intervals
$$[(\log m_i-u_{j_i})/g_i^+,(\log m_i-l_{j_i})/g_i^-].$$
The test is necessary by integration and sufficient by continuity of the Minkowski sum of initial masses in log space and integrated growth. If $g_i^-=0$, the upper test becomes $\log m_i\ge l_{j_i}$. Assign each surviving history a two-vector indicating the fractions of heavy components and of mixed binaries, respectively, e.g. $(1/2,1)$ for LH. Denote the finite set by $F(x)$. An empty set on positive detected measure falsifies the envelope.

## Exact frontier

Let $D$ be the detected law and $s(x)>0$ the probability of detection on its observable support, independent of hidden origin conditional on $x$. For any linear contrast $c$ of the two fractions the sharp upper limit there is
$$U(c)=\frac{\int\max_{v\in F(x)}c\cdot v\, dD(x)/s(x)}{\int dD(x)/s(x)}.$$
The lower bound is $-U(-c)$. Indeed inversion fixes the visible population measure. At each point select a maximizing label, breaking ties in a fixed order, and a delay at the left endpoint of the intersection. This realizes the bound by a population of actual envelope histories. Randomization gives the convex frontier, including correlations between the two fractions. If a fraction at most $b$ of mergers has zero detectability and that region allows every label, the upper support becomes $(1-b)U(c)+b\max\{0,c_1,c_1/2+c_2\}$. Without a bound on this missing fraction, the closure may be the full label triangle.

## A high-redshift slice

In illustrative base-two logs relative to 100 solar masses, take point seeds at 0 and 9, a delay of at most 10 time units and rates from 1 to 2 doublings per unit. At $(10,10)$, the two components separately permit both labels. At $(11,4)$ the primary alone permits both but the shared clock rules out both LL and HH, leaving precisely one heavy seed. The latter follows because LL needs at least 5.5 units for the primary but at most 4 for the secondary. The script propagates four strata, including a high-mass stratum requiring heavy seeds, through both the visible and missing-population corrections. Changing duty-cycle bounds or the cosmic time budget changes the screen. No seed demography is assumed universal.

## Scope

These are population identification bounds under freely mixed histories. The four strata are synthetic, with exact observed attributes and no measurement error. No forecast of LISA event counts or posterior precision is assumed.

## Sources

- [Volonteri, Habouzit and Colpi, The origins of massive black holes](https://arxiv.org/abs/2110.10175)
- [Volonteri et al., Weighing Black Holes in Little Red Dots with LISA](https://arxiv.org/abs/2612.03906)
