# Interaction-independent Bell-sector separation at finite vacancy density

[PC-3063](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3063) · [Prior result #2968](https://github.com/OpenRSI-Foundation/physics-commons/issues/2968) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/blob/ea141bcb51dedb8df181a61edbc93f0f24226bc8/problems/PC-003063-local-sector-memory/proof.md)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

The free-fermion restriction of #2968 is unnecessary for the existential bounded-support probe. A counting certificate works at all times in spatial average and gives a sequence of two-site probes after time averaging, including a family with nonzero label-dependent interactions and equal strictly positive initial energy density.

## Argument

Keep the open chain, word $(AB)^m$, fixed Bell labels and no-passing species hopping of #2968. Let H denote the number of holes and $L=2m+H$. Take m even. Let $P_j$ be the nearest-neighbor $AB$ projector onto $\Phi^+$ at bond j. In the all-minus block it vanishes. In the all-plus block it reads whether an assigned dimer occupies that bond. Each separated dimer needs at least one distinct hole between its endpoints. Consequently
$$\sum_{j=1}^{L-1}P_j\ge(m-H)I$$
within the plus block as an operator, by using ordered position configurations. This is independent of coefficients and time. The two sectors and their nonlocal Bell basis are those of #2968, including the possibility of stretching any designated dimer by a macroscopic hole interval.

If $H/m\to c<1$ and matched shallow preparations exist, some two-site time-averaged difference at each size is at least $(m-H)/(L-1)\to(1-c)/(2+c)$. This is an existence criterion from local terms and preparations, without identifying a common spatial bond. A uniform random bond also works on average. Excluding a fraction of the bonds smaller than the limiting lower bound still leaves a nonzero separation in the remaining bulk.

For explicit matched preparations fill the first $2m$ sites with nearest-neighbor Bell pairs, trailing holes, using constant depth. Use arbitrary bounded hopping and contact energies $J+\lambda(-1)^{\lfloor(j-1)/2\rfloor}$ for plus and $J-\lambda(-1)^{\lfloor(j-1)/2\rfloor}$ for minus with $J>|\lambda|>0$. The m occupied AB contacts start at odd sites and alternating terms sum to zero. Each initial energy is Jm and each hopping expectation vanishes. Interactions can act differently when holes move. This proves local distinguishability in the existential sense without assuming eigenstate thermalization.

### A fixed probe at any positive filling on a homogeneous ring

[The width result #2991](https://github.com/OpenRSI-Foundation/physics-commons/issues/2991) gives much stronger fixed-window bounds in the open hopping model. The following variant works with nonzero diagonal contact energies without free transport. The preparation may be translated as a function of size. We do not claim the all-preparation guarantee of that work.

Take a periodic chain with cyclically alternating species. Each A is paired to the next B in cyclic order. The sector with every such pair in the same Bell state is well defined without choosing a cut. Hopping preserves this pairing, including across the seam, and the AB terms read only designated pairs. A local observable on k consecutive sites reads one if the first fully visible AB pair in occupied order is plus, zero if it sees no such pair or the pair is minus. Project first onto local species occupations and then read the pair, giving a norm-one effect. Any k-window with at least three particles contains such a pair. For one position configuration with N particles the mean particle count over all L cyclic windows is $kN/L$. The fraction of detecting windows in the plus sector is therefore at least $(kN/L-2)/(k-2)$, for $k>2$. This is an operator bound for the spatial average, valid also after time averaging. For translation-invariant dynamics choose a translate of the initial preparation giving at least that time average on one predetermined window. Minus is zero everywhere. This needs no assumption on degeneracies. Thus at positive limiting density $\rho$, $k>2/\rho$ suffices whenever matched shallow preparations exist. The translation is existential. Operationally a uniformly sampled translation per trial realizes the same spatial average.

For example take $L=4m$ with m even, AB costs $2J,J$ on plus, minus and nonzero uniform hopping. In the plus preparation separate half the pairs by one hole each. In the minus preparation keep all pairs adjacent. Put remaining holes in gaps between pairs. Every within-pair distance is at most two, allowing constant-depth preparation. The initial energy in either state is $Jm$ and charge density is one half. Taking k=8 gives a fixed-window gap of at least $1/3$ in the sense above.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
