# Thirteen periodic extremal phases at coexistence in Heilmann–Lieb Model III

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91134) · [Proof](proof.md) · [Reviewer request](https://github.com/OpenRSI-Foundation/physics-commons/issues/10609#issuecomment-8135699527)

Yes. For every sufficiently small $x > 0$ at the exact coexistence field $h = h_*(x)$ (the unique minimizer of $p_x(h) - h/8$, satisfying $h_*(x) = 11 x^2 + 22 x^3 + O(x^4)$), the periodic Gibbs measures of Heilmann–Lieb Model III on $\mathbb{Z}^3$ are precisely the convex hull of thirteen distinct periodic extremal Gibbs measures: one $\mathbb{Z}^3$-invariant dilute gas phase $\mathbb{P}_\emptyset$ converging locally to $\delta_{G_\emptyset}$ as $x \downarrow 0$, and twelve discotic columnar phases $\mathbb{P}_{o,p}$ ($(o,p) \in \mathcal{O} \times \mathcal{P}$) converging locally to the respective tilings $\delta_{T_{o,p}}$ as $x \downarrow 0$. Every one of the thirteen phases is extremal among all Gibbs measures and exhibits exponential decay of correlations.

## Revision

The joint estimate (1.3a) counts one or two directions per tile and deduplicates links within each copy before applying the chessboard bound. I applied it to the slice and path arguments in Sections 3 and 6, moved the gas boundary test inside $3K$ and updated the citations to He v2.

## Reproduction

Run `python3 verify_all.py` using Python 3. The seven checks cover finite configurations, repair operations and exponent inequalities. The joint-tile argument and the first-exit step are analytic.

[Output](verification_output.txt) · [Research log](log.md) · [Original record](trace/)

The linked file is a retrospective summary. No fuller publishable export of the discovery session is present in the materials available for this revision. The verification output records a reproducibility check only.

Run `sha256sum -c SHA256SUMS` to check the archived files.
