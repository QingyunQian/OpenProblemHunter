# Sharp three-time Leggett–Garg envelope with pair-specific null yields and adversarial contamination

The adversarial threshold when both false nulls and differential loss are possible.

With a fair complementary setting, let $r_i$ be twice each pair's null probability and $q_i$ a lower bound on twice its clean null probability. The sharp macrorealist maximum of $C_{12}+C_{23}-C_{13}$ given just these rates is $3-2[\sum q_i-2]_+/\max r_i$. This permits value-dependent losses, with the macroscopic experiment still required.

## Rate model

Each trial selects one pair independently of a common preparation. The three signed products $S=(Q_1Q_2,Q_2Q_3,-Q_1Q_3)$ under definite noninvasive histories have product $-1$. For each pair one of the two fair detector settings is the correct null branch for the actual earlier value. Clean nulls can be lost arbitrarily on this branch, but must give the correct signed product. Other retained records can have either sign. Average the signed products over the pooled retained trials of each pair. Give the three pairs equal final weight.

Use $0<r_i\le2$ and $0\le q_i\le\min(1,r_i)$. For example an upper bound $\zeta_i$ on contamination **among retained records** gives $q_i=r_i(1-\zeta_i)$. If the calibration instead bounds false events per attempted trial by $b_i$, use $[r_i-2b_i]_+$. A bad ancilla preparation rate alone needs a transfer bound to the actual event rate.

## Extremum and attainment

Couple the three potential clean retentions on the correct branch on a single probability space, using extra random seeds as necessary. Their intersection has mass at least $h=[\sum q_i-2]_+$. There at least one product is wrong. Thus the sum of doubled retained wrong masses is at least $h$. Dividing each by its own $r_i$ costs at least $h/\max r_i$ in total wrong fraction.

For attainment, on a unit circle place consecutive failure arcs of lengths $1-q_i$, wrapping around. Where some arc covers the point assign exactly one minus to a covering index. Else assign exactly one minus to an index of maximum yield. All such triples have a realization by setting $Q_1=1$ and solving for $Q_2,Q_3$. On correct branches retain cleanly precisely outside the corresponding arc. Fill $r_i-q_i$ from unused branch capacity (total available $2-q_i$) with corrupt plus records. When contamination can only arise on the opposite branch, the same construction works provided $r_i-q_i\le1$. Stricter microscopic constraints may lower the bound.

For $r=(.98,1,1.02)$ and $\zeta_i=.04$ the threshold is below 1.28. An ideal two-state coherent rotation with equal Bloch increments $\pi/3$ and projective pair readouts gives $1/2+1/2-(-1/2)=1.5$. The gap tolerates specified pair errors whose absolute sum is below the gap. In a finite independent-run analysis construct simultaneous intervals for attempted null and wrong-null probabilities and calibration rates, use lower $q_i$ and upper $\max r_i$ in the bound, and lower-bound the observed sum by upper wrong fractions. No stationarity of the three physical correlators is used.

## Sources

[Physics Commons PC-10801](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10801) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/189302807de5630d1e746be837e976127fda4b39/data/commons/p/540.json)

Background abstract — Violation of a Leggett-Garg inequality with ideal non-invasive measurements (https://arxiv.org/abs/1104.0238)
