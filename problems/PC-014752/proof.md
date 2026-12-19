# Chronology-sharp bounds on escaped Martian water from isotope enrichment and loss-rate caps

[PC-14752 · Partition of ancient Martian water between atmospheric escape and crustal storage](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14752) · Partial result

## A constrained inverse problem

Use water-equivalent light hydrogen column $W$ and isotope ratio $R$. Over an epoch assume a homogeneous reservoir decreasing from $U$ to $V$. The escaping material has ratio $\alpha R$, crustal storage has $\beta R$, with known $\beta>\alpha\ge0$. Write $x=\log(U/W)$ and $u(x)$ for the escape share of instantaneous loss. Balance of $WR$ gives
$$
I=\int_0^L u\,dx=\frac{\log(R_f/R_i)-(1-\beta)L}{\beta-\alpha},\quad
E=U\int_0^L u e^{-x} dx,\qquad L=\log(U/V).
$$
The first constrains escape in logarithmic inventory, the second is escaped mass. Known loss-rate constraints can be expressed as $l(x)\le u\le h(x)$ if the total loss schedule is fixed. For instance divide each allowed escape rate by the total depletion rate and clip to $[0,1]$.

Feasibility requires and suffices that $I$ lie between the two integrated envelopes. Begin at $l$ and spend the excess $I-\int l$ using capacity $h-l$ from the start for the maximum mass or the end for the minimum. To prove the maximum, subtract the weight at the switching point from $e^{-x}$. The optimizer minus any competitor then has the same sign as the centered weight on each side, and the removed constant integrates to zero. Reverse for the minimum. Interpolation realizes every intermediate mass. With several measured inventory and isotope anchors apply this rule independently on each epoch and sum intervals. A single instantaneous rate measurement has zero integration weight. A rate constraint over a finite final epoch can matter.

With unrestricted shares the bounds reduce to $V(e^I-1)$ and $U(1-e^{-I})$. The half-loss threshold is $H=(U-V)/2$. Crustal dominance is forced when $I<\log[2U/(U+V)]$ and escape dominance when $I>\log[(U+V)/(2V)]$.

## Fixed recent epoch

Take $U=300,V=30$ metres, ratios 3 to 6 in a common standard, $\alpha=0.2,\beta=1$. Fix $u=1/2$ over the final 36-to-30 metres. This adds three metres of escape and consumes $\log(36/30)/2$ of the isotope budget. Applying the unrestricted bounds only to 300-to-36 gives the two explicit histories below. Both have the same final ratio and can use the same recent time schedule. A measured integrated crustal range $[C_-,C_+]$ further intersects the interval with $[U-V-C_+,U-V-C_-]$. Empty intersection falsifies this particular closed model.

## Scope

No new estimate of the Martian inventory is asserted. The calculation omits late additions, isotope exchange and atmospheric fractionation outside the specified law. External mineral and geophysical measurements must still be intersected with this feasible set.

## Sources

- [Scheller et al., Long-term drying of Mars by sequestration of ocean-scale volumes of water in the crust](https://pubmed.ncbi.nlm.nih.gov/33727251/)
