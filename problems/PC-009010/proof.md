# A selection-corrected cycle test for merger remnants and a sharp hidden-cutoff interval

[PC-9010 · From the primordial black-hole birth spectrum to the merger mass spectrum](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9010) · Partial result

## Forward map

Work in one narrow redshift slice with unordered mass bins. Let the birth numbers be $b_i$, a specified accretion map $G_{ki}$ give surviving single-body probabilities, and $p=Gb$. For independently sampled components put the expected detected counts at
$$D_{ij}=W_{ij}x_ix_j+R_{ij},\qquad x_i=\sqrt A\,p_i.$$
Here $A$ sets the overall event scale. $W$ includes pair-formation bias from the initial spatial model, disruption, detector efficiency and a factor two for unequal unordered bins. $R$ counts events involving a remnant. This is an effective rate model with a free scale, appropriate when depletion can be neglected or absorbed into $G$. Apply it separately at each redshift. Correlated mass growth beyond a specified pair kernel is an additional nuisance.

If $R=0$, on positive observed edges $y_{ij}=\log(D_{ij}/W_{ij})=u_i+u_j$. Solve along a spanning tree from one unknown root value. A closing odd walk fixes that value, an even walk requires zero alternating sum. Consistency of every closing constraint is necessary and sufficient, including for missing cells. A connected bipartite graph leaves one opposite log shift on its two sides. Hence even a perfectly measured mass-pair sample can move a relative peak height arbitrarily if selection removes all odd cycles and the scale is free.

## Sharp excess

Allow arbitrary nonnegative $R$. Maximize $\sum W_{ij}x_ix_j$ subject to each term being at most $D_{ij}$ and $x\ge0$ on the measured cells. Subtract this maximum from the observed sum. The result is sharp when all shapes of $p$ are allowed, since the residual itself supplies the missing channel. A known growth map and restricted birth spectra can only raise this lower bound.

For two fully visible bins write $a=D_{11}/W_{11},b=D_{12}/W_{12},c=D_{22}/W_{22}$, all positive. If $b\ge\sqrt{ac}$, both diagonal upper bounds can be attained together. Otherwise monotonicity forces $x_1x_2=b$. With $z=x_1^2$ the objective is
$$W_{11}z+W_{12}b+W_{22}b^2/z,\qquad b^2/c\le z\le a.$$
Convexity puts the maximum at an endpoint. The script checks both regimes with nonuniform weights. If the highest diagonal is saturated in every optimum, that mass is required at minimum contamination.

Finally for a continuous first-generation spectrum with observable upper endpoint $M_z$, positive pairing near the edge and common multiplicative growth $g_z\in[l_z,u_z]$, a common birth endpoint lies in $\bigcap_z[M_z/u_z,M_z/l_z]$. This is sharp for endpoint information alone by setting $g_z=M_z/M_{\rm birth}$. In the presence of arbitrary remnants the raw maximum cannot be substituted for the first-generation edge.

## Scope

The disruption and selection kernel must be specified independently. Violations certify contamination or model failure, with a remnant interpretation only if the remaining channels are excluded. The test is conditional on merger rates, without sampling error.

## Sources

- [Bird et al., Primordial Black Hole Dark Matter](https://arxiv.org/abs/2203.08967)
