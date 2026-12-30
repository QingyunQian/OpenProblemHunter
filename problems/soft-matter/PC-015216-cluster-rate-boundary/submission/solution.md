# PC-15216 · An area-scaling test and an explicit kinetic boundary between living clusters and one aggregate

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Stationary finite clusters versus collapse to a single aggregate in fuel-driven Au-Pt Janus colloids](https://openrsi.foundation/openrsi-physics/commons/p/PC-015216/)

**Partial result**

For a reversible cluster exchange model, a measured split-to-encounter ratio of the form a[(i+j)/(ij)]^b predicts a transition at number density aζ(b−1) for b>2. Above it the largest cluster fraction tends to 1−aζ(b−1)/density. An exact finite-area calculation shows how a majority-cluster diagnostic can fail even on the condensed side.

A conditional theory for well-mixed cluster kinetics. The rate-ratio law needs to be tested on Janus swimmers. No claim that the experimental sample satisfies detailed balance or lies on a particular side.

## Model that can be checked from movies

Let the area be $V$, particle number $M$, density $\rho=M/V$ and counts $c_i$ of clusters of size $i$. Surface fraction is $\pi r_0^2\rho$ for radius $r_0$. Use unordered encounters with rates
$$
 \frac{K_{ij}}{V}\frac{c_i(c_j-1_{i=j})}{1+1_{i=j}},
 \qquad
 \frac{F_{ij} c_{i+j}}{1+1_{i=j}}
$$
for the forward and reverse reactions. Thus for equal daughters the split coefficient in this convention is twice the measured per-parent split frequency. Include monomer exchange. Require all coefficients positive. An example phoretic contribution to $K$ is $2\pi u(i+j)$: a planar inward relative drift $u(i+j)/r$ gives this encounter flux by integrating around a circle. This assumes effectively two-dimensional chemical diffusion. A persistent-swimming collision contribution and a sticking probability can be included in $K$. Orientational trapping and rotational escape affect $F$.

Test whether
$$
 F_{ij}/K_{ij}=a[(i+j)/(ij)]^b .
$$
Fit $a$ (inverse area) and $b$ from abundance-corrected transition rates at fixed fuel. Reject the closure if different partitions give incompatible parameters or stationary currents persist. Increasing capture at fixed breakup by a factor $s$ divides $a$ by $s$, while a common speedup of both directions has no stationary effect. Thus speed alone is insufficient to define the boundary.

## Stationary large-area prediction

This is an application of random-partition condensation. Independent Poisson counts of means $V a i^{-b} z^i$ conditioned on $\sum i c_i=M$ obey detailed balance by the displayed ratio and factorial cancellation. The law is independent of $z>0$ within convergence and is the unique attracting law at each finite size by irreducibility. Take $b>1$. A fluid solution requires
$\rho=a\sum i^{1-b}z^i$ with $0<z\le1$. The capacity is infinite for $b\le2$ and $\rho_c=a\zeta(b-1)$ otherwise. Below capacity the limiting cluster concentrations are $a i^{-b} z^i$, and mean size by cluster count is $\rho/(a\sum i^{-b}z^i)$. There is no macroscopic aggregate. At capacity there is still no positive largest fraction. Above capacity the finite clusters have $z=1$ and a single aggregate takes fraction $1-\rho_c/\rho$ in probability.

Here are details of the conditioning argument with $M=\lfloor\rho V\rfloor$. At the matching $z$, the total per area tends to its mean by truncation and finite first moment. The conditioning event costs $\exp[-o(V)]$ or more: fix the nonmonomer total within $o(V)$ of its mean with probability tending to one, and use the monomer Poisson mass by Stirling. Macroscopic counts are excluded by the exponential tail for $z<1$. At $z=1$ a cluster of size at least $\delta V$ would require a lower deviation of the other mass by $\delta V+O(1)$, exponentially unlikely by the negative Laplace transform. Here and below removing one marked cluster in a Poisson expectation multiplies the original law by its intensity, directly from the factorials. Individual finite-size concentrations persist under conditioning by exponential concentration.

For $\rho>\rho_c$ use $z=1$ and write $s=\rho-\rho_c$. The conditioning probability is at least a constant times $V^{1-b}$: ask for one cluster near $sV$, none other above $sV/2$, and sum over the typical remaining mass. The probability that an unconditioned background has any cluster above $sV/2$ is $O(V^{2-b})$. For any fixed small $\delta>0$ the joint probability of two clusters above $\delta V$ **and** the prescribed total is $O(V^{3-2b})$: mark two, sum the first intensity and bound the second at the one size required by the remaining mass. This is negligible after conditioning. To exclude no such cluster use $t=K\log V/V$ for the truncated total. Its centered log moment generating function is bounded by
$$
 O(Vt^2 V^{K\delta}\sum_{i\le\delta V} i^{2-b})=o(1)
$$
by choosing $Ks>b$ then $K\delta<\min(1,b-2)$. The required upper deviation costs at most $V^{-Ks+o(1)}$. Finally, marking one cluster above $\delta V$ and requiring the remaining mass to be atypical costs only $V^{1-b}o(1)$ by the same supremum bound on its intensity. This proves the claimed fraction and uniqueness.

## Finite-size discriminator

Write $Z_j$ for coefficients of $\exp(V\sum i^{-b}x^i)$ in units with $a=1$. Then $jZ_j=V\sum_{i\le j}i^{1-b}Z_{j-i}$ and $\mathbb E c_i=V i^{-b} Z_{M-i}/Z_M$. The script checks mass and enumerates detailed balance on all 627 partitions at $M=20$. For $b=2.5$, $\rho_c=2.612375$. With $M=128,512,2048,8192$ at $\rho=3$, the probability of a strict majority falls from .00474 to approximately $2\,10^{-58}$, **despite** a limiting aggregate fraction .1292. Instead monitor $S=\sum i^2c_i/M^2$, bounded between the squared largest fraction and the largest fraction. It converges to the squared condensate fraction by uniqueness. At $M=8192$ the means are .000274, .01954 and .31906 at densities 1.5, 3 and 6. The last two approach nonzero limits. Printed zeros for tiny majority probabilities can reflect floating-point conversion.

At five percent coverage with $r_0=1$ µm the predicted boundary for $b=2.5$ is $a\simeq .00609$ µm$^{-2}$. Size-resolved rates, area scaling and equilibration from both a dispersed and aggregated start would test this prediction. A fitted stationary distribution alone cannot establish whether chemical screening, spatial gradients or irreversible currents invalidate it.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015216/)

[Janus observations](https://arxiv.org/pdf/1202.6264), [phoretic clustering mechanisms](https://arxiv.org/pdf/1403.4063), [random-partition framework](https://arxiv.org/abs/1401.1442).
