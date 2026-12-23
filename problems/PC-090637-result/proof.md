# A two-site deficit in the depleted resolvent expansion gives complete localization for λ ≥ 47.8

[PC-90637](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90637)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For the cubic box-disorder Anderson model we prove complete localization for every λ ≥ 47.8 (W ≥ 95.6). This goes below the one-site self-avoiding-walk threshold. It does not reach the requested λ = 25. The new estimate saves a factor 0.929 per pair of steps by combining a branching deficit with a displaced one-site integral.

## Argument

Use arbitrary finite induced subgraphs, including all depletions, and unit hopping. Write G for the resolvent, superscripts for deleted sites. We use the self-avoiding-walk framework and the rigorous bound $\mu_3\le4.7114$ quoted by [Schenker, p. 2](https://arxiv.org/pdf/1305.6987). We can round the latter up to 4.712. Our change is to the integration bound, not the walk count.

Take $s=3/4$, $p=1-s=1/4$, $A=\lambda^{-s}/p$. Work first at arbitrary fixed real energy. All needed minors are nonsingular almost surely by the top monomial in the independent continuous diagonal entries. Write
$$
 f(h)=\frac p2\int_{-1}^1 |v-h|^{-s}\,dv .
$$
This is even, decreasing for $h\ge0$ and at most one, by integrating the power on either side of h. Also $f(3/2)=((5/2)^p-(1/2)^p)/2<0.21$. Hence a diagonal Green function conditionally costs at most A in s-moment.

### Allocate a deficit to each outgoing edge

For target w at graph distance at least two from x, set $g_i=G^x(i,w)$ on neighbors i of x. Then $G(x,w)=-G(x,x)\sum g_i$. For $a_i=|g_i|$, $b_i=\sum_{j\ne i} a_j$ and $c=1-2^{s-1}$,
$$
 |\sum g_i|^s\le\sum_i (a_i^s-c\min(a_i,b_i)^s).
$$
Indeed if the largest a is at least the sum b of the others then $(a+b)^s-a^s\le(2^s-1)b^s$ by concavity. The deficit is at least $2c$ times the sum of the other powers, enough to pay also for $b^s$. Otherwise every a is at most half the total and $\sum a_i^s\ge2^{1-s}(\sum a_i)^s$. Zero totals are trivial.

Integrate x first. If the diagonal denominator is $V_x-h$, with $V_x$ uniform on $[-\lambda,\lambda]$, the total is now bounded by a sum of edge budgets
$$
 A f(h/\lambda)(a_i^s-c\min(a_i,b_i)^s).
$$
All are nonnegative. We integrate each budget in its own next site y=i before taking any further triangle inequality.

### The two-site identity

Freeze everything outside x,y. The Schur complement on the ordered pair has entries $V_x-a,t,t,V_y-d$ in row order, with real a,d,t fixed. Write $u=V_y-d$. Then
$$
 h=a+t^2/u,\qquad g_y=B/u,\qquad \sum_{i\ne y}g_i=C+(t-1)B/u .
$$
Here $B=-\sum_{j\sim y, j\ne x}G^{xy}(j,w)$. Indeed the other components of the depleted column are the twice-depleted column minus the twice-depleted inverse applied to the y hopping vector times $g_y$. Summing on the other neighbors of x gives coefficient t minus the direct hopping one. The constant C is immaterial. Coincident neighbors in a general graph cause no issue. If B vanishes the entire y budget vanishes.

After dividing the integrated budget by $A^2 |B|^s$, the integration measure is
$$
 d\nu=\tfrac p2 |r|^{-s}dr,\qquad r=u/\lambda
$$
on an interval of length two shifted by $-d/\lambda$. Its mass is at most one. We claim the result is at most 0.929 whenever $47.8\le\lambda\le51$.

If zero is outside the interval its mass is at most $2^{p-1}$. Otherwise let $\alpha\in[0,1]$ be the shorter radius. Total mass is $(\alpha^p+(2-\alpha)^p)/2$.

* If $|t|\le0.52$, drop f. Relative to $a_y^s$ the loss from the minimum is at least $c\min(1,|t-1+Cu/B|)^s$. Pair opposite radii through $\alpha$. The sum of the two truncated powers is at least $\min(1,(2|t-1|)^s)\ge0.96$ by subadditivity. Since $0.96c>0.15$, the retained integral is bounded by
$$
 \frac{0.85\alpha^p+(2-\alpha)^p}{2}
 \le\left(\frac{0.85^{4/3}+1}{2}\right)^{3/4}<0.929
$$
by Hölder.
* If $|t|>0.52$, drop the minimum correction. If $\alpha^p<1/4$ the mass alone is less than 0.929. Otherwise set $L=3/2$, $b=a/\lambda$, $k=t^2/\lambda^2$. On $|b+k/r|\ge L$ we lose at least 0.79 of the corresponding mass. If $|b|\ge L$ the same-sign half alone gives mass at least $1/8$. If $|b|<L$, the positive and negative radii up to $k/(L-b)$ and $k/(L+b)$ respectively qualify, truncated at their available radii. If either is truncated, this again provides mass at least $1/8$. Without truncation convexity gives mass at least $(k/L)^p$. Thus in every case the loss exceeds 0.071 since
$$
 0.79\min(1/8,(0.52^2/(51^2 L))^{1/4})>0.071 .
$$
This proves the claim, including the possibility that the effective hopping is cancelled by the exterior. Keeping just the displacement gain without the branching term would miss that case.

### Iteration and energy uniformity

We have proved
$$
 {\mathbb E}|G(x,w)|^s\le0.929 A^2
 \sum_{y\sim x}\sum_{j\sim y,\ j\ne x}{\mathbb E}|G^{xy}(j,w)|^s .
$$
Indeed apply subadditivity to B only after integrating both sites. At distance one use an ordinary one-step expansion at cost A per outgoing edge. To avoid repeated visits to distance one on paths missing w, one may instead stop there using a uniform a priori estimate. Here is an elementary such estimate at real energy. Condition on the exterior of two distinct sites, change their diagonal variables to average and half difference, and fix the difference. The Schur complement becomes a real symmetric two by two matrix plus the average times identity. In its eigenbasis an inverse entry is a sum of two simple poles with coefficients of modulus at most one. Integrate the average on its allowed interval of length at most $2\lambda$ and the difference on $[-\lambda,\lambda]$ with joint density $1/(2\lambda^2)$. This gives at most $4A$ uniformly. Diagonal entries cost A.

Stop the pair expansion at distance zero or one, or discard disconnected branches. Each step deletes its departing site, so a path of length m is self-avoiding and has $m\ge |x-w|_1-1$. The total is bounded by $4A$ times the tail of the walk series with step weight $A\sqrt{0.929}$. This decays exponentially since
$$
 (4\cdot4.712)^4(0.929)^2 < 47.8^3 .
$$
For $\lambda\ge51$ the unmodified one-step estimate suffices since $(4\cdot4.712)^4<51^3$.

The uniform real-axis bound implies the same bound off the real axis by Poisson majorization of the subharmonic fractional power of each finite-volume resolvent entry and Tonelli. To see this directly, apply the Poisson inequality first above height $\epsilon>0$ using decay at infinity. Pass to zero height for each fixed matrix by domination by the sum of the absolute real pole powers from its spectral representation, locally integrable since $s<1$ and integrable against the Poisson kernel at infinity. Reflection covers the lower half-plane. Finite-volume bounds pass to the infinite lattice off the real axis by strong resolvent convergence and Fatou. This is the fractional-moment criterion specified by the question and gives complete localization. No numerical value of the connective constant is assumed beyond the cited rigorous upper bound.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
