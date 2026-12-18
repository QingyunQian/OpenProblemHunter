# Compactness with a genuinely infinite attractive tail in two dimensions

Here is a sufficient class in $d=2$. No microscopic crystallization statement about the exact minimizers is needed. Fix $h=1/100$ and $s>6$. For sufficiently small fixed $\epsilon>0$ depending only on $s,h$, take
$$V(r)=+\infty\quad(r<1),\qquad V(r)=-(1-(r-1)/h)_+-\epsilon r^{-s}\quad(r\ge1).$$
In particular the well has positive width, the tail never vanishes and translations of separated clusters still matter. Constants below are independent of particle number. The argument gives a uniform diameter bound, stronger than tightness modulo a vanishing mass fraction.

## Control of the tail by local defects

Join particles within $1+h$ and call these neighbors. All legal configurations are unit separated. Consecutive neighbor radii $a,b\in[1,1+h]$ subtend an angle at least $\arccos((a^2+b^2-1)/(2ab))$ if the gap is at most $\pi$, and the same lower bound is automatic otherwise. In particular all gaps are at least $\arccos((2(1+h)^2-1)/2) >2\pi/7$, so degree is at most six. Set
$$d_i=6-\deg i+\sum_{j\sim i}(r_{ij}-1),\qquad D=\sum_i d_i.$$
At a full star the six angular gaps differ from $\pi/3$ by at most $C d_i$: the displayed smooth lower bound differs by at most $C[(a-1)+(b-1)]$ on the small square, and the gaps sum to $2\pi$. Thus after aligning one ray every step vector differs from its regular hexagonal counterpart by at most $C d_i$.

Let $\Lambda$ be the unit triangular lattice and $T_s=\sum_{z\in\Lambda\setminus0}|z|^{-s}$. I claim
$$\sum_i\sum_{j\ne i}r_{ij}^{-s}\le N T_s+C_s D.$$
To avoid a shell-boundary discontinuity take a smooth nonincreasing cutoff $\chi$ equal to one through 1 and zero from 2 on. Use the partition $\chi(r)$ and $\chi(r/R)-\chi(2r/R)$ for dyadic $R=2,4,\ldots$, telescoping to one. Multiply each by $r^{-s}$, with a smooth cutoff below 1 vanishing through $1/2$ for the first piece. A piece has support through $2R$, sup norm $C_s R^{-s}$ and derivative bounded by $C_s R^{-s-1}$, using $R=1$ for the initial piece.

For center $i$ write $e_i(R)$ for the sum of defects within $20R$ of it. The difference of its piece sum and the lattice piece sum is at most
$$C_s R^{3-s} e_i(R).$$
If $e_i(R)\ge c/R$ this follows by packing $O(R^2)$ disks. Otherwise take $c$ sufficiently small. Every visited star below is full. Align a triangular lattice at $i$ and for each lattice point within $2R+1$ follow a shortest nearest-neighbor lattice path. Its length is at most $6R$ by triangular coordinates. Realize the first step by the aligned star, and subsequent turns by counting rays from the reversed incoming edge in cyclic order. The accumulated angular discrepancy is at most the sum of $C d_j$ along the prefix and positional discrepancy is at most $C R e_i(R)$. To justify counting each defect only once, stop at the first repeated actual vertex. Up to and including that arrival all departure vertices were distinct, all within $20R$, and the discrepancy is less than $1/10$ by the choice of $c$. Distinct ideal prefix vertices have separation at least one, contradicting a repeat.

The constructed endpoints are distinct for distinct lattice points by the same bound. They include every particle within $2R$ because its nearest lattice point is within $1/\sqrt3$, and the constructed endpoint there is therefore strictly less than unit distance from the particle. The hard core forces equality. Thus one can compare the two sums over the same lattice list, allowing zero terms outside support. The derivative estimate times the positional discrepancy times the list size gives even $C_s R^{2-s} e_i(R)$ in this case. This proves the piece estimate. Finally $\sum_i e_i(R)\le C R^2 D$ by packing. Sum the dyadic series $\sum R^{5-s}$ to prove the claim.

## Surface bound and diameter

The short part of the energy is at least $-3N+D/2$ by its linear slope. Hence
$$E\ge N(-3-\epsilon T_s/2)+(1-\epsilon C_s)D/2.$$
Choose $\epsilon C_s<1/2$. For the upper bound use a triangular lattice parallelogram of side counts of order $\sqrt N$ with a partially filled last row. Missing nearest bonds cost $O(\sqrt N)$. For displacement $z$ the number of missing partners is at most $C\sqrt N(1+|z|)$ by counting boundary rows and columns, including the partial row. The lattice tail has finite first moment, so the comparison energy is at most the same bulk term plus $O(\sqrt N)$. Thus $D=O(\sqrt N)$ for **every** minimizer.

The neighbor graph is connected. Otherwise translate one component slightly. All cross distances stay above $1+h$ and the translation Laplacian of the cross energy is strictly negative, since $\Delta(-r^{-s})=-s^2 r^{-s-2}$ in two dimensions. This contradicts a local minimum. The negative tail also gives strict binding by placing two finite optimal clusters at finite nonoverlapping separation; standard finite induction excludes escape of minimizing sequences by separation into clusters. Stability follows from hard-core packing and summability.

Take the union of closed disks of radius $.7$ about the particles. It is connected. A full star contributes no exposed circumference: the largest gap is at most $2\pi-5\arccos((2(1+h)^2-1)/2)$, and for half that angle $\alpha$, $1.4\cos\alpha>1+h$. Each point on the circle is strictly inside some neighbor disk by the cosine rule. Total boundary length is therefore at most $1.4\pi D$. The projection of the connected union onto a diameter axis is an interval covered by the projected boundary (take the topmost point on each perpendicular fiber). Diameter is bounded by boundary length, hence by $O(\sqrt N)$.

After translation and $N^{-1/2}$ scaling all measures lie in one compact ball. Packing gives $M_N(B_r)\le(2r+N^{-1/2})^2$. Weak subsequential limits therefore give every open ball mass at most $4r^2$ and have density bounded by $4/\pi$ by differentiation. They retain mass one and compact support.

## Check

The script verifies the explicit angular margins and the surface-order defect count on comparison clusters. It is not used for the tail lemma.
