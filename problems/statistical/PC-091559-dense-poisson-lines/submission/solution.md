# PC-91559 · The dense-line threshold converges to the planar Poisson disk threshold

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does the critical point density on increasingly dense isotropic Poisson lines approach the planar disk threshold?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091559/)

**Full solution**

Yes. I prove $\lim_{\mu\to\infty}\mu\lambda_c(\mu)=\rho_c$. A coupling to planar Poisson disks holds with exponentially small error on polynomially growing windows. It tolerates both a bounded number of extra lines and a small loss of directions. These two uniformities let the dependent annulus estimates start on the correct sides of the planar threshold.

The proof uses fixed distances from criticality and does not provide critical-window asymptotics. The prescribed-line and angular-deletion methods are due to Hirsch and Jahnel. The new input is a quantitative comparison at a growing initial scale, preserving the planar threshold under both kinds of perturbation.

## 1. A growing-window comparison

Fix $\rho>0$ different from $\rho_c$, and put $\lambda=\rho/\mu$. The two cases use the same scale sequence
$$
 R_0=\mu^8,\qquad R_{n+1}=R_n^5.
$$
For $x\in\mathbb R^2$ and $R\ge 2$, a crossing is a continuous path from the circle of radius $R$ about $x$ to the circle of radius $8R$ in the closed annulus. Below criticality use paths in the occupied union of open disks, and above criticality paths in its complement. These are local events, determined by centers in $B(x,9R)$. Bounded windows involve only finitely many disks almost surely.

Two perturbations of the line process will be needed, separately.

* For $\rho<\rho_c$, allow at most 1173 arbitrary extra deterministic lines carrying independent rate-$\lambda$ point processes.
* For $\rho>\rho_c$, allow deletion of a measurable set of normal directions of angular measure at most $\epsilon$, with no renormalization of the remaining line intensity.

Uniformly over these perturbations and $x$, the relevant crossing probability at $R_0$ is at most $R_0^{-6}$ for sufficiently large $\mu$, taking $\epsilon$ small enough in the second case. Here is the proof.

Choose a partition into half-open squares of fixed diameter $b>0$ and a fixed $\delta>0$ small enough that
$$
 \rho(1+\delta)(1+2b)^2<\rho_c
$$
in the first case, or $\rho(1-\delta)(1-2b)^2>\rho_c$ in the second, with $2b<1$ and $\epsilon/\pi<\delta/2$. For any cell $Q$ the total line length from the random process has mean $\mu|Q|$ times the retained angular fraction, by integrating chord length in the normal offset. Its deviation by $\delta\mu|Q|/2$ in either direction costs at most $2e^{-c\mu}$, uniformly in the retained directions. Indeed the centered log moment generating function at $|t|\le1$ is bounded by $C_b\mu t^2$ by the Poisson exponential formula, since each chord has length at most $b$. The deterministic lines add at most $1173b$. Thus except for probability $O_b(R_0^2e^{-c\mu})$, **every** cell intersecting $B(x,10R_0)$ has conditional point mean at most $\rho(1+\delta)|Q|$ in the first case or at least $\rho(1-\delta)|Q|$ in the second.

Conditionally on the lines the cell counts are independent Poisson variables, including for prescribed lines. Use independent common quantiles to couple their counts with the ordinary homogeneous planar Poisson process of intensity $\rho(1\pm\delta)$. Within each cell sample positions according to the respective laws. On the good event every Cox point in the first case has a planar point at distance at most $b$. In the second case every planar point has a Cox point that close. Consequently the annulus path gives a planar occupied path at radius $1+b$ or a planar vacant path at radius $1-b$, respectively. The comparison is only needed in the annulus, so cells outside the window do not matter.

To reduce to the standard one-arm estimates, take an additional net of mesh diameter less than $b/2$ at the starting circle. Join the start to the nearest net point by a segment. Enlarging the planar occupied disks to radius $1+2b$, or shrinking them to $1-2b$ for vacant paths, makes the respective extended path valid even with the opposite convention for disk boundaries. The planar one-arm bounds cited above, with the indicated strict intensity margins and spatial scaling, give $O_b(R_0^2 e^{-c' R_0})$ after a union bound. Together the errors prove the initial assertion. This comparison on polynomial windows is stronger than convergence on fixed windows.

## 2. Crossing geometry and the supercritical side

I give the induction explicitly, adapting the two methods of Hirsch and Jahnel. Write $R=R_n$, $M=R^4$. Around a proposed large crossing center put 21 concentric circles at equally spaced radii from $2MR$ to $7MR$. On each circle place a uniform net with arc spacing between $R/4$ and $R/2$. A large crossing forces a small crossing at a net point on each circle. Indeed it comes within $R/2$ of the net point and subsequently gets farther than $8R$. Pick any such tuple. The 21 observation disks of radius $9R$ have pairwise separation of order at least $MR$, and each circle has $O(M)$ candidates.

In the supercritical problem delete all directions that could give a line meeting two observation disks. The total deleted angle for the tuple is at most $C/M$, since for centers at distance $d$ the normal must have projection at most $18R/d$ onto their unit displacement. This deletion increases vacant events and makes the restrictions independent. At level $n$ allow a total deleted angle $\epsilon_n=\sum_{j\ge n}C/R_j^4$, with $C$ fixed sufficiently large. Then $\epsilon_0<\epsilon$ for large $\mu$. At level $n+1$ the additional deletion is within the level $n$ allowance. Hence the uniform induction bound $R^{-6}$ for vacant crossings gives at the next scale
$$
 (C' M R^{-6})^{21}=O(R^{-42})\le(R^5)^{-6}.
$$

## 3. The subcritical side

Here deletion would go in the wrong direction. Let $F_n(s)$ be the supremum of the occupied crossing probability over centers and at most $s$ prescribed extra lines. Set
$$
 g(s)=6-s/200\quad(0\le s\le1173),\qquad g(s)=0\quad(s>1173).
$$
We prove $F_n(s)\le R_n^{-g(s)}$. Section 1 starts this induction. The largest drop in one step is $27/200$.

For a fixed tuple of observation disks, condition on the random lines meeting at least two disks. Their count $H$ is Poisson of mean at most $C\mu R^2/(MR)=C\mu R^{-3}$ by the angular estimate and offset width $18R$. The remaining lines belonging to individual windows are independent. Conditional on the shared lines, their point processes restricted to disjoint windows are also independent, as are the restrictions on the deterministic lines. For each window we may complete its exclusive random lines to a full independent line process when bounding its conditional probability from above. If $s_i$ prescribed lines hit disk $i$, the induction bound for the joint event is therefore at most
$$
 \mathbb E\left[R^{21(27/200)H}\right]\prod_i R^{-g(s_i)}
 \le \exp(C\mu R^{-33/200})\prod_i R^{-g(s_i)}.
$$
The exponential is uniformly bounded because $R\ge\mu^8$.

We still need the sum over tuples with $s\le1173$ prescribed lines. Call a line near tangent to circle $i$ if its distance from the common center differs from that radius by less than $MR/10$. Since consecutive radii differ by $MR/4$, each line is near tangent at most once. Write $t_i$ for these counts, so $\sum t_i\le s$. A strip of width $18R$ around any line meets at most $O(\sqrt M)$ net points on a circle. For a line outside the near-tangent set this improves to $O(1)$. Indeed the normal coordinate along the circle is a cosine times its radius. The inverse image of an interval of width $O(1/M)$ in cosine has angular length $O(1/\sqrt M)$, improving to $O(1/M)$ away from its two extrema.

For $g=g(s)$, the sum of $R^{-g(s_i)}$ over the $i$-th net is bounded by a constant times
$$
 M R^{-6}+\sqrt M R^{-g(t_i)}+R^{-g}.
$$
The three terms handle no prescribed lines, only near-tangent lines, and at least one other line. Constants absorb the fixed cap on $s$. The exponent of this bound is at most
$$
 f(t_i)=\max(-2,-4+t_i/200,-g)
$$
up to a constant factor. By convexity on $[0,s]$ and $\sum t_i\le s$, the sum of the 21 exponents is at most
$$
 20 f(0)+f(s)=-20\min(2,g)-\min(2,g-2)
              \le -5g-4/25 .
$$
This also holds at $s=0$. For the last inequality the slack is concave on $[27/200,6]$, so its minimum is at an endpoint. The tuple sum thus costs at most $C R^{-5g-4/25}$, enough to close the induction for large $\mu$. For $s>1173$ the bound is automatic.

## 4. From annuli to the threshold

In the subcritical case, an unbounded occupied component meeting a fixed bounded ball would force crossings at every sufficiently large scale about the origin. Their probabilities tend to zero. Exhaustion rules out percolation.

In the supercritical case, consider rectangles of bounded aspect ratio with both side lengths between $D$ and $4D$, at dyadic $D$. Choose $n$ such that $16R_n\le D<16R_{n+1}$. A vacant crossing between a specified pair of opposite sides forces an annular vacant crossing at scale $R_n$ about some point of a fixed $R_n/2$-net on its starting side. The probability is at most
$$
 C(D/R_n)R_n^{-6}\le C' R_n^{-2}.
$$
There are only $O(\log R_n)$ dyadic sizes in this range, so these probabilities are summable. The elementary planar rectangle crossing alternative gives an occupied crossing in the perpendicular direction if this vacant crossing fails. Here one may use the ordinary rectangle separation lemma for relatively open occupied sets and their closed complements. A connected separator in the complement is path-connected within its component since the window has only finitely many disks and its complement is semialgebraic.

For an explicit chain, take horizontal occupied crossings of $[0,4D]\times[0,D]$ and vertical occupied crossings of $[D,2D]\times[0,2D]$. The latter intersect both the horizontal crossing at $D$ and that at $2D$ by planar separation. Almost surely these crossings exist at all sufficiently large dyadic sizes by the summable bounds. They form an unbounded occupied component.

Thus each fixed $\rho<\rho_c$ gives nonpercolation and each fixed $\rho>\rho_c$ percolation at $\lambda=\rho/\mu$ for all sufficiently large $\mu$. Monotonicity and squeezing prove the limit.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091559/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15706)

C. Hirsch and B. Jahnel, [A nontrivial phase transition for isotropic Poisson line Cox percolation](https://arxiv.org/pdf/2612.13031), §§3–4 and the dense-line question in §5.4. I adapt their multiscale arguments directly to continuum paths. I use the exponential one-arm estimates at fixed radii from H. Duminil-Copin, A. Raoufi and V. Tassion, [Subcritical phase of d-dimensional Poisson–Boolean percolation and its vacant set](https://arxiv.org/abs/1805.00695), and D. Ahlberg, V. Tassion and A. Teixeira, [Sharpness of the phase transition for continuum percolation in the plane](https://arxiv.org/pdf/1605.05926), Theorem 1.2(ii).
