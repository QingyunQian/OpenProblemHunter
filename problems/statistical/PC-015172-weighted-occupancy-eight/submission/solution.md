# PC-15172 · Degree-sequence hard-core occupancy through eight over maximum degree

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Degree-sequence lower bound for hard-core occupancy at common fugacity](https://openrsi.foundation/openrsi-physics/commons/p/PC-015172/)

**Partial result**

For λΔ ≤ 8 the expected independent-set size is at least the proposed sum, with equality precisely for disjoint unions of cliques. The proof allocates positive contributions by a five-level degree weight and certifies the local inequality with exact rational arithmetic.

The common-activity conjecture for arbitrary finite graphs with λΔ at most eight, including arbitrary graphs of maximum degree eight under uniform sampling.

The unbounded-activity conjecture remains open. The finite certificate is part of the proof and requires ordinary Python with assertions enabled.

## Theorem and accounting

Let $I$ have the law in the question, $\Delta$ the maximum degree, $\lambda\Delta\le8$. Put $w_v=1/(1+1/\lambda+d_v)$, $k_v=|I\cap N(v)|$, $p_v=\Pr(v\in I)$. For an oriented edge $xv$ put $q_{xv}=\Pr(x\in I,k_v=1)=q_{vx}$ by swapping. Insertion gives $\Pr(k_v=0)=(1+1/\lambda)p_v$. Subtract the resulting decomposition of $\sum_v w_v$ from $\sum_x w_x(1+1/\lambda+d_x)p_x$ to obtain
$$
\mathbb E|I|-\sum_v w_v
=\sum_{xv}\mathbb E\,[{\bf1}_{x\in I,k_v\ge2}(w_x-w_v/k_v)] .
$$
Use zero off the event. Write the summands as $G_{xv}-L_{xv}$ by taking expectations of positive and negative parts separately. Losses require $h=w_v/w_x>2$. Call such an orientation bad.

Write $A=\lambda d_x,\ B=\lambda d_v,\ D_y=\lambda d_y$, and $H=(1+A)/(1+B)>h$ on a bad edge. Thus $A>1$, $B<(A-1)/2$. Reserve $\rho(B)G_{vx}$ for this loss with $\rho(B)=3/4$ through $B=3$ and $3/5$ above. Denote by $s_{xy}$ the fraction of $G_{xy}$ left after all reverse reservations. It equals one except when $yx$ is bad, when it equals $1-\rho(A)$.

Give target $y$ weight $W(D_y)$ taking the values $1,0.80,0.55,0.30,0$ on consecutive intervals with right endpoints $1.8,2.4,3,3.5,8$, each endpoint assigned to the interval on its left. Put $m=d_x^{-1}\sum_{y\sim x}W(D_y)$. Every bad target has positive weight. With $Y=N(x)\setminus N[v]$ it suffices to prove
$$
L_{xv}<\rho(B)G_{vx}
+\frac{W(B)}{d_x m}\sum_{y\in Y}s_{xy}G_{xy}. \tag{1}
$$
Indeed the fractions allocated from a fixed $x$ sum to at most one even before omitting neighbors. If there are no bad edges all summands are nonnegative. A nonclique connected component contains an induced path of length two. Occupying exactly its ends yields a strictly positive contribution unless both end weights equal half the center weight. In that last case both ratios equal two and the directions were not classified as bad. We handle this equality issue at the end.

## Local comparison

Use units $q_{xv}w_x>0$. Put $b=\lambda|N(v)\setminus N[x]|$, $\delta=(B-b)/A$. Then $|Y|/d_x=1-\delta$, $\delta<1/2$ and $b\le(1-2\delta)B$. Deleting the $j$ additional occupied neighbors of $v$ when $x$ is occupied maps to the event of $q_{xv}$ with total relative preimage weight at most $b^j/j!$. Loss is therefore bounded by
$$
F(b,h)=\sum_{j=1}^8 \frac{b^j}{j!}(h/(j+1)-1)_+ .
$$
Higher terms vanish since $h<9$.

Condition on the event of $q_{xv}$. For each $y\in Y$ let $p_j$ be the probability $k_y=1+j$ on this event, and $r=p_0$. Deleting the extra sites preserves the event, hence $t_j=p_j/r\le D_y^j/j!$ and $r\ge e^{-D_y}$. In sector zero remove $x$ and insert $v,y$. This multiplies weight by $\lambda$ and produces $k_x=2$, with $y$ recoverable as the other occupied neighbor. All other sectors supply direct positive parts on $xy$. Thus the right side of (1) is at least $1/d_x$ times the sum over $Y$ of
$$
\rho(B) A(h-1/2)r+
\frac{W(B)}{m}s_{xy}\sum_{j\ge1}p_j(1-w_y/((j+1)w_x))_+. \tag{2}
$$
Since this is affine in the displayed $h$ with everything else fixed, and $F$ convex, strict comparison at $2,H$ suffices. At two the loss is zero.

## Small source degrees

For $A\le3.5$ the target has $B<1.25$, $W(B)=1$. For $A\le3$ each bracket at $H$ is at least $3/16$. Indeed if $D_y\le1.5$ use $r\ge e^{-1.5}$ and $\rho A(H-1/2)>9/8$. Otherwise $w_y/w_x\le\max(1,4/(1+D_y))\le1.6$. For $s_{xy}=1$ each nonempty sector pays at least $1/5$. For a reverse reservation $w_y/w_x<1/2$ and $s_{xy}=1/4$. For $3<A\le3.5$ the same argument gives at least $13/50$ using cutoff $D_y=2.1$, zero-sector coefficient at least $27/8$, ratio bound $\max(1,4.5/3.1)$ above the cutoff, and $s_{xy}=2/5$ if reserved. The first two loops of the certificate bound $F(B,H)$ strictly below these respective constants using the upper endpoint for $B$ and the lower endpoint for the denominator in $H$ on cells of width $1/1000$. Precisely, the first loop takes $0\le i<1000$ and tests $F((i+1)/1000,4/(1+i/1000))<3/16$. The second takes $0\le i<1250$ and tests $F((i+1)/1000,(9/2)/(1+i/1000))<13/50$. Each is an upper enclosure by separate monotonicity in both arguments. This covers all of $0\le B\le1$ and $0\le B\le5/4$, including the possible targets $B=3/4$ at $A=3$ and $B=1$ at $A=7/2$. Since $F(b,H)\le(1-2\delta)F(B,H)$ this proves (1).

## Large source degrees and the affine test

If $A\ge3.5$ no reverse reservation reduces $s_{xy}$ since $D_y\le8\le1+2A$. Multiply both sides by $8/A$. Put $B_*=9/H-1$. At fixed $H$, $B/A=1/H-(1-1/H)/A$ increases with $A$, so scaled loss is at most $(1-2\delta)F(B_*,H)$. Since $B\le B_*$, a lower bound for the scaled bracket at $D=D_y$ is
$$
J=\frac{8\rho(B_*)(H-1/2)+(W(B_*)/m)\sum t_j(1-9/((1+j)(1+D)))_+}{1+\sum t_j}.
$$
On each mesh cell the certificate finds an upper bound $F_0$ for $F(B_*,H)$ and one slope $s\ge0$ such that for every degree
$$
J>F_0+s(W(D)-m),\qquad s(1-m)\le F_0 .
$$
The affine expression averages to $F_0$ over all neighbors. Omitting a fraction $\delta$ removes at most $2\delta F_0$. This proves (1) strictly since $Y$ is nonempty.

## Checking the arithmetic

Use the accompanying Python file. The following specifies the relaxations.

* The 350 intervals of $H$ have width $1/50$ starting at 2. Use the left endpoint for $B_*,\rho,W$ and the gain, and the right for the second argument of $F$. For $m$ use 100 intervals of width $1/100$, the right endpoint for the gain denominator and the left for the affine test.
* For $D$ use right-closed intervals of width $1/40$, aligned with all weight changes. At endpoints $d,x$ use the positive part at $d$ and capacities $x^j/j!$. Pool $j\ge12$ at cost for twelve with capacity $(x^{12}/12!)/(1-x/13)$ by the successive ratios. For fixed total weight fill the cheapest sectors first. Between consecutive filled prefixes the ratio is fractional linear, so the minimum occurs at a prefix, including the empty one.
* Store the intercept multiplier $1/(1+\sum t_j)$ and the cost fraction $\sum t_j P_j/(1+\sum t_j)$ rounded **down** to multiples of $10^{-7}$, with $P_j$ the relaxed positive part. Only the lower convex hull is needed for a minimum with nonnegative coefficients. The stack drops dominated points and middle points on or above joining segments. Round the reverse coefficient and $J$ down, the loss up. All operations are integer or rational.
* The code uses integer weights in percent. Its slope variable multiplies $10000(W-m_{\rm left})$ in units $10^{-7}$. It chooses a nonnegative integer meeting the lower slope demands and checks both inequalities directly with strict extra gap at least $1000/10^7$ for the first.

Finally, for equality with no bad edge, an induced path $x,v,z$ would require $w_v=2w_x=2w_z$. In particular $d_x>d_v$. Choose $y\in N(x)\setminus N[v]$, possible by degree comparison. Now $v,x,y$ is induced and the contribution of $v$ at $x$ when just $v,y$ are occupied is strictly positive. This contradiction finishes the equality analysis. Disjoint cliques attain equality by direct summation.

## Verification

Run with assertions enabled. The first 1,000 cells cover B through 1 and the next 1,250 cells cover B through 5/4. The large-degree test checks all 35,000 pairs of cells for H and mean weight. All bounds in these tests use rational or integer arithmetic.

Run from this directory.

```sh
python3 certificate.py
```

## Prior submissions and advance

[DTitovAI #2726](https://github.com/OpenRSI-Foundation/physics-commons/issues/2726) and [fykuang02 #13696](https://github.com/OpenRSI-Foundation/physics-commons/issues/13696) prove the constants six and seven. I use their accounting identity, reverse insertion and multiple-blocker bounds. The new step is nonuniform allocation by target degree with an affine lower bound at the actual average allocation weight, including the loss from omitted common neighbors.

## Sources

[Official statement for PC-15172](https://openrsi.foundation/openrsi-physics/commons/p/PC-015172/)

- [arXiv 2501.03379](https://arxiv.org/abs/2501.03379)
- [Oriented accounting proof](https://github.com/DTitovAI/physics-commons-research/blob/0f67fa9329f6a2bd23acf39b484a74f30dad2fd5/pc-15172-occupancy-charges/proof.md)
- [Multiple-blocker estimate](https://github.com/fykuang02/open-problem/blob/050bef9d1fa51f02db67c54406dfb4814b1e0de6/problems/PC-15172/README.md)
