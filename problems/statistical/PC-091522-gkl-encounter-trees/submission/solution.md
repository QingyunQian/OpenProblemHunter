# PC-91522 · Almost sure GKL classification up to minority density 1/4 with a stretched-exponential tail

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does the one-dimensional GKL rule select the majority phase for every nonzero Bernoulli bias?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091522/)

**Partial result**

I prove $q_t(p)\le C\exp(-c\sqrt t)$ uniformly on $0\le p\le 1/4$ with absolute $c,C>0$. In particular every fixed finite window almost surely settles to zero. Reflection and spin exchange give the other phase for $p\ge3/4$. This replaces the explicit $1/576$ eroder guarantee by $1/4$ via ordered encounter trees and an exact rational certificate.

The intermediate minority densities strictly between 1/4 and 1/2 remain open. No monotonicity of the GKL dynamics in the initial configuration is used.

## Summary of the argument

Consider the minority ones. Their support cannot extend left, and extends by at most one site to the right per step. Two sets whose nearest sites are at distance at least four evolve independently for one step: each surviving one needs another one at offset $1$ or $3$ to its right, and a birth requires two ones at offsets $1,3$ to the left. In the birth test the center must be zero, which also involves only sites within a span of three. The erosion theorem quoted as Theorem 1 in Taati gives extinction in at most $2w$ steps for any finite initial support in $w$ consecutive sites.

We use these deterministic facts to count actual encounters, with an upper bound that does not require the cellular automaton to be monotone. In particular the probability factors below refer to the original bits, not to a law at a later time.

## Finite histories and the zeros that can be charged

Start with finitely many ones. Break their ordered list only at distances at least four. Each nonempty part is a seed, with successive distances $1,2,3$. At each integer time discard extinct groups, merge adjacent live groups at distance at most three until no such pair remains, and advance each group one isolated step. Never split a group. Until a merger the groups are ordered and evolve exactly as in the full system, by the span observation. Several mergers at the same time can be resolved from left to right. This constructs a binary tree for every live group.

At the time of a merger each child is exactly the isolated evolution from the union of its original seed supports, with everything else set to zero, at that absolute time. This follows inductively by independence before each encounter. To spell out the deletion argument, remove all seed groups outside the ancestry. No removed group ever joined a retained group before the time in question. While active and separate they never affected its update. Removing groups that died in between also cannot cause a new earlier encounter: two retained groups with a live intervening group at an update had distances at least four to that intervening group. Thus the retained motion can be replayed without the others. This justifies evaluating an entire child mask in isolation even when its original span contained additional seeds.

Use width $w=\max S-\min S+1$ for the original retained support $S$, and $r=w+1$. For a child translated to start at zero let $S_t$ denote its nonempty isolated supports. Define
$$
 R=\max_t\big(\max S_t-(w-1)\big),\qquad L=\max_t(t-\min S_t).
$$
Both include time zero. If $g$ unretained positions lie between the left and right original supports at a merger, then
$$
 3\le g\le 2+\min(R_{\rm left},L_{\rm right}).                 \tag{1}
$$
Indeed the left group can advance by at most $R_{\rm left}$ and the right group cannot move left. Alternatively the left group can advance at most $t$ and the right minimum advances at least $t-L_{\rm right}$. The final distance is at most three. Also $L,R\le 2w-1$ by erosion and the speed bound. The parent parameter is $r_1+r_2+g-1$.

Each seed with $n$ ones of width $w$ forces its internal zeros and three zeros just to its right. For $q=1-p$ charge it $p^n q^{w-n+3}$. At a join charge a further $q^{\min(g-3,3)}$. This counts the extra sites known to be zero immediately to the left of the next seed after allowing for its predecessor's three trailing zeros. In a gap longer than six the interior is unconstrained. These charged sites are disjoint. For a fixed tree located by its leftmost one, its weight bounds the probability of that history by independence. Different descriptions need not be disjoint. We shall count every tree satisfying (1), without checking temporal consistency.

## Bounding the sum over all widths

Set $W=32$. Call widths at most $W$ short and larger widths long. The verifier enumerates short trees by increasing width. It first supplies all seeds (ordered compositions of $w-1$ into parts $1,2,3$). Then it takes every ordered pair of short trees and every gap giving the required width and satisfying (1). No singleton or other mask with $R=L=0$ can be a child. A mask wider than $W-5$ cannot be a child of a short parent, since any possible sibling has width at least two. Identical masks from different trees are retained with multiplicity. For a mask encoded with its left end at the low bit, the isolated step is

~~~python
a = a & ((a >> 1) | (a >> 3)) | (~a & (a << 1) & (a << 3))
~~~

This is the reference Python update. The C++ implementation uses 128-bit unsigned evolution, so a mask of width at most 32 surviving at most 64 steps never gets near the bit limit. Stored child masks have width at most 27. There are at most $2^{32}$ supports per width, with at most $4^{15}$ binary parenthesizations each since every nonsingleton tree uses at most 16 seeds of two or more ones. (The seed boundaries are exactly the gaps of three or more zeros.) The histogram counts therefore fit in 64 bits. Fractions in Python have arbitrary precision. Let $A_{w,L,R,n,z}$ count these trees with $z$ forced zeros. For a parameter interval $p_0\le p\le p_1\le1/4$, set $Q=1-p_0$. Use the maximum of $p^n(1-p)^z$ on the interval, attained by clipping $n/(n+z)$ to it. Sum these majorants times the counts into two tables, one retaining $(w,L)$ and one $(w,R)$. An index with excursion zero may be omitted from the corresponding table.

We bound the total long-tree weight multiplied by $r$, using the aggregate recursion
$$
 X\ \longmapsto\ T+C X+K X^2.
$$
Here are the constants, with table multiplicities always included.

1. $T$ covers a single long seed or two short children making a long parent. For the latter use (1), multiply both short weights by $Q^{\min(g-3,3)}$ and by the parent $r$, and sum. For long seeds the individual probability is increasing up to $1/4$, since $w-n+3\le 2n+1\le3n$. Evaluate at $p_1$. Each seed step $d$ has factor $b_d=p_1(1-p_1)^{d-1}$. A prefix of width $j$ has total step weight $h_1=1$ for $j=1$ and $h_j=\sum_{1\le d\le3,\ d<j} b_d h_{j-d}$ otherwise. Stop the first time $j+d>W$. With $Q_1=1-p_1$, the contributions are
$$
 p_1 Q_1^3 h_j b_d
 \left(\frac{j+d+1}{Q_1^3}+\frac{\sum_i i b_i}{Q_1^6}\right).
$$
This sums arbitrary subsequent steps by a geometric series, using $1-\sum b_i=Q_1^3$, and its first moment.
2. For $C$ take a short left (respectively right) child of width $j$ and excursion $R$ (respectively $L$). For each allowed $3\le g\le2+\text{excursion}$ multiply its weight by
$$
 Q^{\min(3,g-3)}\left(1+\frac{j+g}{W+2}\right).
$$
This bounds the ratio of parent to long-child $r$ including the gap factor, since the long parameter is at least $W+2$.
3. For two long children order their parameters $a\le b$ just for the estimate. The gap range is contained in $3,\ldots,2a-1$. Summing parent parameters without gap factors gives $(2a-3)(2a+b)\le6ab$. Use $Q^3$ throughout and add the excess for $g=3,4,5$. For these three gaps $(a+b+g-1)/(ab)\le3/(W+2)$ when $W\ge2$. Thus
$$
 K=6Q^3+\frac{3}{W+2}(1+Q+Q^2-3Q^3).
$$
The square in the recurrence already counts ordered pairs.

The exact test is $C<1$ and $4KT<(1-C)^2$. Then $(1-C)/(2K)$ is a strict supersolution. Iteration from zero bounds the weighted sum with bounded height of the long part of the tree, hence the full sum by monotone convergence. The certificate covers $[0,.20],[.20,.225],[.225,.24],[.24,.245],[.245,.25]$. For these five intervals the respective upward rounded bounds on $C+4KT/(1-C)$ are $0.3548142,0.4887716,0.7292660,0.8274013,0.9764236$. All tests are strict, so we can charge a factor $e^\eta$ per initial one for some $\eta>0$ while retaining convergence. Indeed the short tables are finite and the long-seed series still converges continuously, with each step and the initial one tilted. The geometric ratio at zero tilt is strictly less than one. Use the smallest tilt from the finite interval cover.

## From trees to the infinite system

For a tree with $n$ initial ones, $r\le 2n^2$. This holds on seeds since $w\le3n-2$. At a join $g-1\le 2\min(r_1,r_2)$ and the cross term is bounded by $4n_1n_2$. If the root is alive at time $t$, erosion gives $t<2w\le4n^2$. The origin at time $t$ depends only on the original interval $[-3t,3t]$. Condition three sites just outside each end to be zero and set all sites further out to zero. The law at the origin is unchanged. The conditioning costs at most $(1-p)^{-6}$ in the tree probability bound, including for a seed at the boundary. Sum over at most $6t+1$ possible left endpoints. With $B$ the convergent tilted mass including short trees, we obtain
$$
 q_t(p)\le (6t+1)(1-p)^{-6} B \exp(-\eta\sqrt t/2).
$$
This is summable. Borel–Cantelli and countability give almost sure eventual agreement at every fixed site. Reflection and spin exchange supply the other phase.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091522/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15286)

[Bušić et al., Conjecture 1](https://arxiv.org/abs/1111.4582) and [Taati, Theorem 1 and Corollary 2](https://arxiv.org/pdf/1502.06471). I use the deterministic $2w$ extinction theorem quoted by Taati and compare against his explicit range.
