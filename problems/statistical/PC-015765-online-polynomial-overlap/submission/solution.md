# PC-15765 · Normalized low-degree scores miss almost every vertex of a greedy independent set

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Low-degree polynomials below the greedy value: independent sets of size 0.9 log2 n in G(n,1/2)](https://openrsi.foundation/openrsi-physics/commons/p/PC-015765/)

**Partial result**

For degree D with E‖f‖² = O(log n), the expected number of vertices in common between the score-one threshold set and a greedy output is O(log n ((D+1)/log² n)^(1/6)). This remains true for a class of nonanticipating online policies. In particular a successful normalized subquadratic-degree algorithm would have to find an almost entirely different set.

The vertex order and shared independent random seed can be fixed before seeing the graph. The scan may inspect all previously exposed edges. Adaptive order is outside this theorem. No high-probability success or lower bound on the size of the polynomial output is required for the overlap bound.

## A below-greedy approximation obstruction

Write $h=\log_2 n$ and $G\sim G(n,1/2)$. Let $S(G)$ be ordinary greedy scanning in any graph-independent order, optionally stopped after a prescribed number of selections. Take any degree-$D$ vector of scores $f$ with $\mathbb E\|f\|_2^2\le C h$. Randomness can be shared between the order and the scores. Then
$$
\mathbb E|\{i:f_i(G)\ge1\}\cap S(G)|
\ \le\ C' h\left(\frac{D+1}{h^2}\right)^{1/6}. \tag{1}
$$
In particular for $D=o(h^2)$, with probability $1-o(1)$ at most $o(h)$ greedy vertices survive the cutoff. The conclusion applies simultaneously to any fixed finite family of such scans. Wein's deletion and failure rules cannot increase the overlap, for any $\eta$ and failure probability. If a repair may **add** $bh$ vertices, the resulting upper bound in probability is $bh+o(h)$ (also for a score cutoff of $1/2$, by doubling $f$).

Thus for a $0.9h$ target with Wein rounding one cannot simply find a positive fraction of the vertices of a greedy run, even without trying to reproduce their order. For perspective, greedy reaches $\lceil0.9h\rceil$ w.h.p. since the expected number of arrivals needed in an infinite scan is $\sum_{i<\lceil0.9h\rceil}2^i=o(n)$.

### Scans with rejections

The same theorem holds, with a constant depending on $q>0$, under the following conditions. Fix all auxiliary randomness in advance. At each arrival a rule may use all exposed edges (both endpoints arrived), and decisions are irrevocable. A selected vertex must be compatible with all earlier selections. Given each past history before seeing the new row, the rule either makes no selection on this row for any realization, or has probability at least $q$ of selecting conditional on compatibility, under the fresh fair row. Thus it may apply extra tests even to edges going to rejected vertices. The hypothesis is imposed for each fixed auxiliary seed. Allowing history-dependent inactive steps includes stopping.

### Two noisy scans

Make $G'$ by independently resampling each edge with probability $p\in(0,1]$. Use the same seed and order. I claim
$$
\mathbb E |S(G)\cap S(G')| \le C_q p^{-1/2}. \tag{2}
$$
Before an arrival let $m$ be the number common so far and $a,b$ the two exclusive counts. Write $d=a+b$. The union grows by one whenever either selection occurs. Call such a step a jump. A single-sided jump increases $d$ by one and a double jump increases $m$ by one. Neither decreases.

Condition on the two pasts. Given even the first entire new row and its acceptance, compatibility of the second row with the $m$ shared vertices has probability $(1-p/2)^m$. Thus
$$
P(\text{double})\le (1-p/2)^m P(\text{jump}).
$$
This pointwise conditional inequality also holds at the next jump, with termination counted as no double, by summing over all intervening histories without jumps. From the first entrance into any given $d$, the chance of at least $\ell$ doubles before leaving it is at most
$$
\prod_{i=0}^{\ell-1}(1-p/2)^i\le e^{-p\ell(\ell-1)/4}.
$$
The expected contribution of one $d$ is therefore $O(p^{-1/2})$.

To sum over $d$, use also the unconditional-on-the-new-rows bound
$$
P(\text{double})\le 2^{-m-a-b}(1-p/2)^m .
$$
The $m$ common coordinates each require two absent edges and each exclusive coordinate requires one. If both scans are active the jump probability is at least $q\,2^{-m-\min(a,b)}$, by considering the easier scan. If either is inactive doubles are impossible. Hence the double-to-jump probability ratio is at most $r_d=q^{-1}2^{-d/2}$. For $d$ with $r_d\le1/2$, summing over successive jumps at that $d$ bounds the expected number of doubles by $2r_d$. All other $d$ are bounded in number in terms of $q$. This proves (2), including finite scans with stopping. The proof needs no positive lower bound on the unconditional selection probability.

### From overlap to polynomial degree

Let $I$ be the indicator vector of $S$. Its expected squared norm is $O(h)$, since it is an independent set and $\Pr(\alpha(G)\ge s)\le\binom ns2^{-\binom s2}$ gives a summable tail beyond $\lceil3h\rceil$. For $0<p\le1$ let $T$ denote the edge noise operator of resampling rate $p$, keeping the seed fixed. By self-adjointness and composition, or by using two conditionally independent noisy replicas,
$$
\mathbb E\|TI\|^2=\mathbb E |S(G)\cap S(G^{(2p-p^2)})|\le C_q p^{-1/2}.
$$
The Fourier basis on independent fair edges gives
$$
\mathbb E\|f(G)-f(G')\|^2\le 2pD\,\mathbb E\|f(G)\|^2
$$
since level $s$ has noise multiplier $(1-p)^s$ and multilinearization never increases degree. Both inequalities integrate over arbitrary allowed seeds.

The expected overlap is bounded by $\mathbb E\langle |f(G)|,I(G)\rangle$ with coordinatewise absolute values. Replace the scores by $|f(G')|$, at cost $O_C(h\sqrt{pD})$ by the Lipschitz inequality for absolute value and Cauchy–Schwarz. The resulting term is $\mathbb E\langle |f(G)|,TI(G)\rangle\le O_{C,q}(\sqrt h\,p^{-1/4})$. No degree assertion about absolute values or threshold functions is used. Choose $p=h^{-2/3}(D+1)^{-2/3}$ to obtain (1).

This proves a necessary degree of order $h^2$ for nonvanishing overlap on the $h$ scale. It does not exclude polynomials that select independent sets essentially disjoint from every prescribed scan. The unrestricted AIM conjecture remains open here.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015765/)

[Official PC-015765](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/788.json) · [Wein, Definitions 1.1–1.2 and Theorem 1.9](https://arxiv.org/pdf/2010.06563) · [Huang and Sellke](https://arxiv.org/abs/2501.06427) · [Online hardness](https://arxiv.org/abs/2504.11450) · [Dense hypergraph problem discussion](https://arxiv.org/abs/2605.05618)

## Prior work on this problem

Wein and Huang–Sellke give hardness results above greedy. The AIM conjecture asks about smaller sets. The estimate here works below the target size, but concerns overlap with online outputs. It uses a two-copy bound for the scan, without a forbidden overlap interval for independent sets themselves. The issue search found a wording challenge and no matching solution.
