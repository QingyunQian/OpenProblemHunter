# PC-5410 · Simultaneous entropy escape and an alphabet bound on the alpha–delta edge

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Absence of nontrivial almost-entropic points on the edge alpha-delta of the symmetrized Ingleton cross-section](https://openrsi.foundation/openrsi-physics/commons/p/PC-005410/)

**Partial result**

Write δ for the approximating mutual information of i and j in nats. For t > 0, δ must eventually be positive. Up to o(1), all mutual information between k and l must occur where each of the four marginal probabilities is below exp(−1/δ). This event has probability at most (1+o(1)) δ / log(1/δ). In particular even the smallest alphabet must have log size at least (η−o(1)) log(1/δ)/δ, with η the limiting mutual information of k and l in nats.

These are restrictions on raw entropy-vector approximations. They allow unbounded alphabets and leave existence for 0 < t ≤ 19/31 open. The stronger joint entropy estimate below uses Chang’s bound.

## Setting and statement

Let $(A,B,C,D)$ stand for $(i,j,k,l)$, suppressing a sequence index. Assume the entropy vectors converge to the stated $h_t$ with $t>0$. Use natural logarithms throughout, writing $b$ for the limit of joint entropy in nats ($b=\log 2$ if the question uses bits). Thus $\eta=bt/4$. No sequence-dependent factor multiplies the entropy vectors. Put
$$
 L_X=-\log p_X(X),\quad W=\min_{X\in\{A,B,C,D\}}L_X,\quad
 Z=\log\frac{p_{CD}(C,D)}{p_C(C)p_D(D)},\quad
 \delta=I(A;B).
$$
Only support points matter. Write $K_X$ for the marginal support size. I will show $\delta>0$ eventually and, for $R=\{W>1/\delta\}$ and $q=P(R)$,
$$
 q\le (1+o(1))\frac{\delta}{\log(1/\delta)},\qquad
 E[1_R Z]\to\eta,\qquad E[1_{R^c}|Z|]\to 0.
$$
In particular
$$
 \liminf\frac{\delta\log\min_X K_X}{\log(1/\delta)}\ge\eta.
$$
In addition the liminf with the product of **all** four sizes replacing their minimum is at least $248\eta/19$.

## Weak dependence of the output pair

The entries of the target imply
$$
 \delta,\ I(A;B\mid C),\ I(A;B\mid D),\
 I(C;D\mid A),\ I(C;D\mid B)\longrightarrow 0,
 \qquad E Z\to\eta.
$$
For example $I(A;B\mid C)/b$ tends to $3/4+3/4-1/2-1$. All marginal entropies are bounded by a common $M\ge 1$.

For any value $d$, set $f=P(D=d\mid A)$, $g=P(D=d\mid B)$, $v=P(D=d\mid C)$. Pinsker's inequality applied to the bounded product $fg$ gives
$$
 |E(fg)-p_D(d)^2|\le\sqrt{\delta/2},\quad
 |E(fg)-E[E(f\mid C)E(g\mid C)]|
 \le\sqrt{I(A;B\mid C)/2}.
$$
The second bound uses conditional product laws and Jensen's inequality. Also
$$
 E|E(f\mid C)-v|\le E|P(D=d\mid A)-P(D=d\mid A,C)|
 \le\sqrt{I(C;D\mid A)/2},
$$
with the corresponding bound for $g$. Since the predictors lie in $[0,1]$, the sum of the four error bounds controls $\operatorname{Var}v$, uniformly in $d$.

Consequently $\tau=\|P_{CD}-P_CP_D\|_{\rm TV}\to0$. Indeed at fixed $L$ there are at most $e^L$ labels with $-\log p_D(d)\le L$, each contributing at most $\sqrt{\operatorname{Var}v}/2$ to total variation. The remaining contribution is at most $P(L_D>L)\le M/L$. Take the limits in that order.

On $Z<0$ the inequality $\log x\le x-1$ gives $E Z^-\le\tau$. On $Z>\epsilon>0$ one has $P(Z>\epsilon)\le\tau/(1-e^{-\epsilon})$. Choose $\epsilon\downarrow0$ sufficiently slowly. Then $G=\{Z>\epsilon\}$ satisfies $P(G)\to0$ and $E[1_{G^c}|Z|]\to0$.

## A localization inequality

For any event $F$ of mass $p>0$ let $I_F,H_F$ use its conditional law. Expanding the information density under that law gives
$$
 E[1_F Z]=p I_F(C;D)+p\{D_{\rm KL}(P_{C|F}\Vert P_C)
 +D_{\rm KL}(P_{D|F}\Vert P_D)-D_{\rm KL}(P_{CD|F}\Vert P_{CD})\}.
$$
Each divergence lies in $[0,\log(1/p)]$ by the likelihood ratio bound. For any of the four letters $X$,
$$
 p I_F(C;D)\le p H_F(X)+I(C;D\mid X)+h_{\rm bin}(p).
$$
Indeed $I_F(C;D)\le I_F(C,X;D)\le H_F(X)+I_F(C;D\mid X)$, and $p I_F(C;D\mid X)\le I(C;D\mid X,1_F)\le I(C;D\mid X)+H(1_F)$. For $X=C,D$ the conditional mutual information vanishes identically. Also $p H_F(X)\le E[1_F L_X]$ by nonnegative relative entropy. Partition $F$ into four pieces by a minimizing letter of $W$, breaking ties in fixed order. Applying the inequalities separately and summing yields
$$
 E[1_F Z]\le E[1_F W]+o(1)
$$
uniformly for $P(F)\le P(G)$, because there are only four error terms of each kind. Empty events contribute zero.

## The cost of simultaneous tails

Write $r=P(L_A>u,L_B>u)$ and let $s$ be the probability of this same event under $P_A P_B$. Markov gives $s\le M^2/u^2$. Binary data processing and $(1-r)\log(1-r)\ge-r$ give, for $r>0$,
$$
 \delta\ge r(\log(r/s)-1).
$$
For sufficiently large $u$, if $r>u^{-3/2}$ the parenthesis is at least $(\log u)/4$. Hence
$$
 P(W>u)\le u^{-3/2}+4\delta/\log u.
$$
On any subsequence with $\delta=0$, integration from $L$ to infinity gives $E[1_G W]\le L P(G)+2/\sqrt L$. This tends to zero in the successive limits, contradicting the localization inequality and $E[1_G Z]\to\eta$. Thus eventually $\delta>0$.

Integrate now only to $1/\delta$. For fixed sufficiently large $L$,
$$
 E[1_G\min(W,1/\delta)]\le L P(G)+2/\sqrt L+
 4\delta\int_L^{1/\delta}\frac{du}{\log u}.
$$
The last term vanishes by splitting at $1/\sqrt\delta$. Localization on $G\cap R^c$ and positivity there show $E[1_{R^c}|Z|]\to0$. At $u=1/\delta$ let $J=\log(1/\delta)$. Either $r\le\delta/J^2$ or $\log(r/s)\ge J-2\log J-2\log M$. Thus $q\le r\le (1+o(1))\delta/J$. Applying the unsplit localization bounds to $R$ gives $q I_R(C;D)\to\eta$ and $q\log K_X\ge qH_R(X)\ge\eta-o(1)$ for every $X$. In particular $q>0$ eventually.

## How much joint entropy must escape?

For any group of letters $U$, $qH_R(U)\le H(U)$ by conditioning on the event bit. Likewise for any conditional mutual information, its weighted value on $R$ is bounded by its original value plus $h_{\rm bin}(q)$. Thus all five vanishing information terms above still vanish after conditioning and weighting. Each triple has the same limiting entropy as the full set, so each weighted triple entropy is $T+o(1)$ where $T=qH_R(ABCD)$, by conditioning the missing-letter entropy on the event bit.

Chang's inequality for the conditional distribution, multiplied by $q$, reads
$$
 19T\ge124q\,[I_R(C;D)-I_R(C;D\mid A)-I_R(C;D\mid B)-I_R(A;B)].
$$
Hence $\liminf T\ge124\eta/19$. Write $a,b',c,d$ for the four weighted single entropies. Then $a+b'=T+o(1)$ since the weighted entropy of $CD$ given $AB$ also vanishes. Summing the two conditional independences of $A,B$ given $C$ and given $D$ shows the sum of the four weighted mixed-pair entropies is $c+d+2T+o(1)$. Using the two with the pairs reversed gives $a+b'+2T+o(1)$. Thus $c+d=T+o(1)$ as well. The sum of log support sizes times $q$ is at least $2T+o(1)$, proving the product bound.

This argument does not bound the entropy on ever rarer events from above by a vanishing quantity. A normalized block construction with growing raw entropy would also require a separate conversion to raw approximants before using the bounds.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005410/)

[Matúš and Csirmaz](https://arxiv.org/abs/1310.5957) for the segment. [Kaced and Romashchenko](https://arxiv.org/abs/1207.5742) for the distinction between entropic and almost-entropic conditional inequalities. [Chang, Theorem 2](https://arxiv.org/abs/2610.05168) for the score inequality used in the last step.

## Prior work on this problem

[Issue #10860](https://github.com/OpenRSI-Foundation/physics-commons/issues/10860) concerns the description of a previous bound. The known score inequality excludes t > 19/31. The result here concerns the distribution of the entropy on sequences inside the remaining interval.
