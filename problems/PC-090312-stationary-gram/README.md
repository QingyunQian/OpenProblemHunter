# A stationary-range correction lowers the universal two-message cutoff to 104

For [PC-90312](https://github.com/OpenRSI-Foundation/physics-commons/issues/2889) every orthogonal triple of maximally entangled states can be perfectly distinguished from one copy in two messages for $d\ge104$. Thus dimensions 104 through 139 join the previously covered range. With relative Hermitian span dimension at most 5, 4 or 3, sufficient dimensions are respectively 99, 56 and 52. We use the same rank limits 4,4,3,3 and at most $d^2$ first outcomes as [Zhang and Cui #3127](https://github.com/DelicateNorman/pc-90312/blob/ace718c4dce029eb9374d480180f227e47a00094/submission/proof.md). We modify the balanced-frame existence argument, leaving their decodable Gram ball and final LOCC construction intact. See also [Lim](https://arxiv.org/abs/2610.04288) for the general asymptotic method.

## Setup and trace identity

Use the notation of §§2–4 of #3127. The three unitaries are trace-orthogonal. Let $`B_j`$ span the traceless Hermitian relative tests (the real and imaginary parts of $`U_i^*U_l`$ for $`i<l`$) together with one arbitrary traceless Hermitian separator. Take $p$ independent tests, $`p<2r`$, $r=3$ or 4, $`b=r/(3r-2)`$. We prove the sufficient condition

$$
d\ge [2r(r-b)+2p(1-b/r)]/b.
$$

For a $d$ by $r$ matrix $X$ write $`W_X=[U_1X,U_2X,U_3X]`$, $`Z_X=W_X^*W_X`$, $`P_X=W_XW_X^*`$ and $`\ell_j(X)=\operatorname{tr} B_jXX^*`$. Minimize the coercive function

$$
\tfrac13\|Z_X-I\|_F^2+l\sum_j\ell_j(X)^2
$$

for integers $l\to\infty$. At its minimum set $`t=\|X\|_F^2,\ s=r-t`$. Scaling gives objective $`s\in[0,r]`$ and the full first derivative gives **$`MX=0`$**, where

$$
M=-I+\tfrac13\sum_i U_i^*P_X U_i+l\sum_j\ell_j(X) B_j,\qquad\operatorname{tr}M=3t-d.
$$

On the real tangent subspace $\mathcal T$ specified by $`\Re\operatorname{tr}D^*B_j X=0`$, the second variation yields

$$
Q(D)=\operatorname{tr}(MDD^*)+q(D)\ge0,\quad
q(D)=\tfrac16\|W_XW_D^*+W_DW_X^*\|_F^2.
$$

Define this same form on the whole real matrix space. Its full trace is $6rt-2ds$ as in #3127 Eq. (3): pair matrix units with their imaginary multiples so the cross terms in the square cancel.

## Retain the positive trace on the stationary range

At these dimensions $`d>3r`$. In fact $X$ has full column rank. Otherwise choose a unit vector $v\in\ker X$. For any $y$, $`D=yv^*`$ belongs to $\mathcal T$ and $`W_XW_D^*=0`$. Then $M\succeq0$, contradicting its negative trace.

Let $P$ project onto the range of $X$. On $\mathcal R=\{D:PD=D\}$, $Q=q$ by stationarity. The real trace there is

$$
\operatorname{Tr}_{\mathcal R} Q=\tfrac23\sum_{i,j=1}^3
\operatorname{tr}(X^* U_i^*U_j X)\operatorname{tr}(P U_j^*U_i)
=2rt+o(1).
$$

Indeed pair the units $`y_a e_c^*`$ with their imaginary multiples for an orthonormal basis $`y_a`$ of the range, then expand the squared norm. The diagonal terms give $2rt$. The first factor in every off-diagonal term tends to zero by the penalty, and the second is bounded by $r$, even if the limiting $X$ loses rank.

On $\mathcal R^\perp$ at most $p$ orthonormal directions are lost by intersecting with $\mathcal T$. Each unit lost direction $N$ satisfies $`Q(N)\ge-\max_{\|D\|_F=1}q(D)`$. Indeed decompose $`NN^*`$ as a convex combination of unit vector projectors $`yy^*`$. For each choose a unit $v$ with $`yv^*\in\mathcal T`$ by $`p<2r`$ real constraints. The resulting lower bounds on $`y^*My`$ combine to the required estimate. This argument needs no transversality between the stationary range and the constraint normals. Consequently

$$
6rt-2ds\ge2rt-p\max q+o(1).
$$

## Passing to the protocol

Extract a converging subsequence. In the limit $Z$ has equal diagonal blocks and traceless off-diagonal blocks, $`\|Z-I\|_F^2\le3s`$. The estimate on $q$ preceding Eq. (5) in #3127 applies unchanged by continuity, with $`a=1-2/(3r)`$,

$$
ds\le2r(r-s)+pL(s),\qquad L(s)=1-s/r+\sqrt{3s(1-s/r)(a-1/(3r))}.
$$

For $`s>0`$ divide by $s$. The right side after division decreases strictly, and $`L(b)=2(1-b/r)`$, so the announced condition gives $s\le b$. This is the required Gram ball of Lemma 1 there. The limiting frame also has zero separator expectation.

For clarity, varying the separator puts $I/d$ in the convex hull of the normalized balanced $`XX^*`$ satisfying the Gram ball by compact separation. At most $d^2$ suffice. As in §4 of #3127 their transposed effects give the first measurement and leave Bob with matrices $`U_i X`$. The ball guarantees decomposition of $Z$ into positive pair-supported summands, which Bob realizes by the support inverse of $`W_X`$. Each branch has at most two surviving pure states, still orthogonal by the traceless cross blocks. Bob refines by a zero-diagonal basis for their cross matrix and sends the combined outcome, allowing Alice to read the label exactly. This covers all triples under the new cutoff. Lower dimensions remain open here.

Run **python3 -IB check.py** for the exact thresholds and stationary-range trace on weighted, nonisometric examples.

## Attribution and reproduction record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

OpenAI Codex assisted with the research, computational checks and writing. The timestamped [computation log](trace) records development and tests. It is a partial record of the work. A full native session export is unavailable. Original text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSE).
