# PC-91532 · Equality of stationary count and remixing exponents on the line

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Do stationary particle fluctuations and remixing have the same exponent in one-dimensional activated random walk?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091532/)

**Full solution**

For every fixed sleep rate $\lambda>0$ the two exponents are equal. They also equal the least concentration exponent with arbitrary deterministic recentering. On each strictly larger power scale the stationary counts have uniform exponential tails and the mean conditional total variation decays at least stretched exponentially.

The proof uses finite-scale estimates of the pinned ARW-Critical manuscript cited in the proposal. The new converse removes the loss from conditioning the sampler on all left arrows. No value for the common exponent or equality with an avalanche exponent is assumed or claimed.

## Result and plan

Fix $\lambda>0$. Write $N_m$ for the particle count in a standalone stationary interval of length $m$. I use an auxiliary exponent
$$
 \delta_*=\inf\{a\ge0:\ \exists\,z_m\in\mathbb R,\quad
                     \Pr(|N_m-z_m|>m^a)\longrightarrow0\}.
$$
I prove
$$
                   \delta_*=\alpha=\gamma .
$$
In particular, arbitrary deterministic recentering does not improve the power. The exponent need not be evaluated to prove this equality.

Here is the main step. I use the **signed response scale** $d_m$ of the pinned manuscript [H] below. I prove that for every $a>\delta_*$ it satisfies $d_m=O_a(m^a)$. This is a converse to the passage from balanced-source bounds to count bounds in [H]. Two points matter. A sampler with all distinguished arrows pointing left can lose a factor $m+1$ by conditioning, which would destroy a mere convergence in probability. I couple it instead through a *short end interval*. Also, the count initially controls only the **sum** of two responses. Gluing first into a longer interval removes any deterministic offset. Subdividing then controls the two responses separately.

## 1. Inputs from the signed stack representation

I use [H], *Sublinear number variance for stationary activated random walk on the line*, at the exact revision cited in the problem. The citations here include the equation and lemma labels in the linked TeX file for unambiguous identification. In particular I use the finite-scale estimates of that work, not a conjectured scaling limit.

Use two-sided independent direction and bit stacks, with fair directions and bit probability $\lambda/(1+\lambda)$. At a signed departure count $y_i$, count directions with indices $1,\ldots,y_i$ for $y_i\ge0$ and subtract those with indices $y_i+1,\ldots,0$ otherwise. Write $L_i,R_i$ for these left and right counts. Given integer exterior inputs $(a,c)$, set $R_0=a,L_{m+1}=c$. Use the least solution in arrival counts
$$
 z_i=h_i+R_{i-1}+L_{i+1},\qquad y_i=z_i-b_i(z_i).
$$
Here $b_i$ is the bit stack and the balanced source is
$h_i=\lfloor i\rho+\theta\rfloor-\lfloor(i-1)\rho+\theta\rfloor$, $0\le\theta<1$. A subinterval again has this form. So does a reversal: use the fractional part of $-m\rho-\theta$ with a sufficiently small negative perturbation modulo one, by writing a reversed prefix as a difference of ceilings. The $\rho$ used in [H] is the density in the question, by its introduction.

The left law fixes every index-zero direction to the left. The tree law fixes them to the left up to a uniform cut $l\in\{0,\ldots,m\}$ and to the right thereafter. Everything else retains the original independent law. Under the tree law at zero exterior inputs, for **each** deterministic balanced word, the terminal bits have distribution $\pi_m$. These are [H, §3, `sam:least`, `sam:map`]. Counts of outgoing jumps are nondecreasing in the inputs. On adjoining intervals the restrictions are the local least solutions at the actual inputs: replacing a restriction by a smaller solution would give a smaller global supersolution. Write
$$
 F=a-L_1,\quad G=c-R_m,\quad U=F-\frac{a-c}{m+1},\quad V=G-\frac{c-a}{m+1},
 \quad M=U+V=F+G=\sum_i(b_i(z_i)-h_i),\quad E=\max(|U|,|V|).
$$
Use subscripts for interval lengths. Let $d_m$ be the supremum over phases of the exponential norm of $E_m(0,0)$ under the left law. This norm is $\inf\{d>0:\mathbb E e^{E/d}\le2\}$.

Here are the scale facts used from [H, §5].

1. By `critical:th:crit`, $d_m=O(m^b)$ for every $b>1/2$. If $d_m=O(m^b)$ for some $0<b<1/2$, then at any $b<b'<1/2$ the stationary count on every length $m$ subinterval in any finite host has exponential tails about $\rho m$ in units $m^{b'}$, uniformly. We will also use [H, §1, `intro:fluct`] for the existence of some such count bound with exponent $<1/2$.
2. Take an envelope $Q_m\ge d_m$ with
$$
 (j/m)^B\le Q_j/Q_m\le(j/m)^b\quad(1\le j\le m),\qquad 0<b\le B<1,\qquad D_m=(m+1)Q_m .
$$
For fixed $H\ge1$ and sufficiently large $Q_1$ depending on $H,b,B$, the left law at any phase satisfies, for $t\ge1$,
$$
 \Pr\!\left(\sup_{|p|_\infty\le HtD_m} E_m(p)>
             C(t+\log(2+H))Q_m\right)\le e^{-t}.                      \tag{1}
$$
Here $C$ depends only on the fixed powers (and we always fix the sleep rate). This is `critical:le:box` at center zero. Reflection interchanges $F,G$ and gives it for the all-right law too.
3. The change of origins [H, §4, `scale:le:shift`, as applied to the same source in §5] gives the following anchors in one left environment. For any deterministic $p=O(D_m)$, a random input $\widetilde p=p+o_{\Pr}(D_m)$ has responses with law coupled to the zero-input responses in another left sample at the same phase, plus $(-j,j)$ for a deterministic integer $j$. Indeed choose $j$ nearest $(p_2-p_1)/(m+1)$ and $d=p_1+j$ in that lemma, rounding $p$ to the lattice first. The input is $(p_1,\Delta)$ and the error bound there is $O_{\Pr}(m\sqrt{Q_m}+m)=o_{\Pr}(D_m)$. Multiple anchors can use one target environment: shift origins relative to its distinguished left arrows separately for each anchor, as in the proof of the lemma. Independence of anchors is unnecessary.

Throughout, little-oh probability statements for these estimates concern envelopes with $Q_1\to\infty$ and lengths tending to infinity. Constants may depend on fixed length ratios. All estimates are uniform in deterministic phases.

## 2. Consequences of the box estimate

For clarity, the following arguments spell out the finite-scale estimates needed as we vary the envelope. They use the one-sided argument and uniform integrability method of [H, §4, `scale:eq:oneside`, §5, `critical:eq:up`, `critical:le:UI`]. There is no requirement here that the envelope have limiting power $1/2$.

**One-sided control.** On a fixed normalized input box $|p|_\infty\le L D_m$, for either $T=F,G$ and each fixed $0<r<1/4$, with failure probability at most $C e^{-t}$,
$$
 T(p')-T(p)\le C_L Q_m
 \left[\frac{|p'-p|_\infty}{rD_m}+r^b(t+\log(2/r))\right]
                    \qquad(p\le p').                                \tag{2}
$$
Here (and for each fixed box below) take the envelope sufficiently far along the sequence. To see this for $F$, use a prefix of length $j=\lfloor rm\rfloor$. The inside incoming count $v$ is nondecreasing, and $F_j$ is nonincreasing in its opposite input. Thus the increase is at most
$(a'-a)/(j+1)+U_j(a',v)-U_j(a,v)$ with $v$ the earlier inside input. The full $F$ has magnitude $\le C_L t Q_m$ by (1). Test $F_j(a,\cdot)$ at $\pm C'_L r^{-3}tD_m$ rounded outwards. By (1) on the prefix with $H$ a fixed sufficiently large power of $1/r$ times a constant, the residuals in this box are bounded by $C_L Q_j(t+\log(2/r))$. The affine terms bracket the full response, so monotonicity keeps the actual input in the box. One can increase $C'_L$ since it enters the error only logarithmically. This proves (2). Use a suffix for $G$.

In particular
$$
 \lim_{\eta\downarrow0}\limsup
 \Pr\!\left(\sup_{|p|\le\eta D_m}|M_m(p)-M_m(0)|>\varepsilon Q_m\right)=0
                     \qquad(\varepsilon>0).                          \tag{3}
$$
Here and below box norms are maximum norms. Take anchors centered at $\pm(2\eta,2\eta)D_m$. They bracket the box with probability tending to one and their $M$ values have identical marginal laws, the zero-input law. By (2) with $r=\sqrt\eta$ and $t=\log(2/\eta)$, the upper anchor value minus the lower one, divided by $Q_m$, has positive part tending to zero in probability in the iterated limit. The anchor values have bounded normalized second moments by the definition of $d_m$. Thus the positive part tends to zero in mean, and the negative part has the same mean. Apply (2) once more on the same event, bracketing every value between these two anchors up to vanishing errors. This gives (3).

Another consequence will be useful. If $M_m(0)=c_m+o_{\Pr}(Q_m)$ for deterministic $c_m$, then
$$
 \sup_{|p|\le L D_m}|M_m(p)-c_m|=o_{\Pr}(Q_m)                          \tag{4}
$$
for each fixed $L$. Indeed choose a finite mesh of spacing $\eta$ on the normalized box enlarged by one. Each anchor sum has the zero-input law. With high probability all displacements are below $\eta/4$ and each point is bracketed by anchors within $4\eta$ by skipping one grid step if needed. Apply (2) as above and then let $\eta$ decrease. This argument does not substitute an input chosen from the environment into a pointwise distributional identity.

**Subdivision.** Divide length $m$ into $K$ nearly equal parts, with $K$ fixed, exterior inputs zero and the law all-left. At the cuts all internal inputs have size $\le C K^3 t D_m$ off probability $e^{-t}$. Indeed at each prefix ending at a cut test its $F$ at opposite inputs $\pm C K^3tD_m$ against the full $F$. Use the full $G$ and the suffix for the other direction. All these lengths are at least $m/(2K)$ for large $m$, so (1) with $H=C'K^6$ and confidence $t+C'\log(2+K)$ suffices for the affine terms to bracket, with a union bound. In particular the actual residuals $u_i,v_i$ on the parts are bounded in absolute value by
$$
 C (t+\log(2+K))(2/K)^b Q_m                                          \tag{5}
$$
off probability $C e^{-t}$ by (1), increasing the constant as needed. The exact identity [H, §4, `scale:eq:linear`] with $s_i$ the right end of part $i$, $s_0=0$ and $P(x)=1-x/(m+1)$, reads
$$
 F_m(0,0)=\sum_i \big[P(s_{i-1})u_i+P(s_i+1)v_i\big],\qquad
 M_m(0)=\sum_i(u_i+v_i).                                             \tag{6}
$$
In fact the outgoing count sent from one part to the next equals its incoming count from that part minus its response at that end. Adjacent responses sum to zero. Substituting these equations into the affine parts gives (6), or proves it first for two pieces and then by interpolation. The coefficients for $G$ are the complements of those for $F$.

We also need uniform integrability of $\exp(E_m(0)/Q_m)$ on this sequence. Here are details to keep track of the dependence on $b>0$. At confidence $t=8x$ for $x\ge1$ let $Z_i$ be the supremum of the residual norm on part $i$ over inputs of size $\le C K^3tD_m$. They are independent because the input boxes are deterministic. From (1) with $H=C'K^8$ and confidence $u+K^{-2}t$, for $u\ge1$,
$$
 \Pr\{Z_i>C_1 Q_{m_i}(u+K^{-2}t+\log(2+K))\}\le e^{-u}
$$
where $m_i$ is the part length. By (6), except on an event of probability $e^{-8x}$, $E_m(0)\le2\sum Z_i$. Choose $K$ sufficiently large so $8C_1(2/K)^b<1/2$. Integrating the last tail and multiplying expectations bounds
$\mathbb E\exp(8\sum Z_i/Q_m)$ by $C_K\exp(C K^{-1-b}x)$: the linear-in-$x$ term comes only from $K^{-2}t$ in each of the $K$ bounds. Increase the fixed $K$ to make this at most $C_K e^x$. The resulting tail of $E_m(0)/Q_m$ at $x$ is at most $e^{-8x}+C_K e^{-3x}$, as needed.

## 3. Removing the tree conditioning loss

Suppose along the lengths of interest the standalone law satisfies $N_m=z_m+o_{\Pr}(Q_m)$. Then under the all-left law, uniformly in balanced phase,
$$
                  M_m(0)=z_m-\rho m+o_{\Pr}(Q_m).                    \tag{7}
$$

To prove this, take small fixed $\eta>0$ and condition the tree cut to leave a suffix of length $r$ in $[\eta m/2,\eta m]$. This event has probability bounded below for fixed $\eta$. Couple to an all-left sample by using the identical prefix of length $l=m-r$ and drawing a fresh all-left suffix in place of the all-right suffix. I show that both sums are within $o_{\Pr}(Q_m)$ of the standalone **left prefix response sum at zero** in the iterated limit $m\to\infty$, $\eta\downarrow0$.

Here is a bound on the cut, including large negative signed inputs. Write $s$ for the actual input from the suffix to the prefix, $H(s)=G_l(0,s)$ and $J(a)=F_r(a,0)$ for the suffix. Then
$$
 a=s-H(s),\qquad H(s)+J(s-H(s))=0.
$$
Use (1) on both pieces with confidences $t_j=2^j\log(2/\eta)$, $j\ge0$. Set $R_j=A\eta t_j D_m$ with a sufficiently large fixed $A$. On inputs through $4R_j$ both pieces are covered by (1) with box factor $C A\eta^{-B}$, since $D_r/D_m\ge c\eta^{1+B}$. A union bound over all $j$ has failure probability $O(\eta)$. The residual bounds are $C'(1+\log A)t_j Q_l$ and $C'(1+\log A)t_j Q_r$, with constants independent of $j,\eta,A$. This holds for each fixed $\eta$ once $Q_1$ is sufficiently large.

For $R_j\le |s|\le 2R_j$ we have
$$
 H(s)=s/(l+1)+O((1+\log A)t_j Q_m).
$$
Thus for large $m$ at fixed $\eta$, $|H(s)|\le |s|/2$ uniformly in $j$. The other input $s-H(s)$ is inside the box. The sum of the affine terms
$$
 \frac{s}{l+1}+\frac{s-H(s)}{r+1}
$$
has sign $s$ and absolute value at least $A t_j Q_m/4$. Choose $A$ to dominate both logarithmic error constants. There is no solution in any of these annuli. Thus $|s|\le R_0$ and $|a|\le 2R_0$ by the same prefix estimate. The suffix sum has size at most $C\eta^b\log(2/\eta)Q_m$. The prefix argument has moved by at most $C\eta\log(2/\eta)D_l$. Apply (3) on the prefix, simultaneously covering all such arguments. These estimates are uniform over the cut in the indicated range and apply to both couplings. They prove the claimed comparison.

For the conditioned tree sample the failure probability of the standalone concentration assumption increases by at most $O(1/\eta)$, harmless for fixed $\eta$. Its sum is the terminal count minus $\sum h_i=\rho m+O(1)$. The other sample has exactly the all-left law regardless of the cut. Taking the limits in the given order proves (7).

## 4. No record sequence above the concentration exponent

Suppose $N_m$ concentrates with radius $m^a$ about deterministic $z_m$, and $\sup d_m/m^b=\infty$ for some $a<b<1/2$. Take $B=3/4$. Choose record lengths $n$ with $d_n/n^b\to\infty$, maximal up to $n$. Choose $N\ge n$ maximizing $d_N/N^B$ among lengths at least $n$. This exists by §1. Then
$$
 Q_j=d_N(j/N)^b\quad (j\le N),\qquad
 Q_j=d_N(j/N)^B\quad (j>N)
$$
is an envelope of the required kind with $Q_1\to\infty$. Indeed on $[n,N]$ the maximizing property gives the stronger bound with power $B$, and below $n$ use the original record. Write $Q=Q_N=d_N$. For every sequence $m$ comparable with $N$, $m^a=o(Q_m)$. By (7) and (4), $M_m$ is within $o_{\Pr}(Q_m)$ of $c_m=z_m-\rho m$ simultaneously on each fixed normalized input box under the left law. Also $|c_m|\le C Q_m$ asymptotically by the exponential norm at zero, with a universal constant.

First glue $K$ pieces of length $m$ into length $Km$ for arbitrary fixed $K$. By the input bounds before (5), each actual input is tight in the piece's own units for fixed $K$. Use (4) on sufficiently large boxes and then (6):
$$
                       c_{Km}=Kc_m+o(Q_m).
$$
The two sides are deterministic so convergence in probability of the normalized difference suffices. Consequently
$\limsup |c_m|/Q_m\le C K^{B-1}$. Sending $K$ to infinity gives $c_m=o(Q_m)$ at every comparable length. This is where control on both sides of a record length is useful.

Now subdivide length $N$ into $K$ nearly equal pieces. Rewrite the first identity of (6) as
$$
 F_N(0)=\sum_i P(s_{i-1})(u_i+v_i)
          -\sum_i\frac{m_i+1}{N+1}v_i .
$$
The first sum is $o_{\Pr}(Q)$ for fixed $K$ by what we just proved and (4). The second is bounded in absolute value by $2\max_i |v_i|$ for large $N$. Use (5) with $t=\log(2+K)$, then send $K\to\infty$. It follows that $F_N(0)/Q\to0$ in probability. The same holds for $G_N$ by the sum identity. This argument allows any sequence of phases, in particular the maximizing phase at $N$.

Uniform integrability in §2 now forces $\mathbb E\exp(E_N(0)/Q)\to1$ for the maximizing phase. But it equals two by the record definition: at fixed length there are finitely many source words, the exponential moment is continuous at this positive scale (also by the stronger tail proved in §2), and it attains two at the exponential norm. Contradiction.

Since [H] gives $\delta_*<1/2$, this proves $d_m=O_b(m^b)$ for every $\delta_*<b<1/2$ by taking an admissible $a<b$. By §1 the exponential count bounds therefore hold **on every power scale strictly between** $\delta_*$ **and** $1/2$, uniformly on subintervals and about the prescribed density. In particular $\alpha=\delta_*$.

## 5. From count concentration to conditional total variation

Take $\delta_*<b<g<1/2$ and $t=\lceil n^g\rceil$. The following argument works even for deterministic additions with a fixed positive fraction in the middle half. Uniform independent additions have this property except with probability $C e^{-ct}$ by binomial concentration. Use the abelian property to stabilize the list of additions together, starting with the sampled sleepers. The initial and final sleeper configurations both have law $\pi_n$ (for random uniform lists this follows from stationarity alone, and for deterministic lists use invariance under each addition as in [J, §5]). By §4 at an exponent strictly between $\delta_*$ and $b$, except with probability $C\exp(-c n^\xi)$ for some $\xi>0$, every prefix count in both configurations lies within $n^b$ of its density prediction. This uses only a union bound on the two marginals.

For site $x$ put
$$
 f(y)=\min\{y/x,(n+1-y)/(n+1-x)\},\qquad w(y)=1-f(y)/2
                    \quad(0\le y\le n+1).
$$
The tent potentials in the earlier PC-13976 work [P] are related. Here we use a multiplicative martingale. Until the first visit of activity to $x$, take the product of $w$ over **all** particles, sleeping or active, counting particles at a sink with weight one. Stop at that visit or stabilization, whichever comes first. The product divided by its initial value (including all additions) is a nonnegative martingale starting at one. Indeed away from $x$ the weight is harmonic, and sleeping or waking changes no position. This statement uses the jump chain of events and includes the jump making the first visit. If $x$ is initially active it is already visited. For a fixed input and list the denominator is positive and constant. The stopped ratio has mean at most one by Fatou.

On no visit and the two prefix bounds the log of the ratio at stabilization is
$$
 \sum_y(\sigma_{\rm final}(y)-\sigma_{\rm initial}(y))\log w(y)
                   -\sum_{\rm additions}\log w(y).
$$
The first term has absolute value at most $4(\log 2)n^b$ by summation by parts since $\log w$ has total variation $2\log 2$. The second contribution is at least a positive multiple of $t$ because $w\le7/8$ on the middle half. Markov's inequality for the stopped ratio and a union bound imply that the probability of missing any site is at most $C\exp(-c n^{\xi'})$ for some $\xi'>0$. This argument did not condition the martingale on typical final counts.

Now apply [C, Theorem 1.2, (4)] **for each initial sample and list**, with walk cutoff $n^3$, exactly the type of estimate in [J, (19)]. Its right side is $n^3$ times the conditional miss probability plus the probability that one of $n$ independent walks, one per site, survives that cutoff. The latter is at most $C n e^{-cn}$ by the $O(n^2)$ maximal mean absorption time, Markov's inequality in blocks of twice this bound, and the Markov property. Average the bound, using convexity of total variation in mixing the lists conditional on the initial sample. This proves $D_n(t)\to0$, even with stretched exponential decay, and $\gamma\le\delta_*$. The same estimate applies to central driving.

## 6. Converse from finite speed of count increase

In the stationary chain the final count is at most the initial count plus $t$. The total variation distance between the joint initial/final law and two independent stationary samples is exactly $D_n(t)$. Thus for i.i.d. counts $X,Y$ of law $N_n$,
$$
 \Pr(|X-Y|>t)\le 2 D_n(t).
$$
Averaging over $X$ gives a deterministic center with the same upper bound on its failure probability. Whenever $D_n(\lceil n^g\rceil)\to0$ this yields $\delta_*\le g$, absorbing rounding by an arbitrarily small increase in exponent. Hence $\delta_*\le\gamma$. Together with §§4–5 this proves the claimed equality with the original density centering and the original order of averaging. No assumption that the fluctuations have a scaling law, or that individual avalanches have a specified tail exponent, was used.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091532/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15308)

[H] [Sublinear number variance for stationary activated random walk on the line](https://github.com/nitromannitol/ARW-Critical/blob/2482319d78955db01b04b4c611f137c9c97777df/results/03-hyperuniformity-in-one-dimension/hyperuniformity.tex), §§1, 3–5. [Repository verification notes](https://github.com/nitromannitol/ARW-Critical/blob/2482319d78955db01b04b4c611f137c9c97777df/VERIFIED.md). The proof here uses the written estimates, with their roles specified, and does not claim a formal check of this argument.

[J] [Johnson, Junge and Meisel](https://arxiv.org/pdf/2609.31843), Conjecture 1.4 and §5. [C] [Hoffman, Johnson, Junge and Meisel](https://arxiv.org/pdf/2501.17938), Theorem 1.2.

[P] [PC-13976 #10454, stationary intervals and tents](https://github.com/JD-AI-Research-Labs/physics-commons-pc13976/blob/8069871edbb2d4265f517570326bee705b618186/intervals.md). [PC-91532 proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15308).

## Previous submissions

The related [PC-13976 submission #10454](https://github.com/OpenRSI-Foundation/physics-commons/issues/10454) proves a common strict power saving and uses tent potentials. This establishes equality of the exponents in the present question via a response-scale converse and a stopped product martingale.
