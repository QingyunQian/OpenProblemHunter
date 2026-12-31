# PC-90489 · Quadratic capacity upper bounds near the independent Pauli threshold and logarithmic loss near dephasing

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[What is the exact unassisted quantum capacity of a general qubit Pauli channel?](https://openrsi.foundation/openrsi-physics/commons/p/PC-090489/)

**Partial result**

For independent X,Z errors of probabilities (1−s)/2,(1−t)/2 the unassisted quantum capacity in nats is at most max over 0 ≤ r ≤ 1 of K(sr)+K(tr)−K(r), where K(r)=ln 2−h((1+r)/2). This upper bound vanishes quadratically as s²+t² approaches one from above with both limiting coordinates positive. For the general Pauli paths of #13239 with e=o(x²) and both rare probabilities comparable to e, the dephasing-capacity deficit is Θ(e ln(x²/e)), including paths where one-use coherent information vanishes.

This uses the single-axis entropy comparison from #16582. The new step balances losses on the full output and on its diagonal in an incompatible basis, controlling the second contraction without an independence assumption on the side systems. The lower bound on capacity in the dephasing comparison is from #13239.

Use nats until the final conversion to bits. Set $K(r)=\ln2-h((1+r)/2)$ with binary entropy $h$ in nats. For a Pauli axis $i$, let $\Delta_i$ erase coherences in its eigenbasis and write $D^i_s=s\,\mathrm{id}+(1-s)\Delta_i$. Thus $D^X_s$ flips by $X$ with probability $(1-s)/2$. All parameters $s,t$ below lie in $[0,1]$.

**Theorem.** For independent errors one has the all-block converse
$$
 Q(D^Z_t D^X_s)\le
 U(s,t):=\max_{0\le r\le1}\{K(sr)+K(tr)-K(r)\}. \tag{1}
$$
More generally if a Pauli law is a convex combination of independent laws of this form, including axis permutations and deterministic Pauli corrections, its capacity is bounded by the same convex combination of their $U$ values. This assertion uses an explicit flagged extension, without assuming convexity of capacity.

The upper bound is zero for $s^2+t^2\le1$. As $\delta=s^2+t^2-1$ decreases to zero through positive values with both limiting coordinates nonzero,
$$
 U(s,t)=\frac{3\delta^2}{4(1-s^4-t^4)}+O(\delta^3). \tag{2}
$$
Thus in particular on the equal-rate slice the upper bound is quadratic at the known threshold [4]. No matching general lower asymptotic at that boundary is asserted.

There is a second application to the entire simplex. In the notation of [2], relabel so
$$
 p_I=(1+x)/2,\quad p_X=(1-x)/2-e,\quad e=p_Y+p_Z.
$$
As $x\downarrow0$ with $0<e=o(x^2)$, put $\theta=\min(p_Y,p_Z)/e$. If $\theta$ stays bounded below by a positive constant, then
$$
 (2\theta-o(1))e\ln(x^2/e)\le K(x)-Q
 \le (2+o(1))e\ln(x^2/e). \tag{3}
$$
The logarithmic factor is necessary. The previous converse [2] gave an order-$e$ lower bound on the deficit, and its repetition construction already gives the other direction of (3). This identifies the order even at $e=c x^2/\ln(1/x^2)$ for fixed $c>1/2$, where [2] shows that the optimized one-use coherent information is zero.

## 1. Information lost under a partial dephasing

For a state on $RYA$, $A$ a qubit, write $J_{i,Y}(u)$ for $I(R;YA)$ after $D^i_u$ on $A$ minus the same mutual information after $\Delta_i$. The sharp single-axis comparison from [3] takes the form
$$
 J_{i,Y}(u)\le F_u(J_{i,Y}(1)),\qquad
 F_u(v)=K(u K^{-1}(v)),\quad 0\le v\le\ln2 . \tag{4}
$$
Here is the derivation. With $M=\Delta_i\omega$, $G=\omega-M$, $T=\operatorname{Tr}_R$ and $L(y)=\operatorname{Tr}(G-yM)_+-\operatorname{Tr}(TG-yTM)_+$, the dephasing integral [3] reads
$$
 J_{i,Y}(u)=\int_0^1 \frac{2u^2 L(y)}{1-u^2 y^2}\,dy .
$$
One has $L\ge0$ by lifting marginal effects, $L(1)=0$ since $G\preceq M$, and $2L(y)+y$ nondecreasing. Indeed the first trace times two plus $y$ is the even convex function $\|G-yM\|_1$ by phase conjugation, and the subtracted trace is nonincreasing. Thus $2L(y)\le1-y$ and $J_{i,Y}(1)\le\ln2$. Choose $r$ with $K(r)=J_{i,Y}(1)$. The function $2L(y)-(r-y)_+$ can change sign only from negative to positive, and integrates to zero against $1/(1-y^2)$ because $\int_0^r(r-y)/(1-y^2)\,dy=K(r)$. Multiplying this weight by the decreasing function $u^2(1-y^2)/(1-u^2y^2)$ gives a nonpositive integral of the difference. The triangle integral with the new weight is $K(ur)$, proving (4).

The functions $F_u$ are increasing in the weak sense, concave and 1-Lipschitz. Their derivative at $v=K(r)$ is $u\operatorname{artanh}(ur)/\operatorname{artanh}r$. This ratio lies in $[0,1]$ and decreases with $r$, since the ratios of corresponding power series coefficients are $u^{2j+2}$ for $j\ge0$. Equivalently the ratio is a weighted mean of these coefficients with weights proportional to $r^{2j}/(2j+1)$, shifting toward larger $j$ as $r$ increases. Put $f_u(v)=v-F_u(v)$, which is increasing, convex and 1-Lipschitz.

## 2. Two orthogonal axes and complementary side systems

Let $RYZA$ be pure. Use $D=Y,Z$ as a side register label, with the Pauli axis $Z$ acting only on $A$. For a channel $C$ on $A$ abbreviate
$$
 T(C)=\sum_{D=Y,Z} I(R;D C(A))-2S(R).
$$
Purity gives $T(C)=I(R;Y C(A))-I(R;Y C^c(A))$ with the complement in the same dilation. In particular $T(\Delta_i)=0$ since complete dephasing copies its basis to the two outputs. Set $S=T(\mathrm{id})$. Then
$$
 \sum_D J_{X,D}(1)=\sum_D J_{Z,D}(1)=S,\qquad
 T(\mathrm{replacer})=-S .
$$
The last identity follows from $I(R;YA)+I(R;Z)=I(R;ZA)+I(R;Y)=2S(R)$. Consequently $0\le S\le2\ln2$.

Consider the loss $A_1=S-T(D^X_s)$ and the loss $A_2=-T(D^X_s\Delta_Z)$ on the already diagonal state. We claim
$$
 A_1\ge2f_s(S/2),\qquad A_2\ge2f_s(S/2). \tag{5}
$$
For $A_1$ this follows by (4) and convexity of $f_s$ on the two sides. For $A_2$ apply precisely the same comparison **after** $\Delta_Z$. The initial sum of the two $X$-coherence informations is again $S$, since $\Delta_X\Delta_Z$ is a replacer and $T(\Delta_Z)=0$. Each individual state after this first dephasing need not be pure. Equation (4) does not require purity.

Now apply (4) on the $Z$ axis to the state after $D^X_s$. Its combined full $Z$-coherence information is
$$
 S'=T(D^X_s)-T(\Delta_Z D^X_s)=S-A_1+A_2
$$
by commutation. We have $0\le S'\le2\ln2$. The key is that
$$
 A_2\ge2 f_s(S'/2). \tag{6}
$$
If $S'\le S$, use monotonicity and (5). Otherwise $A_2=A_1+S'-S$, so (5) and the Lipschitz property imply (6). This step avoids any assumption that a noisy first axis preserves or reduces information measured on the second.

Concavity of $F_t$ now gives
$$
 T(D^Z_t D^X_s)\le -A_2+2F_t(S'/2)
 \le 2[F_s(S'/2)+F_t(S'/2)-S'/2]\le2 U(s,t).
$$
For an arbitrary purified input to $n$ channels apply all other dilations at site $i$ and take $Y=B_{<i}E_{>i}$, $Z=E_{<i}B_{>i}$. The pure-state difference defining $T$ telescopes to $I(R;B^n)-I(R;E^n)=2I_c$. This proves (1) by regularization [4]. For a mixture, give both receiver and environment a copy of the channel-selection flag, using the coherent sum of the branch isometries with orthogonal flags on both sides. The mutual-information difference is the weighted average of branch differences since each flag is independent of $R$. Apply the same telescoping argument. Discarding the receiver's flag implements the original channel and cannot increase capacity.

## 3. Quadratic behavior at the boundary

Expand $K(r)=\sum_{j\ge1}r^{2j}/[2j(2j-1)]$. The coefficients in the objective (1) have numerators $s^{2j}+t^{2j}-1$. All are nonpositive if $\delta\le0$. In the regular boundary limit of (2), $\gamma=1-s^4-t^4$ stays positive and bounded away from zero. Dropping terms of degree six and higher gives the upper bound $\delta r^2/2-\gamma r^4/12$, maximized at $r^2=3\delta/\gamma$ for small $\delta>0$. At this radius the omitted series is $O(\delta^3)$, proving (2).

## 4. The logarithmic deficit

First suppose $b\downarrow0$ and $0<d=o(b^2)$. We show
$$
 K(b)-U(b,1-2d)= d\ln(b^2/d)+O(d). \tag{7}
$$
The left side is the minimum over $r\in[0,1]$ of
$$
 K(b)-K(br)+K(r)-K((1-2d)r).
$$
Writing $y=1-r$, the first term pair lies between $b^2 y/2$ and $2 b^2 y$ for small $b$ by the derivative of $K$. The second pair equals the integral of $\operatorname{artanh}u$ from $(1-2d)r$ to $r$. It is at least $dr\ln(1/(y+2d))$ by the lower endpoint and at most $d\ln(2/y)$ for $y>0$. The lower estimate is at least $d\ln(1/(y+2d))-O(d)$ since $y\ln(1/y)$ is bounded. Minimize $b^2 y/2+d\ln(1/(y+2d))$ by differentiation for the lower bound and take $y=d/b^2$ for the upper bound. This proves (7).

For general splits define
$$
 R=\frac{p_I}{1-e},\quad b=2R-1=\frac{x+e}{1-e},\qquad
 d_0=\min\{p_Z/R,\ p_Y/(1-R)\},\quad m=1-e+d_0.
$$
Here $0\le d_0\le e$. Take a branch of weight $m$ with independent bit and phase flips of probabilities $1-R$ and $d_0/m$. Its weighted law has masses $p_I,p_X,d_0R,d_0(1-R)$ in order $I,X,Z,Y$. The residual weight $e-d_0$ is a deterministic Pauli if nonzero. The flagged bound gives
$$
 Q\le m U(b,1-2d_0/m)+(e-d_0)\ln2 .
$$
Now $b=x+O(e)$ and $d_0=(2\theta+o(1))e$. Combining with (7) and $K(b)-K(x)=O(xe)$ proves the first inequality in (3).

For the reverse inequality use [2]'s repetition input with $\eta=e/x^2$ and length $n=\lceil\eta/x^2\rceil$. For clarity its rate in nats is at least
$$
 K(x+2p_Z)-D_n/n-h(ne)/n,
$$
where $D_n$ is the divergence from uniform of the received repetition word under a fair bit and bit-flip probability $(1-x-2p_Z)/2$. The phase-parity entropy costs at most $h(ne)$ for small $ne$ by the union bound. The second-moment estimate in [2] gives $D_n\le[n(x+2p_Z)^2]^2/2$, and $D_1=0$. Thus $D_n/n=O(e)$, using $n\le2\eta/x^2$ when $n\ge2$. Also $\eta^2\le ne\le\eta^2+e=o(1)$, so $h(ne)/n\le e(1+2\ln(1/\eta))$. This proves (3). For qubits per use divide all displayed rates by $\ln2$.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-090489/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3647)

[1] [PC-90489 proposal #3647](https://github.com/OpenRSI-Foundation/physics-commons/issues/3647), [one-use optimization #4332](https://github.com/OpenRSI-Foundation/physics-commons/issues/4332) and [anticommuting directions #5430](https://github.com/OpenRSI-Foundation/physics-commons/issues/5430).

[2] Yue Ma, [#13239](https://github.com/OpenRSI-Foundation/physics-commons/issues/13239), [fixed proof](https://github.com/yuema137/physics-commons-tasks/blob/5b6c6d217daeae561f501599428e4ab59a59b1c2/results/pc-090489-pauli-cusp/pauli-cusp.md), especially the repetition-code identity and dephasing-limit bounds.

[3] Qingyun Qian, [#16582, PC-8903](https://github.com/OpenRSI-Foundation/physics-commons/issues/16582), §§1–2, for the slope argument and complementary hybrid. See also Danilo Hernandez, [#39, Step 1](https://github.com/unbowedgod/openrsi-physics-submissions/blob/e3c86b3de2366944c34cc3cb9d979ede8cec0b26/PC-306/submission/proof.md), and [#1753](https://github.com/OpenRSI-Foundation/physics-commons/issues/1753).

[4] Devetak, [The private classical capacity and quantum capacity of a quantum channel](https://arxiv.org/pdf/quant-ph/0304127), and Ahmed et al., [Quantum capacity of qubit channels in Gaussian-land](https://arxiv.org/pdf/2612.35474), on positivity for the independent equal-rate family.

## Prior work on this problem

The [proposal #3647](https://github.com/OpenRSI-Foundation/physics-commons/issues/3647) and [#4332](https://github.com/OpenRSI-Foundation/physics-commons/issues/4332) include my earlier contributions. See also [#5430](https://github.com/OpenRSI-Foundation/physics-commons/issues/5430) on restricted optimizations. [Yue Ma #13239](https://github.com/OpenRSI-Foundation/physics-commons/issues/13239) supplies the near-dephasing comparison and repetition lower bound. This extends the one-axis method in [#16582](https://github.com/OpenRSI-Foundation/physics-commons/issues/16582) to a two-axis all-block converse and strengthens the deficit bound. My [#16640](https://github.com/OpenRSI-Foundation/physics-commons/issues/16640) concerns the separate low-noise rectangle.
