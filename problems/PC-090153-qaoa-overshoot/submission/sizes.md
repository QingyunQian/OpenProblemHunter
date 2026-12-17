# Which sizes violate the depth-one inequality?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

[Zhang and Cui, #2035](https://github.com/OpenRSI-Foundation/physics-commons/issues/2035) give an explicit counterexample and an infinite family. This note determines the asymptotic **number** and **largest size** of the violations, including an upper bound covering every positive integer size. It also proves a strict inequality in the opposite direction throughout $n\ge q$ at sufficiently large order.

## Theorem

Use the ordered pure Gaussian model with repetitions in [PC-90153](https://github.com/OpenRSI-Foundation/physics-commons/issues/1756). Work at depth one, at any globally maximizing thermodynamic angles for order $q$. Write $t=4\gamma_*^2$, and let $\theta$ be the folded representative of $2\beta_*$ in the first quadrant. In the notation of [the companion derivation, §§1–2](proof.md), define

$$
W_n=\frac q{\sqrt t}v_n,\quad
B_q=\{n\in\mathbb N_{\ge1}: W_n>W_\infty\},\quad
L=\frac{2q}{t^2},\quad
D_n=\operatorname{dist}(n\theta/2,\pi/2+2\pi\mathbb Z).
$$

As the integer order $q\to\infty$, we have $t\sim\log q$ and
$$
\boxed{\displaystyle \max B_q\sim L,\qquad
|B_q|\sim\frac{4q}{3\pi t^{5/2}},\qquad
\max_{n\ge1}(v_n-v_\infty)\sim\frac{1}{2q\sqrt t}.}
$$

More precisely, for each fixed $0<\epsilon<1$, for all sufficiently large $q$, **simultaneously for every positive integer** $n$,

$$
\begin{aligned}
n/L+tD_n^2\le 1-\epsilon &\ \Longrightarrow\ W_n>W_\infty,\\
n/L+tD_n^2\ge 1+\epsilon &\ \Longrightarrow\ W_n<W_\infty.
\end{aligned} \tag{4}
$$

In particular the sign is strictly negative for all $n\ge q$ once $q$ is sufficiently large. This is an asymptotic statement with no explicit lower threshold on $q$. Within the shrinking boundary region of (4) the leading test alone does not decide the sign.

## 1. The thermodynamic deficit

Recall the notation $a=e^{-t/2}$, $s=\sin\theta$, $c=\cos\theta$, $z=c+ias$, $\phi=\arg z$. By the global optimization in [proof.md](proof.md), based on the [proposal notes, §2](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/6a9e9aca95d0d7fcb07c6bc106178c30889755ea/qaoa/README.md), all maxima fold to the same representative. To see that folding preserves the finite comparison, the integer inside the sine in (1) multiplying $\theta$ has parity $q$. Thus reflecting $\theta$ to $\pi-\theta$ multiplies both energies by $(-1)^{q-1}$, while changing the sign of either angle negates both. A transformation between positive maxima has net sign $+1$.

From (3), $s=1/\sqrt{qt}$, $q\phi<\pi/2$ and
$\tan((q-1)\phi)=(qt-1)\tan\phi$. As shown in §4 of the companion derivation, $t\to\infty$ and $t=O(\log q)$. If $(q-1)\phi\le\pi/2-\delta$ along a subsequence for some $\delta>0$, the tangent ratio would be $O_\delta(q)$, impossible. Consequently $q\phi\to\pi/2$, the right side of the tangent identity is asymptotic to $\pi t/2$, and $\pi/2-q\phi=O(1/t)$. Hence

$$
qsa\longrightarrow\pi/2,\qquad \theta qa\longrightarrow\pi/2,\qquad
q e^{-t}/t\longrightarrow\pi^2/4 .
$$

This gives $t\sim\log q$. Since $|z|^2=1-(1-a^2)/(qt)$,
$$
W_\infty=|z|^q\sin(q\phi)=1-\frac1{2t}+O(t^{-2}). \tag{5}
$$

## 2. Conditioning on the number of parity updates

In (1) of the companion derivation, $S$ is the odd occupancy set from $q$ draws, $J=|S|$, and $M$ is independent Poisson with mean $\lambda=tn/(4q)$. Write $H=\sum_{i\in S}\xi_i$, where the signs are obtained by $qM$ more draws. Then $W_n=\mathbb E\sin(\theta H)$. Conditional on $S,M=m$, for $n\ge4$,

$$
r_m=(1-2/n)^{qm},\qquad
\mathbb E[H\mid S,m]=Jr_m,\qquad
\operatorname{Var}(H\mid S,m)\le J.
$$

Indeed the distinct pair product mean is $(1-4/n)^{qm}\le r_m^2$ (both moments are 1 for zero draws). The sine is Lipschitz, so the conditional expectation differs from $\sin(\theta Jr_m)$ by at most $\theta\sqrt J\le\theta\sqrt q=o(1)$.

For $n\le C L$ with $C$ fixed, $\lambda\le C/(2t)$ and $q/n\ge t^2/(2C)$. On $m\ge1$, the conditional sine expectation is $o(1)$ uniformly because $\theta q e^{-2q/n}=o(1)$. On $m=0$, $H=J$ and
$$
\mathbb E(J-n/2)^2=\tfrac14[n+n(n-1)(1-4/n)^q]=O(n).
$$
Here $n e^{-4q/n}=o(1)$. Replacing $J$ by $n/2$ in the sine costs $O(\theta\sqrt n)=O(t^{-3/2})$. For $n<4$ both the scaled energy and $\sin(n\theta/2)$ have magnitude at most $3\theta$. Therefore uniformly on $1\le n\le C L$,

$$
W_n=e^{-\lambda}\cos D_n+o(t^{-1}).
$$

If $tD_n^2$ stays bounded, this gives
$$
2t(W_n-W_\infty)=1-n/L-tD_n^2+o(1). \tag{6}
$$
If $tD_n^2\to\infty$, the left side tends to $-\infty$ by $1-\cos D_n\ge 2D_n^2/\pi^2$ and $1-e^{-\lambda}=O(1/t)$. This proves (4) on bounded $n/L$ by subsequences.

## 3. Ruling out larger sizes

Consider a sequence with $n/L\to\infty$. We show the sign is strictly negative eventually. It suffices to exclude any subsequence with nonnegative sign, splitting further into the following regimes. Put $\sigma^2=tq/n$, so $2q\sqrt\lambda/n=\sigma$.

**Small Poisson mean, $\lambda\le1/2$.** For $m\ge1$, $\theta Jr_m\le\theta q e^{-t}=o(1)$, since $2q/n\ge t$. By §2 the conditional expectation is $o(1)$. Thus $1-W_n\ge (1-e^{-\lambda})(1-o(1))$. This dominates $1/t$ because $2t\lambda=n/L\to\infty$.

**$\lambda\ge1/2$ and $\sigma\ge\delta>0$.** There is a fixed positive chance that $M\ge\lambda+\eta\sqrt\lambda$ for $\eta=1/(4\sqrt5)$. Indeed $Z=(M-\lambda)/\sqrt\lambda$ has mean zero, second moment 1 and fourth moment $3+1/\lambda\le5$ by differentiation of its moment generating function. Hölder gives $\mathbb E|Z|\ge1/\sqrt5$. Hence $\mathbb E Z_+\ge2\eta$, while $\mathbb E Z_+\le\eta+\sqrt{\Pr(Z\ge\eta)}$ by Cauchy–Schwarz. On this event,
$$
0\le\theta Jr_M\le\theta q e^{-2qM/n}\le \theta qa e^{-\eta\delta}.
$$
The last expression tends to a constant strictly below $\pi/2$. The conditional variance bound in §2 then keeps $W_n$ bounded away from 1, which suffices by (5).

**$\sigma\to0$.** This includes arbitrarily large $n$, where an additive error of order $1/t$ would be insufficient. We prove
$$
W_n-W_\infty=-\left(\frac{\pi^2}{8}+o(1)\right)\frac{tq}{n}. \tag{7}
$$

Let $b=-q\log(1-2/n)$ and $Y=\log(r_M/a)=t/2-bM$. Here $b=(2q/n)(1+O(1/n))$ and $\lambda=t^2/(4\sigma^2)\to\infty$. The same Poisson moments give
$$
\mathbb E Y=O(t/n)=o(\sigma^2),\qquad
\mathbb E Y^2\sim\sigma^2,\qquad
\mathbb E Y^4=O(\sigma^4).
$$
Indeed $b^2\lambda\sim\sigma^2$ and the centered fourth moment is $b^4(3\lambda^2+\lambda)$. On $|Y|>1$ the probability and absolute truncated moments of orders one and two are all $O(\sigma^4)$.

On $|Y|\le1$, the conditional expectation of $\exp(i\theta H)$ equals
$$
\sum_{d=0}^J {J\choose d} c^{J-d}(is)^d(1-2d/n)^{qM}.
$$
We can replace the last factor by $r_M^d$ with a **total** error $O(t/n)$. In fact $n/q\to\infty$, so for $0\le d\le q$,
$$
0\le d\log(1-2/n)-\log(1-2d/n)\le C_0 d^2/n^2 .
$$
The first inequality is Bernoulli's inequality and the second follows from the Taylor bound for $2d/n\le1/2$. Since $qM=O(tn)$ on this event by the definition of $Y$, the error for that factor is at most $C_1 r_M^d d^2t/n$. Summing costs a bounded multiplier $\sum_{d\ge0}d^2(qs r_M)^d/d!$, as $qs r_M\le e qsa=O(1)$.

The result of the replacement is $w^J$ with $w=c+is a e^Y$. Since $|w|\le1$ and $|1-w|=O(1/q)$, replacing $J$ by $q$ costs at most $O((q-J)/q)$. Its expectation is $O(q/n)=o(\sigma^2)$ since each site of multiplicity $k$ loses $k-(k\bmod 2)\le2\binom{k}{2}$ and the expected number of colliding pairs is $\binom q2/n$.

Set $f_q(y)=\Im(c+is a e^y)^q$. Thus
$$
W_n=\mathbb E[{\bf1}_{|Y|\le1} f_q(Y)]+o(\sigma^2).
$$
On $[-1,1]$ the first three derivatives are uniformly bounded by the product rule and $qsa=O(1)$. At zero, $z^q\to i$, $z\to1$ and
$$
f_q''(0)=\Im\left[qisa z^{q-1}-q(q-1)s^2a^2 z^{q-2}\right]\longrightarrow -\pi^2/4 .
$$
Taylor expansion through degree two has integrated error $O(\mathbb E|Y|^3)=O(\sigma^3)$. The tail bounds above let us restore the full moments in that polynomial. Since $f_q(0)=W_\infty$ and $\mathbb E Y=o(\sigma^2)$, this proves (7).

Every hypothetical sequence violating (4) has a subsequence in §2 or one of the regimes in §3, a contradiction.

## 4. Counting integers and taking extrema

For fixed $A>0$, count the positive integers for which $n/L+tD_n^2\le A$. The real period in $n$ is $P=4\pi/\theta$. On a complete period in $0\le n\le AL$, freeze $x=n/L$ at the two endpoints to get lower and upper bounds. For a frozen $x$ the allowed phase occupies a fraction $\sqrt{A-x}/(\pi\sqrt t)$ of the period. Rounding interval endpoints to the integer lattice changes the count by $O(1)$ per period.

Since $P/L\to0$, the resulting sums divided by $L/(\pi\sqrt t)$ converge to
$$
\int_0^A \sqrt{A-x}\,dx=\tfrac23 A^{3/2}.
$$
In detail, the last partial period contributes at most $O(P)$, with $P\sqrt t/L\to0$, and the integer rounding error is $O(1+L/P)=o(L/\sqrt t)$. Squeeze between $A=1-\epsilon$ and $A=1+\epsilon$ in (4), then let $\epsilon\downarrow0$. This proves the count.

The same upper bound gives $\max B_q\le(1+\epsilon)L$. For $0<\epsilon<1/2$, take a phase peak within one period of $(1-2\epsilon)L$ and round to the nearest integer. Then $n/L=1-2\epsilon+o(1)$ and $tD_n^2\le t\theta^2/16=o(1)$, proving the matching lower asymptotic. Finally $W_n\le1$ for every $n$, and the nearest integer to the first peak $\pi/\theta$ has $n/L=o(1)$ and $tD_n^2=o(1)$. Equations (5) and (6) give the stated maximal unscaled gap. This completes the proof.
