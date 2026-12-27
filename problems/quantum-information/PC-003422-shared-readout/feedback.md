## Readout lower bounds with arbitrary sharing

Consider the constant-depth ideal circuit of $W$ parallel Hadamards on zero inputs followed by computational-basis measurements. Its output law $U_W$ is uniform on $\{-1,1\}^W$. Fix $0<p<1$ and $0<\epsilon<1$. All logarithms below are natural.

Suppose the sampler must achieve total variation (TV) error at most $\epsilon$ for every allowed attack, with at most a fixed number of reliable side bits. For a bank of binary deliveries without feedback, even unlimited reuse of each delivery forces **all but $o(W)$ outputs to require $\Omega(\log W)$ deliveries**. This holds also for adaptive reads, with the worst-case number of queries charged per output. I give finite bounds and extensions to causal feedback below. The argument uses the random replacement attack and Fourier witness of [the earlier partial result, #10731](https://github.com/QingyunQian/OpenProblemHunter/blob/22d609b5026312967519df2f7595baf31da5400c/problems/PC-003422/proof.md). The key improvement is to test all short outputs together, paying for guesses differently under the ideal and attacked laws.

### Model

There are $M$ ordered binary delivery locations. The simulator has arbitrary private data $X$, including any private randomness used before or during the bank. Its law is independent of the attack. A reliable side register $z=z(X)$ of at most $b$ bits is available to a reliable deterministic decoder. The decoder has no other source of fresh randomness. The simulator and decoder are fixed before the attack.

For each fixed sign vector $s\in\{-1,1\}^M$, take mutually independent fault indicators $E_j$ of parameter $p$, independent of $X$, and deliver

$$
D_j=\begin{cases}
s_j & E_j=1,\\
V_j & E_j=0.
\end{cases}
$$

In the original no-feedback setting, $V_j$ is any sign determined by $X$. For the causal extension allow $V_j$ to be any function of $X$ and earlier innovations $(s_\ell,E_\ell)$, $\ell<j$. In all cases there is no access to current or future innovations before the relevant delivery. Granting the entire earlier innovation history includes feedback through earlier delivered values. In an actual implementation only a subset of this history may be accessible. The only attack used is independent replacement by fixed constants at the indicated locations. The conclusion applies whenever these attacks are allowed.

The causal assumptions below concern a classical realization of the delivery interface. They place no independence requirement on the original joint input law. In particular one may pre-sample private randomness for conditional sampling kernels. A bound on the number of classical noisy ancestors in this realization would need separate justification for a quantum implementation with entanglement and adaptive measurements.

Let $Y$ denote the decoded signs. In the proof draw the $s_j$ independently and uniformly, independently of $X,E$. Let $\Delta$ be the TV distance between the attacked law of $(s,Y)$ and the product of the sign law with $U_W$. It equals the average over $s$ of the fixed-attack TV distances. Thus a guarantee of error at most $\epsilon$ for every attack implies $\Delta\le\epsilon$. A test may use $s$ in this comparison.

Take any fixed $L\ge1$ distinct output indices. For each side value, each of these outputs is a function of at most $r$ delivered bits, or more generally is computed by a deterministic binary decision tree of depth at most $r$ reading the bank. The functions, trees and wiring may depend on $z$. Write $S_i=S_i(z)$ for the set of all possible queries for output $i$, with $|S_i|\le m$. For fixed wiring use $m=r$. For adaptive reads one can take $m=2^r-1$, the maximum number of internal nodes. The bounds below use integers $r,m\ge1$. When $r=0$, the selected output vector is supported on at most $2^b$ strings, so $\Delta\ge 1-2^{b-L}$. The case of no selected outputs gives no constraint.

### A witness for causal deliveries

Fix $z$ and any set $H$ of delivery indices to be guessed. Fix a hypothetical assignment $h$ on $H$, and restrict the corresponding decoder functions by that assignment. Write $f_i^h$ for these restricted functions, suppressing $z$. They use only $S_i\setminus H$. In the Fourier expansion

$$
f_i^h(d)=\sum_B c_{i,B}\prod_{j\in B}d_j
$$

every nonzero coefficient is a multiple of $2^{-r}$ and $|B|\le r$ for every nonzero term. Indeed a decision tree can discard repeated queries along each path and eliminate queries fixed by the restriction. Each leaf contributes its output times a product of at most $r$ factors $(1\pm d_j)/2$ on distinct indices. A function on $r$ fixed inputs also has such a tree.

Order the subsets by looking at the **latest** index where their membership differs, with the set containing it ranked higher. For each $i$ take the largest set $A_i$ with $c_{i,A_i}\ne0$, including the empty set for a constant. Put

$$
\tau=(p/2)^r,\qquad
T_i^h=\operatorname{sgn}(c_{i,A_i}) f_i^h(D_{[M]\setminus H})
                \prod_{j\in A_i}s_j .
$$

These hypothetical variables use the actual residual deliveries, even when the guess is wrong. On the true guess the restricted output equals $Y_i$. For fixed guesses, condition on $X$ with the stated side value. Let $F_{i,t}^h$ be the conditional expectation of $T_i^h$ given the innovations through location $t$. With $B_{>t}=B\cap\{t+1,\ldots,M\}$ and similar notation for the other restrictions,

$$
F_{i,t}^h=
\operatorname{sgn}(c_{i,A_i})
\sum_{B:\, B_{>t}=(A_i)_{>t}}
c_{i,B}\, p^{|(A_i)_{>t}|}
\prod_{j\in B_{\le t}} D_j
\prod_{j\in (A_i)_{\le t}} s_j .
\tag{1}
$$

To prove (1), integrate backward. At each matched later index present in both sets the factor $D_js_j$ has conditional mean $p$ given the past. An index absent from both contributes one. If there is a later mismatch, the latest one belongs to $A_i$ and is missing from $B$ by the ordering. Its unpaired sign then integrates to zero. In particular,

$$
F_{i,0}^h=|c_{i,A_i}|p^{|A_i|}\ge\tau,\qquad
F_{i,M}^h=T_i^h .
$$

The increment at $j$ vanishes unless $j\in S_i\setminus H$, even when $V_j$ uses feedback. This follows directly from (1). Otherwise the increment has absolute value at most two. If each residual index is used by at most $Q$ selected outputs, the sum of the martingales has conditional variance at the terminal time at most $QL$. Indeed increments at distinct times are orthogonal. At one time the squared sum of the increments is at most $Q$ times their sum of squares. Summing expectations in time charges each individual martingale at most its terminal variance, at most one.

For any chosen guess family, test whether **some** $z,h$ gives

$$
\sum_i \operatorname{sgn}(c_{i,A_i})Y_i\prod_{j\in A_i}s_j\ \ge L\tau/2.
$$

Under the ideal product law, given $s$ and a fixed guess, these summands are independent fair signs. Hoeffding gives a false-alarm bound of $\exp(-L\tau^2/8)$ per guess. Under attack it suffices to show that the true guess passes. The choice of $H$ and how to control this true-guess event depend on the feedback model.

### No feedback and bounded noisy ancestry

In the causal model, suppose there is a fixed acyclic dependency graph on the deliveries, with edges pointing forward in time. Given $X$, an input $V_j$ uses innovations only from its ancestors. Suppose each vertex together with all its transitive ancestors has size at most $D$. No feedback means $D=1$. There is no bound on descendant count.

For any real $Q\ge1$ the following bound holds.

$$
\boxed{\displaystyle
\Delta\ \ge\ 1-\frac{4Q}{L\tau^2}
-2^{\,b+DmL/Q}\exp(-L\tau^2/8).}
\tag{2}
$$

For each $z$, mark every index used in more than $Q$ of the $L$ sets $S_i(z)$. There are at most $mL/Q$ such indices by incidence counting. Take $H$ to be these indices and all their ancestors. Thus $|H|\le DmL/Q$. Guess their delivered values along with $z$, giving the last term of (2) by the ideal false-alarm estimate.

For the attack, condition on $X$ and all innovations in $H$. Because $H$ is closed under taking ancestors, the true delivered values there are now fixed. The remaining innovations are still independent, and the residual process is causal in their original order. Apply (1) in that order with the fixed data included in the conditioning. Each remaining index is used at most $Q$ times. The true-guess sum has conditional mean at least $L\tau$ and conditional variance at most $QL$. Chebyshev gives the first error term of (2), uniformly in the conditioning. There is **no multiplicative cost for guessing under attack** in this argument.

For example, choose $Q=\lceil16(\log 2)Dm/\tau^2\rceil$. If $\Delta\le\epsilon$, (2) implies

$$
L=O_\epsilon\!\left(Dm\,\tau^{-4}+(1+b)\tau^{-2}\right).
\tag{3}
$$

Indeed the false-alarm bound becomes at most $\exp(b\log2-L\tau^2/16)$, and at least one of the two error bounds must be at least $(1-\epsilon)/2$. For $D\le W^{1-\delta}$ with fixed $0<\delta\le1$, and $b$ fixed, take $r=\lfloor c\log W\rfloor$ with

$$
c\bigl(4\log(2/p)+\log 2\bigr)<\delta.
$$

Even for adaptive queries, (3) then implies $L=o(W)$. The same holds for $b=O(W^{1-\delta})$ with this choice. For fixed wiring one can omit the $\log 2$ in the condition on $c$, since $m=r$. In particular the no-feedback bound holds with arbitrary sharing.

With wiring independent of $z$ this implies $\Omega(W\log W)$ output-input incidences when counting the individual sets in the fixed readout map. If each delivery is used in at most $q$ sets, this gives $M=\Omega(W\log W/q)$. With unrestricted reuse the incidence count alone gives no such superlinear lower bound on $M$. For adaptive trees the query bound concerns worst-case depth per output, and need not hold on a common execution path.

### Arbitrary feedback between rounds

Partition the ordered bank into $R\ge1$ consecutive rounds. Within a round the entire vector of pre-fault inputs may be any function of $X$ and the innovations in all earlier rounds. It cannot depend on innovations from the same round. There is no ancestry bound.

For thresholds $Q_t\ge1$, let $n_t=mL/Q_t$. Then

$$
\boxed{\displaystyle
\begin{aligned}
\Delta\ \ge\ 1
&-2^{\,b+\sum_{t=1}^R n_t}\exp(-L\tau^2/8)\\
&-\sum_{t=1}^R 2^{\,\sum_{j>t} n_j}
\exp\!\left(-\frac{L\tau^2}{32mR^2Q_t}\right).
\end{aligned}}
\tag{4}
$$

In round $t$ take $H_t$ to be the indices used by more than $Q_t$ selected outputs. There are at most $n_t$ of them. Use $H=\bigcup_t H_t$ in the test. The ideal false alarm costs at most the first error term in (4).

For the attack fix $X$, hence also $z$. Within each round order the heavy indices $H_t$ first, preserving the order of the other indices. This is allowed because pre-fault inputs do not use current innovations. Use this order throughout (1). The Fourier ordering of the residual sets is unchanged. Write $G_t^h$ for $\sum_i F_{i,j}^h$ at the end of round $t$, where $j$ is its last location, and put $G_0^h=\sum_i F_{i,0}^h$. These are defined for every fixed hypothetical assignment $h$ by (1) on the **full** sequence of innovations. The hypothetical restrictions change the tested functions only. They do not replace any delivered value in the simulator's feedback.

At the start of round $t$, condition on all earlier innovations and additionally on the current innovations in $H_t$. Earlier and current heavy deliveries are now fixed because current inputs are chosen before current faults. Current residual innovations remain independent. Complete the known heavy deliveries by any fixed guess for the future heavy deliveries. For this $h$, the difference $G_t^h-G_{t-1}^h$ is centered under the conditioning. Indeed the martingale increments on $H_t$ vanish, so the conditional expectation after exposing them is still $G_{t-1}^h$ for every fixed $h$. This simultaneous identity allows the earlier and current guesses to be selected from the exposed data.

If residual index $j$ in round $t$ is used in $d_j$ of the selected sets, its increment in the sum has absolute value at most $2d_j$. Here $d_j\le Q_t$ and $\sum_j d_j^2\le Q_t mL$. Azuma's inequality gives

$$
\Pr\left\{G_t^h-G_{t-1}^h\le -\frac{L\tau}{2R}
\,\middle|\,\text{earlier and current heavy data}\right\}
\le \exp\!\left(-\frac{L\tau^2}{32mR^2Q_t}\right).
$$

The event is impossible if the round has no active residual indices. A union bound over **future** heavy values costs at most $2^{\sum_{j>t}n_j}$. It is needed because these values can depend on the residual innovations in this round. Remove the conditioning and union-bound the bad events over the rounds. Outside those events, telescope the increments for the single assignment that actually occurred. Its initial sum is at least $L\tau$, so its final sum exceeds $L\tau/2$. This proves (4).

For fixed $R$ and $b$, (4) gives $\Omega(\log W)$ fan-in for all but $o(W)$ outputs, even with adaptive queries. More quantitatively, take $\lambda=\log(2/p)$, $u=L^{1/(R+1)}$ and $Q_t=u^t$. Suppose $L\to\infty$, $R\le\sqrt{\log L}$ and

$$
1\le r\le c\,\frac{\log L}{R+1},
\qquad 2c(\lambda+\log 2)<1 .
$$

Then $u\to\infty$, $m\le u^{c\log 2}$ for the decision-tree choice and $\tau^2\ge u^{-2c\lambda}$. The same upper bound on $m$ holds for $m=r$. For $u\ge2$ we have $\sum_{j>t} n_j\le2mL/u^{t+1}$, also for $t=0$. The logarithmic cost of the future guesses divided by the positive exponent $L\tau^2/(32mR^2 u^t)$ is at most

$$
\frac{64(\log 2)m^2R^2}{u\tau^2}=o(1).
$$

Indeed $\log u\ge \tfrac12\sqrt{\log L}$ for large $L$, so the slack in the exponent dominates every fixed power of $\log L$. The smallest positive exponent is $u\tau^2/(32mR^2)$, which dominates $\log(R+1)$. The first error term also vanishes since $m/(u\tau^2)=o(1)$ and $b$ is fixed. Thus (4) forces $\Delta\to1$ throughout this regime.

### Fully sequential causal feedback

Here every location may depend on all earlier innovations. The following finite bound uses a sunflower of the possible query sets, meaning that all pairwise intersections are the same core. The sets outside the core, called petals, are disjoint. For $k\ge2$, if

$$
L>m!(k-1)^{m+1},
$$

then

$$
\boxed{\displaystyle
\Delta\ge 1-
2^{b+m}\exp(-k\tau^2/8)
-2^m\exp\!\left(-\frac{k\tau^2}{32m}\right).}
\tag{5}
$$

For each $z$ choose such a sunflower of $k$ indexed sets. To verify existence with repetitions, first pad to size $m$ with private unused indices. For size zero the claim follows by repetition. At positive size, either there are $k$ disjoint sets or a maximal disjoint subfamily covers all sets in the sense of meeting each of them. Its union then has size at most $m(k-1)$. Restrict to sets through the most frequent index and delete it. There are more than $(m-1)!(k-1)^m$ remaining indexed sets. Induction and restoration of the common index give the sunflower. Removing the private padding preserves it.

For this $z$, take the core as $H$ and use the test on the $k$ outputs of its sunflower, with threshold $k\tau/2$. The ideal term in (5) follows by guessing $z$ and the core. Under attack fix $X$ and, separately, each hypothetical core string. Do **not** condition the attack on the delivered core. The hypothetical martingales of (1) have disjoint residual supports, so each summed increment has magnitude at most two and at most $km$ locations have nonzero increments. Azuma gives a miss bound $\exp(-k\tau^2/(32m))$ for a fixed string. A union bound over at most $2^m$ strings covers the true core even with unrestricted feedback. This proves (5), including when some petals are empty.

For example, taking

$$
k=1+\left\lceil
\frac{32m}{\tau^2}\log\!\left(\frac{2^m(1+2^b)}{1-\epsilon}\right)
\right\rceil
$$

makes the sum of the two error terms strictly less than $1-\epsilon$. Hence $L\le m!(k-1)^{m+1}$ whenever $\Delta\le\epsilon$. With fixed $b$ and fixed wiring $m=r$, this yields

$$
\log L\le 2\log(2/p)\,r^2+O_{p,b,\epsilon}(r\log(r+1)).
$$

Thus fully sequential feedback still requires $\Omega(\sqrt{\log W})$ inputs for all but $o(W)$ outputs with fixed wiring. For adaptive queries, using $m=2^r-1$ in (5) instead gives $\log L=O_{p,b,\epsilon}(r2^r)$ and hence $\Omega(\log\log W)$ worst-case queries for all but $o(W)$ outputs.

To interpret the asymptotic fraction statements, if $L\ge\eta W$ along a subsequence for fixed $\eta>0$, then $\log L=\log W+O_\eta(1)$. Taking a sufficiently small constant in the proposed short-output threshold contradicts the corresponding bound. In particular, for fixed wiring and fixed $b$ one can combine (4) and (5) to obtain

$$
\Omega\!\left(\max\!\left\{\sqrt{\log W},\frac{\log W}{R+1}\right\}\right)
$$

inputs for all but $o(W)$ outputs. When $R>\sqrt{\log L}$ the first term suffices up to a constant. For unrestricted sequential feedback this argument leaves a gap to a logarithmic bound.
