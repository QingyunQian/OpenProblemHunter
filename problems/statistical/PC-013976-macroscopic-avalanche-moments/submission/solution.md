# PC-13976 · Sharp exit and jump moment exponents on macroscopic avalanches

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Avalanche extent exponent for stationary one-dimensional activated random walk](https://openrsi.foundation/openrsi-physics/commons/p/PC-013976/)

**Partial result**

With $\alpha$ the standalone count exponent, $\Pr(R_n\ge m)\ge c_\varepsilon m^{-\alpha-\varepsilon}$ uniformly up to $\lfloor(n-1)/2\rfloor$, and $\alpha<1/2$. For any $0<a<1/2$ and $p\ge1$, the limsup logarithmic moment exponents of the exit count and the jump count, each restricted to $R_n\ge an$, are exactly $(p-1)\alpha$ and $2p+(p-1)\alpha$. If $\alpha>0$, along a common sequence there are avalanches reaching an end with $n^{\alpha+o(1)}$ losses and $n^{2+\alpha+o(1)}$ jumps with probability $n^{-\alpha+o(1)}$.

The moment exponents concern unnormalized restricted moments. The unweighted macroscopic reach probability may also contain many low-loss events. I do not identify its exponent or assume that a power law exists.

Fix the sleep rate. Use the stationary centered insertion of the question, let $Z$ be the number of particles lost and $J$ the total number of jumps (including jumps into sinks). Write $A=\{R_n\ge an\}$ for fixed $0<a<1/2$. Use
$$
 \alpha=\inf\{b\ge0:\Pr(|N_n-\rho n|> n^b)\to0\},
$$
where $N_n$ is the standalone stationary count, $\rho$ its limiting density. In what follows the exponent of $X_n$ means $\limsup_n\log X_n/\log n$.

## 1. Inputs and the reach bound

I use three conclusions from the companion proof [R]. The infimum defining $\alpha$ stays unchanged if arbitrary deterministic centers are allowed. At each $b\in(\alpha,1/2)$ an interval of length $m$ in any finite host has count deviations from $\rho m$ with uniform exponential tails on scale $m^b$. After $\lceil n^b\rceil$ central additions the stationary joint initial and final law differs from two independent samples in total variation by a stretched exponential. The existence of some count power below $1/2$ comes from [H]. The power-sensitive conclusions here use the converse in [R].

Run $t=\lceil C m^b\rceil$ stationary central steps. If no avalanche reaches distance $m$, the count in the central $2m-1$ sites increases by $t$. Its two endpoint laws agree. Taking $C$ large makes the probability of this increase at most $1/2$ by the two marginal tails. By a union bound $t\Pr(R_n\ge m)\ge1/2$. This holds for $1\le m\le\lfloor(n-1)/2\rfloor$ and proves the stated reach bound by choosing $b$ sufficiently close to $\alpha$. The count comparison itself is also the basis of the earlier variance criterion #7587.

## 2. Exit bursts from stationary variance

By mass conservation $Z=1+N_{\rm before}-N_{\rm after}$ and $\mathbb E Z=1$. For every $\varepsilon>0$ the event $Z> n^{\alpha+\varepsilon}$ is stretched exponentially unlikely by the count bound, using an intermediate exponent. Since $Z\le n+1$, this gives the upper moment exponent $(p-1)\alpha$ by $Z^p\le Z n^{(p-1)(\alpha+\varepsilon)}$ below the threshold. Every exit forces $A$ at large $n$.

Assume $\alpha>0$ and take $0<e<\min(\alpha/5,1/2-\alpha)$. Infinitely often no deterministic window of radius $n^{\alpha-e}$ contains more than $1-c_e$ of the count law, for some $c_e>0$. Otherwise the most likely window centers would contradict the arbitrary-centering statement. Thus two independent counts differ by more than this radius with probability at least $c_e$. Drive $t=\lceil n^{\alpha+e}\rceil$ steps. By [R] the same event for the initial and final counts has probability at least $c_e/2$ along these sizes for large $n$. If $S_t$ is the total exits, $S_t-t$ is the count difference. Therefore
$$
 c'_e n^{2\alpha-2e}\le \operatorname{Var} S_t\le t\operatorname{Var} Z .
$$
The second inequality follows by summing the nonincreasing variance increments of [O] along $h=j\delta_{\lceil n/2\rceil}$ with reward one at both sink exits and zero otherwise. Its network is finite transient with positive finite sleep rates. Abelian stabilization identifies the batch statistic with the total over successive steps. No independence of avalanches is assumed.

Thus $\mathbb E Z^2\ge c''_e n^{\alpha-3e}$. Below $n^{\alpha-4e}$ the second moment contribution is at most $n^{\alpha-4e}\mathbb E Z$, and above $n^{\alpha+e}$ it is negligible by the preceding bound. Consequently along these sizes
$$
 \Pr(n^{\alpha-4e}\le Z\le n^{\alpha+e})\ge c'''_e n^{-\alpha-5e}.       \tag{1}
$$
Taking $e\downarrow0$ already proves the exit moment assertion. If $\alpha=0$, use Jensen and $\mathbb E Z=1$ instead.

## 3. Jump upper tail

For a weight $f$ on the path including sinks, count exited particles at their sink forever. Sum the weight over all particles. At each jump the conditional drift at the departure site is the average of the two neighboring values minus the current one. This follows by revealing the direction only after selecting the departing site. Sleeping and waking do not change the sum. The centered increments form a martingale, stopped at stabilization and then extended with zero increments.

Use $f(y)=y(n+1-y)$, with drift $-1$ and centered increments bounded by $C n$. For any small $e>0$, the initial and final weight sums differ in magnitude by at most $C n^{2+\alpha+e/2}$ except with stretched exponentially small probability: use the prefix concentration at an exponent between $\alpha$ and $\alpha+e/2$, summation by parts with variation $O(n^2)$, and the inserted particle. On $J=j\ge n^{2+\alpha+e}$ the martingale must then exceed $j/2$ at time $j$. Azuma's inequality gives an exceptional sum over $j\ge n^{2+\alpha+e}$ of at most $\sum_j \exp(-c j/n^2)$. Thus $J$ exceeds this scale with stretched exponentially small probability. To control unbounded moments, the deterministic weight difference is at most $C n^3$, so the same Azuma estimate applies without any exception when $j\ge C' n^3$. Intermediate jumps cost only a polynomial in the moment estimate.

All jump counts are therefore integrable. Expected departures solve the killed walk Green equation by conservation and stationarity, since each jump direction is fresh. For insertion at $i=\lceil n/2\rceil$ the expected departures at $y$ equal
$$
 2\min(i,y)\big(n+1-\max(i,y)\big)/(n+1)
$$
by the second-difference equation with zero endpoints. In particular $\mathbb E J=i(n+1-i)$. The first moment and upper tail imply the claimed upper exponent $2p+(p-1)\alpha$. Summing just over $|y-i|\ge an$ gives $\mathbb E[J\mathbf1_A]\ge c_a n^2$. Jensen now proves the lower exponent if $\alpha=0$, as well as the first-moment claim at every $\alpha$.

## 4. Large loss requires substantial transport

Suppose again $\alpha>0$. Fix $0<d<1$ and take $e>0$ as in §2, small enough that $(1-d)(\alpha+e)<\alpha-4e$. Set $r=\lfloor n^{1-d}\rfloor$ and use
$$
 f(y)=(1-\operatorname{dist}(y,\{0,n+1\})/r)_+^2 .
$$
It is one at the sinks and zero at the insertion. The drift per jump is at most $1/r^2$ by second differences, and centered increments are at most $C/r$. In each boundary layer the two endpoint sleeper sums against $f$ differ by $O(r^{\alpha+e})$ with stretched exponential exceptions by prefix and suffix concentration and bounded variation. Thus on the event in (1) the overall weight increase is at least $n^{\alpha-4e}/2$ after removing these exceptions. If $J\le r^2 n^{\alpha-4e}/4$, the martingale must reach $n^{\alpha-4e}/4$ within this many steps. The maximal Azuma bound is $C\exp(-c n^{\alpha-4e})$. Removing this and the upper-tail exception of §3 leaves at least half the lower bound (1) for the joint event including
$$
 r^2 n^{\alpha-4e}/4<J\le n^{2+\alpha+e}.
$$
It forces the required macroscopic extent. This proves the lower jump moment exponent by taking $d,e$ to zero. Choosing a diagonal sequence with the powers tending to their limits gives the joint-event statement, since $\Pr(Z\ge n^{\alpha-4e})\le n^{-\alpha+4e}$ by the first moment. These bounds permit more frequent avalanches of macroscopic extent and low loss, which is the remaining obstruction to the unweighted exponent.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013976/)

[R] [PC-91532, proof §§1–6, pinned version](https://github.com/QingyunQian/OpenProblemHunter/blob/f507b9f2ad133c3cec9924257327c90829f6864a/problems/statistical/PC-091532-arw-count-remixing-exponents/submission/solution.md). This companion argument is a submitted proof. The relevant estimates are stated below.

[O] [Stationary additions, walk paths, and odometer variances](https://github.com/nitromannitol/ARW-Critical/blob/2482319d78955db01b04b4c611f137c9c97777df/supplementary/stationary-state/odometer.tex), main theorem and total-exits specialization. [H] [Sublinear number variance for stationary activated random walk on the line](https://github.com/nitromannitol/ARW-Critical/blob/2482319d78955db01b04b4c611f137c9c97777df/results/03-hyperuniformity-in-one-dimension/hyperuniformity.tex), first theorem. These are preprint texts.

[Johnson, Junge and Meisel](https://arxiv.org/pdf/2609.31843) for the conjecture and stationarity under central drive. [Earlier PC-13976 proof on intervals](https://github.com/JD-AI-Research-Labs/physics-commons-pc13976/blob/8069871edbb2d4265f517570326bee705b618186/intervals.md).

## Previous submissions

[#7587](https://github.com/OpenRSI-Foundation/physics-commons/issues/7587) gives fits and the interval-variance criterion. [#8922](https://github.com/OpenRSI-Foundation/physics-commons/issues/8922) compares extent to changes of bits. [#10454](https://github.com/OpenRSI-Foundation/physics-commons/issues/10454) gives a strict power saving from exponent one. I use the concentration and remixing theorem of [my PC-91532 submission #15613](https://github.com/OpenRSI-Foundation/physics-commons/issues/15613) to sharpen the bound at all distances and obtain matching moment exponents on the macroscopic event.
