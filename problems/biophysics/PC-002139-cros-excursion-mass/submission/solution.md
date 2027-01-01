# PC-2139 · A stationary mass obstruction to directed-percolation scaling of CROS excursions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Applicability of directed-percolation scaling at the onset of collective spiking oscillations](https://openrsi.foundation/openrsi-physics/commons/p/PC-002139/)

**Full solution**

No for the joint single-seed (2+1)-dimensional directed-percolation finite-size laws in fixed spike and time units. At any fixed fraction below one of the median, the mean excursion size divided by mean duration is of order the entire lattice area. This excludes DP for both size definitions on every bounded-range CROS graph. In the usual randomly diluted model a separate small-event bound covers the median itself and even fractions approaching it from below.

The answer concerns simultaneous DP scaling of the specified population observable with fixed nonzero drive per excitatory site and fixed time bin. It does not infer separate non-DP exponents, exclude a fit on a restricted range, or classify the underlying synchronization transition. The endpoint proof specifies a local dilution assumption. Above-median multipliers, vanishing drive, or size units changing with lattice size are distinguished below.

## What is being tested

Use the CROS update of the 2019 paper, including the background drive as the lattice grows. Write $N=L^2$, $M_t$ for total spikes in bin $t$, $m$ for a stationary median, and $h=c\,m$. Activity means $M_t>h$. The reference definition has $c=1/2$. Treat each network at fixed size in a stationary regime, for instance in one ergodic component after equilibration. If the signal never leaves or never enters the active set, there is no stationary finite-excursion law of the proposed kind. Otherwise in an ergodic component the runs are finite almost surely. Take the large-lattice limit second. No uniform mixing rate is required.

Here are the implications of standard **single-seed** DP used in the test. With survival exponent $\delta$, growth exponent $\theta$ for the unconditional number active and dynamic exponent $z$, the predicted duration and size density powers are $1+\delta$ and $1+\delta/\gamma$ with $\gamma=1+\theta+\delta$. The conditioned height scale is $T^{\gamma-1}$ and the respective cutoffs are $L^z,L^{z\gamma}$. For example the spreading laws divide the mean activity by survival to give the surviving height scale. Integrating the conditional shape gives the size power $\gamma$, and transforming the duration tail on this scale gives the stated size law. See the spreading and avalanche references below. For two spatial dimensions the reference values are about $0.451,0.231,1.7665$ for $\delta,\theta,z$.

In particular the standard marginal laws with nonzero size-independent amplitudes and ordinary cutoff functions require
$$
 E_* T\asymp L^{z(1-\delta)},\qquad
 E_* S\asymp L^{z(\gamma-\delta)}. \tag{1}
$$
The star samples starts uniformly, one entry per excursion. These powers follow by integrating the tails up to the cutoffs, assuming the usual integrable first-moment cutoff and no separate larger population carrying the mean. Equivalently for the second power use the duration distribution with $E_*[S\mid T]\asymp T^\gamma$ and the corresponding cutoff. A shape collapse $T^{1-\gamma}E_*[A_{\lfloor uT\rfloor}\mid T]\to F(u)$ in integrated height, with finite nonzero area, imposes the same conditional law. Here $A$ is the height used for the area, aligned at the start. Independent normalization of every curve to unit area loses this test.

Only the strict inequalities
$$
 z(\gamma-1)<2,\qquad z(1-\delta)<1
$$
are needed, the second only for the endpoint. The first also follows from DP hyperscaling $2\delta+\theta=2/z$. The numbers are reference predictions for the comparison, not estimates fitted to CROS.

## Why the spike mean is extensive

It would be incorrect to bound every instantaneous spiking probability below by the background parameter. Inhibition and negative reset prevent that. Instead, let $D$ bound the number of targets of a neuron. The fixed $7\times7$ neighborhood bounds both degrees by 48. A fraction bounded away from zero, $\rho$, is excitatory. The following two properties of Eqs. (1)–(3) of the CROS paper suffice.

* The synaptic current has a geometric leak and a bounded input per bin. The firing variable has a geometric leak, a bounded current term, a fixed drive and a bounded reset. Thus both are bounded in stationarity uniformly in $L$. For example a recursion with contraction $a<1$ and bounded additive input $B$ is bounded by $B/(1-a)$ after forgetting the initial term, enlarged by the reset bound when applicable.
* If an excitatory neuron and all its presynaptic neighbors have been silent for $H$ previous bins, its next firing probability is at least some $p>0$ independent of $L$. Indeed in such an interval the current decays geometrically, no reset occurs, and the firing variable approaches the strictly positive undriven-by-neighbors fixed point due to the background $P_0=10^{-6}$. For both leak factors bounded by $b<1$, the deviation is bounded by $C(1+H)b^{H-1}$ by summing the geometric convolution. Choose a fixed $H$ large enough, allowing an extra bin for update order.

Every spike in those $H$ bins can spoil at most $D+1$ such tests. Taking conditional expectations and using stationarity gives
$$
 \mu=E M_t\ \ge\ p\{\rho N-(D+1)H\mu\},\qquad
 \mu\ge aN,\quad a=\frac{p\rho}{1+p(D+1)H}>0. \tag{2}
$$
This is a uniform asymptotic statement. With weak drive its finite-size crossover bound can be extremely poor. It holds along any sequence of excitatory connectivities in the prescribed range, including an onset shifting with $L$.

## Fixed fractions strictly below the median

For $0\le c<1$ write $A_t=(M_t-h)_+$ or $A_t=M_t1_{\{M_t>h\}}$. Both obey
$$
 E A_t\ \ge\ \max\{\mu-cm,(1-c)m/2\}\ \ge\ \frac{1-c}{1+c}\mu. \tag{3}
$$
The first inequality uses $P(M_t\ge m)\ge1/2$. The two affine bounds intersect at $m=2\mu/(1+c)$. No concentration of the population mean around the median was assumed.

Let $\lambda=P(M_{t-1}\le h<M_t)$ and $q=P(M_t>h)$. Each active bin belongs to exactly one start. Summing over that start's possible past offsets by stationarity and nonnegativity gives $\lambda E_* S=E A_t$ and $\lambda E_* T=q$. This is valid for correlated successive excursions. Thus
$$
 a\frac{1-c}{1+c}L^2\ \le\
 \frac{E_* S}{E_*T}=\frac{E A_t}{q}\ \le L^2. \tag{4}
$$
In contrast (1) requires order $L^{z(\gamma-1)}$, about $L^{1.20}$. Even allowing $c=c_L<1$ would require $1-c_L=O(L^{z(\gamma-1)-2})$.

There is a stronger conflict with conditional sizes and profiles. If durations have the standard DP finite-size law, a compact window $bL^z\le T\le BL^z$ can carry all but an arbitrarily small fraction $\epsilon$ of duration weight (choose $b$ small, $B$ large). Outside, $S\le NT$ costs at most $\epsilon N E_*T$. Inside, any DP bound $E_*[S\mid T]\le C_{b,B}T^\gamma$ costs at most $C_{b,B}(BL^z)^{\gamma-1}E_*T=o(N E_*T)$. Choose $\epsilon<a(1-c)/(1+c)$. This contradicts (4). Even a failure confined to a vanishing fraction of duration weight cannot restore (4). Thus matching a pair of slopes or an area-normalized shape on an intermediate interval does not yield the joint scaling in the question.

## Median threshold and the diluted graph

At $c=1$ the lower bound in (3) degenerates. Here is a separate test using the microscopic fluctuations. It applies whenever a positive density of excitatory cells has no incoming edges and spike draws are independent conditional on the past. The graph condition holds with probability tending to one for the usual random local target sampling with nondegenerate dilution. More precisely, require that in an all-excitatory neighborhood each possible sender has probability uniformly bounded below to omit the central cell, with independent outgoing choices at different senders. This includes independent nonforced local bonds or sampling a fixed sub-full local quota without replacement with positive distance weights. For a positive fraction of disjoint buffered neighborhoods, the event of an all-excitatory neighborhood and all local senders omitting its center has probability bounded below by a constant. Under independent labels use concentration of the disjoint trials. Uniform labels with prescribed totals follow by conditioning independent labels of the specified density on their total, an event of order $N^{-1/2}$ against an exponentially small failure probability. This sufficient pattern can be very rare. It is not needed in (2)–(4).

For such a cell the stationary synaptic current is zero. Its firing probability is bounded above by $p_{\max}<1$ (the background fixed point is far below saturation, and reset is negative). A block of $H$ independent uniform draws above $p_{\max}$ guarantees recovery to probability at least $p$ in the next bin. The blocks for different source cells are independent. Except on an event of probability exponentially small in $N$, at least $b_0 N$ cells thus have conditional probability in $[p,p_{\max}]$, for some $b_0>0$. Their outgoing connections need not be absent.

Consequently $P(M_t<b_1N)$ is exponentially small for some $b_1>0$ by the conditional Bernoulli lower tail, and
$$
 \sup_j P(M_t=j)\le C/L. \tag{5}
$$
Indeed, conditional on the past the characteristic function is bounded in modulus by $\exp[-2b_0Np(1-p_{\max})\sin^2(v/2)]$ outside the exceptional event, by multiplying Bernoulli factors. Fourier inversion on $[-\pi,\pi]$ gives (5). In particular $m\ge b_1N$ eventually. For any fixed $c>0$ the raw area conditional on **every** attainable duration is between $cb_1NT$ and $NT$. This also forbids a superlinear power of $T$ over a growing range even with a common size-dependent prefactor for raw areas.

For either area convention and every $0\le c\le1$, (5) gives $q\ge1/2-C/L$. A start with $0<S\le s$ must have $h<M_t\le h+s$ at its first bin. Thus the DP duration prediction in (1) implies
$$
 P_*(S\le s)\le\frac{C(s+1)}{L\lambda}
 \le C'(s+1)L^{z(1-\delta)-1}\ \longrightarrow\ 0 \tag{6}
$$
for fixed $s$. Standard DP area scaling has nonvanishing probability in some fixed sufficiently large size interval, a contradiction. Even a moving dyadic interval $[s,2s]$ with $1\ll s\ll L^{[1-z(1-\delta)]/(1+\delta/\gamma)}$ cannot have the DP weight of order $s^{-\delta/\gamma}$. Alternatively a fixed-duration sector of nonvanishing probability with bounded conditional mean size contradicts (6) by Markov's inequality. This second exclusion has a particularly small exponent gap, about $0.03$.

## Limits of the decision

The joint DP answer is negative for fixed submedian fractions without graph typicality, and also up to and including the median under the specified ordinary dilution. Above-median multiples are a different rare-event test. For subtracted areas (6) then has the extra factor $1/q$, so DP would at least require $q=O(L^{z(1-\delta)-1})$ on those graphs. No claim about arbitrarily rare high-threshold excesses follows. A separate limit with drive going to zero, a seed inserted into a silent lattice, a changing unit of spike count or a window discarding most active time would change the test. No conclusion here requires the oscillation onset itself to be noncritical.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002139/)

- [CROS update, avalanche definitions and threshold comparisons, Eqs. (1)–(4) and Fig. S2](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1006924)
- [Theoretical foundations of studying criticality in the brain](https://arxiv.org/abs/2306.05635)
- [Avalanche and spreading exponents in systems with absorbing states](https://arxiv.org/abs/cond-mat/9811287)
- [High-precision Monte Carlo study of directed percolation, two spatial dimensions](https://arxiv.org/pdf/1201.3006#page=8)

## Prior work on this problem

The CROS study varied the threshold and compared finite-size exponents and shapes. The review leaves the large-lattice question open. I use a stationary area identity and a separate estimate of the rate of small excursions to test the joint scaling limit. The reference DP powers are standard. I found no earlier Commons submission for this problem.
