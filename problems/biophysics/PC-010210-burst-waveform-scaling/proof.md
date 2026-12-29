# PC-10210 · Waveform collapse in site-1 backbone bursts at any prescribed amplitude power

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10210) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12126#issuecomment-8175919030) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/6f79c26346203ecaa52f628a280753abb82751fb/problems/biophysics/PC-010210-burst-waveform-scaling)

## What a degree-based test misses

In a recurrent heterogeneous transmission model one can keep the entire degree and synaptic probability histograms, their cutoffs and the duration distribution fixed, yet turn a collapsing profile into two different macroscopic subsequential profiles. Here the structural feature is **the order in which the burst encounters fanout**, measured from its initiation site. This gives a negative test of sufficiency of several commonly reported summaries.

## A pair of finite circuits

Take a backbone of length $L=2^q$ with neurons numbered from 1. Attach $b_i$ private peripheral neurons to backbone site $i$. Each edge is present in both directions. A spike sends independent transmission attempts to neighbours in the next bin. A neuron that spiked in either of the two bins preceding receipt cannot fire in the receipt bin. Equivalently, the update from bin $t$ to $t+1$ excludes the active sets at **both** $t$ and $t-1$. Thus the returning spike two bins after a departure is blocked. This convention gives two unavailable bins after a spike. All connections transmit with probability one except forward backbone edges $i\to i+1$, with probability $i/(i+1)$. Initiate at 1 after quiescence and wait through a silent gap and recovery before the next trial. The network is recurrent anatomically. The refractory dynamics restrict single bursts to outward propagation.

Use two assignments.

1. Ordered, $b_i=i$.
2. Reversed within each dyadic block, $b_i=3a-1-i$ for $a\le i<2a$, $a$ a power of two, $i<L$. Keep $b_L=L$.

Both endpoints are unchanged. Each interior vertex has two backbone neighbours and the assignments merely permute its attached fanout across the interior. Total vertex count, all in- and out-degree histograms, the multiset of directed transmission probabilities, and the maximum degree coincide. Correlations of fanout with distance and local transmission probability need not coincide. Keeping the terminal assignment fixed matters because it has just one backbone neighbour.

## Conditioning on duration

Write $J$ for the last backbone neuron reached. Induction gives one backbone spike in each bin $0,\ldots,J-1$ and $b_i$ peripheral spikes at time $i$ for $1\le i\le J$. The tree has no alternate route, and on every edge the immediate two-step echo is excluded. Thus
$$
 \Pr(J\ge j)=1/j,\qquad
 \Pr(J=j)=1/[j(j+1)]\quad (j<L),\qquad T=J+1 .
$$
The terminal mass is $1/L$. The size $S=J+\sum_{i\le J} b_i$ is between two positive constants times $J^2$ for either assignment. For example, each complete block is a permutation and a reversed partial block increases its prefix sum; also $b_i\le2i$. Hence the cumulative size tail is between constant multiples of $s^{-1/2}$ below the finite cutoff. There is log-periodic modulation for the second example. The model makes an approximate power-law envelope, not an exact regular-variation claim for the second size distribution.

For $1\le i\le T-2$ the conditional mean profile is exactly $1+b_i$. At zero it is one and at $T-1$ it is $b_{T-1}$. Size fixes the nondegenerate amplitude power $\gamma=2$. For the ordered circuit $A_T(\lfloor uT\rfloor)/T$ converges to $u$ on $0<u<1$. In the reversed circuit and for $3/4<u<1$ the limits along two duration families are
$$
 \lim_{m\to\infty}\frac{A_{2^m}(\lfloor u2^m\rfloor)}{2^m}=\tfrac32-u,\qquad
 \lim_{m\to\infty}\frac{A_{3\cdot2^{m-1}}(\lfloor u3\cdot2^{m-1}\rfloor)}{3\cdot2^{m-1}}=2-u .
$$
Take $L$ growing faster than both durations. The gap $1/2$ persists on an interval, giving failure even in integrated squared error. At $u=7/8$ the two normalized means are exactly $5/8,9/8$ once the indicated bin is interior. There is no sampling error in the conditional profiles. To observe both durations with probability at least $1-\delta$ it suffices to run $T_{\max}^2\log(2/\delta)$ independent initiations, rounded up, by the two point probabilities and a union bound.

One can make the size modulation arbitrarily small without restoring collapse. Reverse the first $\lfloor\epsilon a\rfloor$ entries of each block instead, leaving the rest fixed. A prefix differs by at most $(\epsilon a)^2/4$ in total since reversing $k$ entries raises the sum of the first $l$ by $l(k-l)$. For $0<\epsilon<1/4$, choose $u=(1+\epsilon/4)/(1+\epsilon/2)$ and compare durations $\lfloor(1+\epsilon/2)a\rfloor$ and $3a/2$. In the first the sampled entry lies inside the reversed prefix and in the second outside. The asymptotic difference is $(\epsilon/2)/(1+\epsilon/2)$, also persisting on a neighbourhood. Thus shrinking relative size oscillation to order $\epsilon^2$ still leaves order-$\epsilon$ waveform variation.

## Which powers can collapse?

Take the same backbone, two-bin exclusion, transmission law and initiation at site 1. Use prefixes of one infinite positive-integer fanout sequence, allowing an exceptional final site beyond the durations tested. For a **prescribed** $\gamma>1$ the following are equivalent.

1. $A_T(\lfloor uT\rfloor)/T^{\gamma-1}$ has a finite limit for every fixed $0<u<1$, along all integer durations with $L>T$.
2. That limit exists and is finite at $u=1/2$.
3. $b_i/i^{\gamma-1}\to c$ for some finite $c\ge0$.

Indeed (1) implies (2). At $T=2i$ the midpoint value is $(1+b_i)/(2i)^{\gamma-1}$ for $i\ge2$, giving (3) with $c=2^{\gamma-1}$ times its limit. Conversely, set $i=\lfloor uT\rfloor$. The normalized activity is

$$
T^{1-\gamma}+\frac{b_i}{i^{\gamma-1}}\left(\frac iT\right)^{\gamma-1}
\longrightarrow c u^{\gamma-1}.
$$

Convergence is uniform on compact interior intervals. Nondegenerate collapse requires $c>0$, determining a unique power and giving $S/T^\gamma\to c/\gamma$ by summation. At $\gamma=1$ the extra unit persists, so the corresponding finite-limit condition is eventual constancy of the integer sequence. For $\gamma<1$ the normalized backbone alone diverges. Thus $b_i=i^2$ is an example at $\gamma=3$ with shape $u^2$. The linear criterion applies only at $\gamma=2$.

An averaged error test is weaker. At $\gamma=2$, double $b_i=i$ only on powers of two. The midpoint fails to converge but the change to the integrated squared profile difference from the ordered circuit is bounded by $\sum_{2^k<T}4^k/T^3\le 4/(3T)$. This separates failure of pointwise convergence from the nonvanishing integrated discrepancy in the dyadic reversal.

These are structural tests in the specified family. Refractoriness precludes echoes within a burst. The trials do not address waveform registration by time warping or decide the behaviour of the four empirical model implementations.

## Scope of the conclusion

This addresses power-law scaling within this refractory circuit family. The criterion requires all durations and pointwise limits. The broader empirical comparison, alternative initiation protocols and time warping remain open.

[Sources and reproduction](README.md)
