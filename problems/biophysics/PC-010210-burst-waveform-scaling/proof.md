# A fanout-order obstruction to waveform collapse at fixed degree histogram and duration law

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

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

## A criterion and controls

In this circuit family, on scaling ranges away from the last site, $b_i/i\to c$ suffices for collapse to $cu$. It is also necessary for pointwise collapse along every duration with a limit at $u=1/2$, since setting $T=2i$ samples every $b_i$. This makes the ordering condition testable without learning an arbitrary curve. The verifier propagates actual spike sets on the two finite graphs, then independently checks the formula and histograms. Its larger-$T$ rows use the exact conditional recursion.

The example chooses the power-law propagation probabilities and a specific initiation and recovery protocol. It is a counterexample within heterogeneous spiking circuits to automatic collapse under the power-law rescaling option. It does not decide collapse for each of the four empirical model implementations, or test registration by time warping. In particular it does not assign this fanout mechanism to published neural recordings.
