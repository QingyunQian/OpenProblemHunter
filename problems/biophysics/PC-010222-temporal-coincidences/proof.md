# Shared rate noise can improve pulse-order reconstruction while worsening optimal input reconstruction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A temporal signal with no static count cue

Use two active slots of length $u$ separated by a silent gap of 240, with time measured in units of inverse baseline pooled rate. With equal prior let $X=\pm1$ and transmit $(X,-X)$ on the two slots, zero in the gap. These trajectories have identical time average. Each of two labelled afferents is a conditionally independent Poisson process with rate
$$
 \lambda_i=(1+.12s+.7Z_i)/2
$$
during a slot and zero otherwise. The signs in the two slots have joint law $W_{ab}=(1+cab)/4$ for $a,b=\pm1$. Each sign is held throughout its slot. This is a two-sample stationary sign chain with lag-one correlation $c$, corresponding for $0<c<1$ to correlation time $-(u+240)/\log c$ at the slot starts. Use either independent chains for the neurons or a shared chain, preserving the complete marginal input law. Stimulus tuning vectors are parallel to the shared fluctuation. Swapping slots reverses the stimulus and preserves the noise law. The two total per-cell counts with slot order removed carry zero information about $X$.

The LIF receiver starts at zero and sums unit inputs, with leak time 40, threshold $m-.78$ and reset to zero. For $u\le3$ and $m=1,2,4,5,7$, at most $(m-.78)e^{-6}<.02$ residual voltage enters the second slot. Even adding $m-1$ spikes cannot cross threshold. Conversely the $m$th spike sees voltage including itself of at least $1+(m-1)e^{-3/40}$, sufficient to fire. Hence the output consists of every $m$th pooled spike separately within each slot. There is no external reset. Its total count also carries zero information about order.

## Optimal trajectory error from spike trains

Normalize the squared trajectory error by the integrated signal energy $2u$. The posterior mean waveform has Bayes error
$$
 {\cal R}(P,Q)=\int\frac{2PQ}{P+Q}
$$
with zero integrand at $P+Q=0$, where $P,Q$ are observation densities under the two orders. Indeed the posterior mean of $X$ is $(P-Q)/(P+Q)$. All tables use the same prior and stimulus.

For the labelled input the slot counts suffice since the times conditioned on those counts are uniform. Under sharing the pooled counts suffice by independent fair splitting. Let $B_\pm$ be matrices with rows the Poisson count distributions at latent sign $a=\pm1$, with means $u(1\pm.12+.7a)$. Then $P=B_+^TW B_-$ and $Q=P^T$ in the shared case. With independent chains use half means and the Kronecker square of the resulting single-neuron joint law, ordering first by the two counts in the first slot. This evaluates the **optimal labelled input**, not just a forced sum.

For output, given integrated pooled intensity $v$, the sufficient per-slot observation is either no spike (probability $\Pr\{{\rm Pois}(v)<m\}$), or $j\ge1$ spikes with last one at fractional slot time $t$. Its density is
$$
 v\Pr\{{\rm Pois}(vt)=jm-1\}
 \Pr\{{\rm Pois}(v(1-t))<m\},\quad 0<t<1.
$$
This follows from the $jm$th arrival density and independent increments. Given the last time, previous emitted times are selected order statistics of $jm-1$ uniform points, independent of $v$. Thus this reduction loses no timing information. In the shared case replace each Poisson row above by this mixed observation law. For independence use the four possible sign pairs, their average as effective sign in $v$, and $W\otimes W$. In both cases reversal transposes the joint law. For $m=1$ use pooled counts directly.

## Results

Positive $\Delta={\cal R}_{\rm independent}-{\cal R}_{\rm shared}$ favours sharing. At $c=.05$ the values are

|duration|labelled input|output $m=2$|output $m=5$|output $m=7$|
|---:|---:|---:|---:|---:|
|.4|−.0002102|−.0010354|+.00001785|+.00000061|
|1|−.0006273|−.0044655|+.0002680|+.00010485|
|1.5|−.0005455|−.0070617|−.0001210|+.00058290|

Thus even when rate correlations degrade optimal encoding, they can improve **trajectory** representation after coincidence detection. The sign changes with stimulus duration at fixed integration parameters and with threshold at fixed duration. At $u=1,m=5$ the output explains only .001718 versus .001986 of the unit prior variance. The gain is real but small. Using just the ordered pair of output counts independently gives a gain of .0002620. The analogous count-only gain is negative at $u=1.5$.

The timescale condition matters for the premise. At $u=1,c=.95$ input error itself drops from .96648 to .96076 under sharing. Slowly changing common noise can be rejected by comparing the two slots. That case does not establish enhancement against a degraded encoder. The attached grid includes these controls. Slot duration changes the expected count as well as the time scale. For any fixed $u$ the counting reduction persists as long as the two threshold inequalities hold. In the opposite limit of vanishing membrane time and fixed $m\ge2$, a finite input realization almost surely has distinct spikes with a positive minimum spacing, so the output becomes silent and both risks tend to one by boundedness.

## Checks and scope

The calculation is a finite mixture over signs with independent 16- and 32-point Gauss-Legendre evaluations of the last-time integrals. Output groups stop at $jm\le38$, and the full input sums keep through 23 per private neuron or 37 pooled. The program checks that retained mass exceeds $1-5\cdot10^{-12}$, that risk changes by less than $5\cdot10^{-11}$ on quadrature refinement and that processing cannot improve either experiment over its own labelled input. These are numerical checks rather than interval certificates. The count-only calculation uses grouped Poisson probabilities without timing quadrature. The model concerns a two-pulse random trajectory with bounded rate noise, not arbitrary Gaussian signals or optimality among all synapses.
