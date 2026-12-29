# PC-10222 · A threshold-induced risk reversal for two pulse orders, with pooling controlled

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10222) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12120#issuecomment-8175914373) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/2d95b284754dce1f3cf24f8edaa8e258c6fd1632/problems/biophysics/PC-010222-temporal-coincidences)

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

|duration|labelled input|pooled $m=1$|output $m=2$|output $m=5$|output $m=7$|
|---:|---:|---:|---:|---:|---:|
|.4|−.0002102|+.00008283|−.0010354|+.00001785|+.00000061|
|1|−.0006273|+.00124428|−.0044655|+.0002680|+.00010485|
|1.5|−.0005455|+.00371172|−.0070617|−.0001210|+.00058290|

In this original .7-noise example **pooling alone** already reverses the sign. Across the tested grid the absolute risk reduction for $m=1$ exceeds that of every higher tested order. Coincidence detection preserves some gains and can erase others. At duration 1, increasing $c$ from zero to .95 barely changes the gains at orders 5 and 7. The sign changes with stimulus duration at fixed integration parameters and with threshold at fixed duration. At $u=1,m=5$ the output explains only .001718 versus .001986 of the unit prior variance. The gain is real but small. Using just the ordered pair of output counts independently gives a gain of .0002620. The analogous count-only gain is negative at $u=1.5$.

The timescale condition matters for the premise. At $u=1,c=.95$ input error itself drops from .96648 to .96076 under sharing. Slowly changing common noise can be rejected by comparing the two slots. That case does not establish enhancement against a degraded encoder. The attached grid includes these controls. Slot duration changes the expected count as well as the time scale. For any fixed $u$ the counting reduction persists as long as the two threshold inequalities hold. In the opposite limit of vanishing membrane time and fixed $m\ge2$, a finite input realization almost surely has distinct spikes with a positive minimum spacing, so the output becomes silent and both risks tend to one by boundedness.

## Checks and scope

The calculation is a finite mixture over signs with independent 16- and 32-point Gauss-Legendre evaluations of the last-time integrals. Output groups stop at $jm\le38$, and the full input sums keep through 23 per private neuron or 37 pooled. The program checks that retained mass exceeds $1-5\cdot10^{-12}$, that risk changes by less than $5\cdot10^{-11}$ on quadrature refinement and that processing cannot improve either experiment over its own labelled input. These are numerical checks rather than interval certificates. The count-only calculation uses grouped Poisson probabilities without timing quadrature. The model concerns a two-pulse random trajectory with bounded rate noise, not arbitrary Gaussian signals or optimality among all synapses.

## An actual threshold-induced reversal

Reduce the noise coefficient from .7 to .30 in both conditions, keeping all other rules. The same numerical integrals at $u=.75,c=.05$ give risk reductions of $-0.00049747$ at the labelled encoder, $-0.00044682$ at the pooled receiver, $-0.00074022$ at order 2 and $+0.00001702$ at order 5. Thus the order-5 effect cannot be ascribed to pooling alone. It is small in absolute units. No processed output beats its own labelled encoder.

Here is an analytic check of both signs for sufficiently small $u$. Write $a=1+d,b=1-d,d=.12$. For pooled rates the centered additive noise has variance $v=.09$ when shared and $v=.045$ when independent, with lag covariance $cv$. At $m=1$ consider the explained fraction $1-\mathcal R$. For each distinct pair of counts related by reversal its contribution is $(P-Q)^2/(P+Q)$. Count pairs $(1,0),(2,0)$ and their reversals suffice to order $u^2$ since diagonal terms cancel. For the first pair the two probabilities are $ua-u^2[2a+(1+c)v]+O(u^3)$ and the same expression with $b$. For the second they are $u^2(a^2+v)/2+O(u^3)$ and its counterpart. This gives

$$
1-\mathcal R=(a-b)^2\left[\frac u2+u^2\left(-1+\frac{(1+c)v}{2}+\frac1{1+d^2+v}\right)\right]+O(u^3).
$$

At $c=.05$ the coefficient decreases strictly on moving from the independent to the shared variance. The pooled comparison is therefore negative. Since the shared labels are uninformative given pooled counts, and independent labels can only help, the labelled comparison must also be negative.

For $m=5$ let $M_\pm$ be fifth moments of the respective pooled instantaneous rates. The only nontrivial observations to leading order are one output in exactly one slot. Their fractional last-time density conditional on five arrivals is $5t^4$, independent of the rate. Thus

$$
1-\mathcal R=\frac{u^5}{5!}\frac{(M_+-M_-)^2}{M_++M_-}+O(u^6).
$$

The omitted mass costs $O(u^6)$ because the risk integrand is Lipschitz on the nonnegative quadrant and rates are bounded. For mean $h=a,b$ the shared moment is $[(h+.3)^5+(h-.3)^5]/2$ and the independent one is the average of this and $h^5$. Substitution gives a strictly positive change (exact rational arithmetic in the verifier). The leading term lacks $c$, explaining weak correlation-time dependence in this sparse-output regime. This sign test holds for two waveforms with one binary degree of freedom. It does not infer a finite-leak transfer curve outside the count-every-$m$th-spike regime.


## Scope of the conclusion

Only two waveforms and the regime in which the leaky cell counts every m-th spike are covered. The membrane time is fixed. Broader trajectory ensembles and leak-dependent timing remain open.

[Sources and reproduction](README.md)
