# Conditional four-slot control and a refocusing bound for a gravitational switch

Conditional circuit result. Physical refocusing and common delay compensation in two geometries remain assumptions. No general obstruction follows from the distant clock alone.

## Revision and scope

### Admissible operations and an error budget

Fix on each lab a finite classical alphabet of programmed isometries on the occupied target and a common outcome register, with one specified vacuum extension. The four settings may be chosen independently for the fine experiment. The tied experiment uses the same program and the same outcome basis at either date of a lab. The environment can retain the outcome and its correlations with the target. Only additional timing and routing information must be removed. This does not quantify over unknown single-use channels. The interval obstruction below applies to constant symbol commands with worst-case timing uncertainty. The diagonal-setting obstruction uses the sealed interface only.

Let $V_b$ be the ideal branch isometry including both outcome registers. Suppose after a known phase correction each actual routed isometry is within operator norm $e_b$ of $V_b\otimes|E\rangle$, with a single unintended residual ray. For orthogonal branch flags the controlled isometry differs by at most $\max_b e_b$ by Pythagoras, also after tensoring a reference. Expanding the channel difference on the two sides gives diamond distance at most $2\max_b e_b$, capped at two. Isometric component errors add by telescoping. For a product environment depending only on the branch one may choose the first ray as reference and charge $\sqrt{2-2|\langle E_0|E_1\rangle|}$ to the second. A single overlap does not control input-dependent residuals. The echo below assumes a common exterior reversal and the same delays on both passes. We have no implementation proving those conditions or the error budget from metric data alone.

Qingyun Qian and Huai-Ming Yu

## What must be supplied besides the clock

Take two static weak fields related by reflection, interchanging the mass positions and the two anchored laboratories. Locate the reference station on the far symmetry plane. Label it by its own proper time t. Use a stationary synchronization in each branch, with the same launch convention at the far station. The observable quantities used below are elapsed readings on local clocks and emission times at that station. A change of stationary synchronization shifts both the coordinate time of an event and the one-way delay to that event by the same amount when the station convention is fixed.

Suppose that on branch 0 the clock rates at A and B relative to t are $a>b>0$ and on branch 1 they are $b,a$. This is ordinary static time dilation, with rates given by ratios of norms of the stationary Killing field. Allow distant preparation of a synchronized initial clock surface with bounded errors. Both lab triggers are at the same proper reading T. The two station-coordinate dates are $e=T/a$ and $l=T/b$. All gate, timing and transport widths below are bounded on these clocks. This uses a static holding period of adjustable duration.

For each lab i denote the stationary delays on the branch where it is early and late by $d_i^e,d_i^l$. Let $\delta$ bound the radius of the needed control window on the station clock, including synchronization error, propagation uncertainty and trigger duration. A common fixed processing lead can be subtracted from both dates. The required outgoing signal has addresses

$$s_i^e=e-d_i^e,\qquad s_i^l=l-d_i^l.$$

With independent directional links, arbitrary constant commands on the two windows at i are possible exactly when the windows are disjoint in this model. For closed windows this requires $|s_i^l-s_i^e|>2\delta$. Necessity follows by requesting two different symbols at a shared possible emission time. Sufficiency follows by sending both symbols, each over its full window. This test concerns worst-case timing uncertainty and a single input port per lab, not a limit on more complicated encodings.

Let D bound the directed transit time between labs in either branch including the required gate and storage margins. A sufficient common choice is

$$T(1/b-1/a)>\max\{D,\;2\delta+\max_i|d_i^l-d_i^e|\}.$$

Stationary optical paths have fixed delays, so even arbitrarily small nonzero rate contrast suffices if coherence lasts long enough. If the station must receive an early result before deciding the late setting, include the largest round trip and processing time in D. Preprogrammed independent settings require no such feedback. In the test example $a=.999,b=.998$, delays $(20,22),(23,19)$, $\delta=5$, $D=60$. At $T=100000$ the minimum separation is 98.300702 and the gate gap 100.300702. At $T=1000$ even the gate gap is only 1.003007.

## A reversible implementation

Treat control symbols as classical basis states of program registers, with a programmable finite menu of gates or dilations. Pulse trains carry both symbols to each station regardless of the mass branch. Only the symbol present at the local trigger is enabled. In a lossless delay-line realization a branch-dependent delay is a translation of time bins. A controlled gate diagonal in the program basis leaves **all** the symbols unchanged. Inactive bins propagate untouched. Restore the pulse trains by the inverse conditional translation. One implementation on a finite cyclic register of bins with delay d is a second pass through the same delay conjugated by time-bin reversal, since reversal maps a translation to its inverse. Buffer the entire train and perform the reversal and final routing on a later common slice. Use integer delays on the chosen bin grid, enough padding to avoid wrap of the active bins, and calibrated phase compensation. Rational timing data can be represented exactly this way, or a guard interval can contain a continuous trigger. This is an ideal coherent time reference, not detection of which pulse arrived. Free clock records likewise must be refocused, for example by equal holding times with interchanged rates after the gates, with triggers disarmed. Refocusing the controls need not reverse the target gates.

Route a target coherently to the early lab and then to the late lab. A reversible controlled swap with an empty rail at preparation, links from each early output to the opposite late input with sufficient slack D, and inverse routing after both slots suffice. The initial splitter may be controlled at the preparation site by the path qubit used to prepare the mass, with that copy uncomputed when the mass returns. No remote measurement of the branch is used. Transport phases and wave packets are matched or corrected. These are substantive apparatus assumptions. A path-dependent time delay on an outgoing uncollected photon would spoil them.

Group the events as preparation, two early ports, the crossing links, two late ports, and collection. Split further into local memories, program wires and delays if needed. Every physical wire increases the common station time, in either geometry. In particular, taking the union of the used causal links introduces no directed cycle. The isometry on the occupied sector for independently programmed unitaries is

$$|0\rangle\langle0|\otimes B_l A_e+
|1\rangle\langle1|\otimes A_l B_e.$$

Vacuum ports act trivially. One can vary a single slot with the other three fixed and test it by selecting the corresponding input rail. The fine order is therefore accessible, not merely a factorization of two products after the experiment. The operational network embeds in the common ordered set of timing layers (or a refinement including the signal paths). It satisfies the compatibility premise of the fixed-spacetime fine-graining result because every dependence uses a forward wire. Theorem 2 of Vilasini and Renner is consistent with and realized explicitly by this construction. The theorem by itself does not furnish the common embedding or the available interventions for two metrics.

## Coherence, channels and the converse

Give each lab one persistent Stinespring memory, used only on the occupied rail, and transport it to the common final time without a time tag. Use identical dilations on the two dates for each lab. For Kraus indices i,j the collected operators are exactly

$$K_{ij}=|0\rangle\langle0|\otimes B_j A_i+
|1\rangle\langle1|\otimes A_i B_j.$$

Summing $K_{ij}\rho K_{ij}^\dagger$ preserves the cross blocks and is trace preserving by the two channel normalizations. A change of Kraus basis mixes the pairs isometrically. This is the coherent switch, including on references. It requires repeated availability of a programmed operation or a persistent device. It does not synthesize a switch from a single time-local call to each of two unknown black boxes.

For unitary gates, pure branch-dependent residual apparatus states multiply the desired off-diagonal block by $\langle E_1|E_0\rangle$. Exact recovery up to a known control phase requires and suffices that the two residual rays coincide. This follows by testing a superposed input and equality in Cauchy–Schwarz. Orthogonal timing records give the incoherent mixture even though the timing inequality holds. For example tied X and Z give opposite product signs and flip a plus control to minus in the coherent implementation. The mixture has no such deterministic interference.

Finally keep the same exterior geometry but seal the labs after loading one program symbol per proper-time trigger before the run. The accessible pairs of settings at a lab are then only the diagonal $(U,U)$. A request for $(I,X)$ fails even at infinite time resolution. The coarse switch can still operate. Thus the premises about distant clocks alone admit both outcomes. The positive construction and the negative access test specify which additional physical capabilities distinguish them.

## Sources

- [PC-5369](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5369)
- [The distant observer question](https://arxiv.org/abs/2505.21797)
- [Vilasini and Renner, Theorem 2](https://arxiv.org/html/2408.13387v2)
- [Closed laboratories](https://arxiv.org/abs/2605.08351)
