# Minimax prediction error from a pre-interference bit under operational calibration

The extra criteria concern one preparation family and an actual calibrated comparison. A later faithful signal constrains the report received under these criteria. A signal about an interference outcome does not read a destroyed earlier bit.

[Allard Guérin, Baumann, Del Santo and Brukner, Theorem IV.1](https://arxiv.org/pdf/2009.09499) already use joint measurability against a linear two-time friend law with quantum marginals. See also [Adlam and Rovelli, Definition 4.1](https://arxiv.org/pdf/2203.13342) and [Baumann et al., Definitions 1–3](https://arxiv.org/pdf/1911.09696). [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9584#issuecomment-8110970528).

## Scope of the answer

Assume external unitary evolution of a sealed lab and ordinary Born probabilities for specified comparison experiments. I make no claim that these assumptions settle every relational account of the friend’s predictions.

I give a criterion that also works for disturbing instruments. Its extra requirement is explicit: if an old outcome is to be treated as an ordinary event for conditioning **in the same ensemble** as later readable data, the joint law must work for all input preparations, respect classical mixing and have the correct two margins. No observer-independent joint history is assumed. Dropping that requirement leaves cross-context conditioning underdetermined.

## External calculation and a self-state-free device description

Write $V|i\rangle=|i,F_i\rangle=:|L_i\rangle$ on the qubit input. Include all other controlled degrees of freedom in the lab isometry. W uses instrument $\mathcal J_w$. Let the later friend read $r$ (including a blank or damaged memory) and a signal reporting $w$. Fold the signal channel and any delay into the instrument and final effects $R_{r|w}$. For a faithful signal the effects on the **pre-lab qubit** are
$$
 H_{wr}=V^\dagger\mathcal J_w^*(R_{r|w})V,\qquad H_w=\sum_r H_{wr}.
$$
They sum to identity over both indices. The calibrated final frequencies are $p(w,r)=\operatorname{tr}(\rho H_{wr})$. At receipt, given a readable $r$ before inspecting the report, the conditional law is $p(w,r)/\sum_v p(v,r)$ where defined. A read signal itself fixes the corresponding report. For a noisy communication device retain a separate report index and sum over unobserved $w$.

These effects can be tomographed using preparations of the input, so F can use a table for a device whose operation includes her own participation, conditional on knowledge of the preparation and protocol. This does not require assigning a state of F relative to herself. Attribution of the external joint law to F's future experience requires a comparison convention, for example that she uses the measured frequencies of intact final records in repeated runs of that same device. The bare relativity of values supplies no rule identifying her earlier value in each run with a later memory rewritten by W.

## Exact conditioning theorem and quantitative failure

Let $z$ mean either $w$ or the finer pair $(w,r)$ and $P_i=|i\rangle\langle i|$. A common preparation-affine probability law of the original sharp label and $z$ exists exactly when every $H_z$ is diagonal in this basis. Then for positive-probability labels the unique conditional probability is $\langle i|H_z|i\rangle$.

Indeed a positive affine probability on all qubit states is the expectation of a positive effect (expand in the Bloch coordinates). Joint effects $G_{iz}$ must obey $\sum_zG_{iz}=P_i$, hence $0\le G_{iz}\le P_i$, forcing $G_{iz}=c_{iz}P_i$. Their sum over $i$ proves necessity and uniqueness. Conversely these diagonal parts construct the law. The test must be applied to the desired data resolution. A coarse result can pass while the fine record fails. Preserving each branch's old label perfectly in a readable final register implies the fine test by the same support argument, but leaving **one superposition** unchanged does not.

There is an exact price for discarding the phase. Set $c_z=\langle0|H_z|1\rangle$. Among all stochastic forecasts $K(z|i)$ the smallest worst-case total variation error of $\sum_i\rho_{ii}K(z|i)$ relative to the actual $z$ law is
$$
 \max_{B\subseteq\{z\}}\left|\sum_{z\in B} c_z\right|.
$$
For the upper bound choose the diagonal forecast, use total variation as the maximum event discrepancy and $2|\rho_{01}|\le1$. For the lower bound take a maximizing event and two equal-weight pure states of opposite coherences with phase aligned to that event. The forecast is the same for both, while the event probabilities differ by twice the displayed value. This bound applies even to a forecast that is deliberately inaccurate on basis-state preparations.

For a single known preparation without mixing consistency, even an imposed common law with given margins only fixes the cell $(i,w)$ to the Fréchet interval $[\max(0,p_i+p_w-1),\min(p_i,p_w)]$, by filling the other three cells of the two-event table. This is a possible coupling, not evidence that the old event is physically verifiable.

## Preserved information and the proposed probability rules

[Adlam and Rovelli, Definition 4.1](https://arxiv.org/pdf/2203.13342) links perspectives when the information in the physical record survives and the second observer measures the variable recording it. It then constrains a readout of that record to agree. A measurement in the interference basis need not read the bit, and may erase it. For example a nonselective balanced interference measurement maps either basis input to the same mixture on the record subspace. Although it preserves the plus input, it fails as a channel preserving the bit. An untouched outside copy instead admits a direct comparison. The postulate about preserved information does not by itself prescribe a preparation-affine law in the destructive protocol considered here. I leave the derivation of a unique subjective rule from relational postulates open.

Here is the operational comparison with [Baumann et al., Definitions 1, 2a, 2b and 3](https://arxiv.org/pdf/1911.09696), on positive denominators.

* Definition 1 projects on the earlier value before propagation. It gives the diagonal forecast for the intervention with that projection. In the balanced plus example it gives one half in each branch and fails the untouched experiment's plus marginal.
* Definition 2a divides a final joint weight by an earlier marginal. Summing the proposed probabilities over the signal gives the ratio of final to initial memory probabilities, generally different from unity. Mapping every memory to zero from an initially fair bit makes that ratio two for zero. Agreement of marginals at a special input does not establish persistence.
* Definition 2b conditions both records at the final time. This agrees with the receipt formula for calibrated final readings. It concerns the final memory even when W has changed it.
* Definition 3 imposes a state-dependent consistency condition. The ordered two-time expression on the input has numerator of the form $\operatorname{tr}(\rho H_wP_i)$ up to order convention. For commuting compressed effects the expression is the compatible joint law here. For an unrestricted preparation family and noncommuting effects it can be complex, since their anti-Hermitian commutator has nonzero expectation in some state. This excludes a universal extension of the formula outside its consistency domain. It does not reject its restricted use in consistent histories or identify compressed commutation with the full state-dependent condition.

## What is seen

For W testing $|L_+\rangle=(|L_0\rangle+|L_1\rangle)/\sqrt2$ on that input, $H_+=|+\rangle\langle+|$. The optimum worst-case error is $1/2$. With ideal projection and faithful reporting, $p(+,r)=1/2$ for either final memory value and $p(-,r)=0$. The friend at receipt reads **plus** with certainty under the stated calibration, irrespective of her accessible bit. Even a stipulated coupling at this particular preparation would force plus for each nonnull old label. A branch prediction of one half is the statistics of a different intervention. A protected outside copy $|e_i\rangle$ inserts the overlap $\langle e_0|e_1\rangle$ in the interference term. Orthogonal copies make conditioning verifiable and give one half. A partially distinguishable copy multiplies the minimax error by the overlap modulus when W cannot act on it.

For a disturbing example use W's same two effects on the record subspace but prepare the final memory deterministically as 0 for plus and 1 for minus. Compare with preparing a fair memory independent of the result. On input $|0\rangle$ both give a fair signal, but conditioning on final memory zero gives respectively one and one half. Thus even complete knowledge of the W outcome POVM cannot determine receipt-conditioned predictions. The instrument does. If F is destroyed with no recipient, the corresponding event is absence of a report to F, not a forecast by a surviving friend.

In summary, the external state, branch-conditioned disrupted protocol and final-record predictions are individually well defined. These tests do not select a subjective old-memory probability from relational postulates. The obstruction above specifies exactly which preparation-uniform identifications are impossible and the magnitude of the discrepancy. The comparison convention and the option of refusing self-states should not be promoted to additional orthodox postulates without saying so.
