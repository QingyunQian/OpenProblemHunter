# When a friend's branch forecast can be calibrated

## Scope of the answer

Use the relational restriction in the question, unitary evolution of the sealed lab relative to an outside observer, and ordinary Born probabilities within a specified experiment. These suffice for a negative answer about a unique old-memory rule. They do not select a self-relative state of the lab. They do permit an input-output description of a specified comparison, including a receipt record. This distinction matters even when W's successful projection leaves the state vector unchanged.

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

## What is seen

For W testing $|L_+\rangle=(|L_0\rangle+|L_1\rangle)/\sqrt2$ on that input, $H_+=|+\rangle\langle+|$. The optimum worst-case error is $1/2$. With ideal projection and faithful reporting, $p(+,r)=1/2$ for either final memory value and $p(-,r)=0$. The friend at receipt reads **plus** with certainty under the stated calibration, irrespective of her accessible bit. Even a stipulated coupling at this particular preparation would force plus for each nonnull old label. A branch prediction of one half is the statistics of a different intervention. A protected outside copy $|e_i\rangle$ inserts the overlap $\langle e_0|e_1\rangle$ in the interference term. Orthogonal copies make conditioning verifiable and give one half. A partially distinguishable copy multiplies the minimax error by the overlap modulus when W cannot act on it.

For a disturbing example use W's same two effects on the record subspace but prepare the final memory deterministically as 0 for plus and 1 for minus. Compare with preparing a fair memory independent of the result. On input $|0\rangle$ both give a fair signal, but conditioning on final memory zero gives respectively one and one half. Thus even complete knowledge of the W outcome POVM cannot determine receipt-conditioned predictions. The instrument does. If F is destroyed with no recipient, the corresponding event is absence of a report to F, not a forecast by a surviving friend.

In summary, the external state, branch-conditioned disrupted protocol and final-record predictions are individually well defined. A unique old-F subjective probability extending them all is not licensed. The obstruction above specifies exactly which preparation-uniform identifications are impossible and the magnitude of the discrepancy. The comparison convention and the option of refusing self-states should not be promoted to additional orthodox postulates without saying so.
