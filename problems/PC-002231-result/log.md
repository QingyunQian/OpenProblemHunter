## Research record

The entanglement-prethermalization mechanism discussed in 1712.08790 motivates keeping reversed rapidities in a degenerate block. The construction uses a restricted preparation family to infer its infinitely many cross-arm Fourier weights from one additional population and reconstruct their coherence from exchange symmetry.

This is a preparation-dependent benchmark, not a universal few-charge Gibbs ansatz. The larger-N extension requires a fixed seed response calibrated once per particle number. Two-body formulas need no fitted stationary data.

The [activity file](trace/activity.jsonl) records selected work on this question, including the manuscript and the results of the checks. GPT-6 in Codex assisted in the research, writing and testing.

### Revision 1
Corrected the displayed formula for $I(x)$ in `proof.md` to $I(x)=\tfrac18[\sum_m w_m e^{-2i\pi m x}+(1-w_0)]$, clarified that momentum populations supply the harmonics while inversion coherences supply the constant offset $(1-w_0)/8$, explicitly stated that keeping $(1-w_0)/8$ exact via the measured $w_0=2v$ preserves the $2/(3M^3)$ uniform truncation bound (vs $4/(3M^3)$ if the ensemble itself is truncated), and added an exact Fock-space verification of $I(x)$ to `check.py`. Scoped the claim from `full solution` to `partial result` in `README.md` and `proof.md`, explicitly stating the $N=2$ scope and that deriving the stationary state from few conserved expectations for $N>2$ remains open.
