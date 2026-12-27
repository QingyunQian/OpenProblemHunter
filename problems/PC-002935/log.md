# Work log for PC-2935

I compared the physical clock dynamics with Wang's classical insertion sampler. Slowing large moves only in the insertion direction would spoil the Gibbs weights. Slowing both directions requires a different metric and a comparison up to the first large insertion.

A Python standard-library check verifies reversibility and the weighted one-disagreement drift on all 102 edges of a 56-configuration test gas. The physical jumps are justified analytically through the decoder lift identity and the energy eigenoperator condition. The tail estimate uses a first insertion from the vacuum, since the worst-case diameter of the untruncated metric would be too large.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
