# PC-2134 · Matched retinal heat peaks, held-out dependence and the limit of latent-drive identification

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For a 12-cell population and 29,992 intervals, three independent within-history shuffles retained the same fitted heat-capacity grid peak at 0.94, while the original pairwise model scored 0.02425–0.02759 bits per interval better on common held-out observations. We derive an exact conditional variance, an estimation-error decomposition, a full equal-time equivalence construction, and a controlled intervention contrast that breaks that equivalence under explicit assumptions.

This answers the identifiability and finite-sample comparison for the specified population. The recording cannot certify a causal synaptic mechanism or a thermodynamic transition. No intervention is attributed to the experiment.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. The standard-library verifier exhausts a conditional permutation space. The linked directory also contains population.py and population.txt with the full empirical fit, digest, nulls and holdout scores. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-2134](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2134)
- [Despotović et al., Encoding surprise by retinal ganglion cells](https://pmc.ncbi.nlm.nih.gov/articles/PMC11057717/)
- [Fixed public experiment files](https://github.com/retinal-information-processing-lab/encoding_surprise/tree/6e3dac158be782f00ee1c81a7b657115e444e9d3/data/original_exp/spike_times)
- [Extrinsic vs Intrinsic Criticality in Systems with Many Components](https://arxiv.org/abs/2309.13898)
- [Criticality and dynamical scaling in living systems](https://arxiv.org/abs/1712.04499)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
