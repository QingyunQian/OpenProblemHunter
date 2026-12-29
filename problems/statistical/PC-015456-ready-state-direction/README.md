# PC-15456 · Equally reliable records in either direction but exponentially unequal availability

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015456/) · Full solution

In a reversible detector with two identical collisions, both directional inferences are exact when supplied their respective ready condition. A prepared low-entropy past gives one condition with probability one and the other with exponentially small probability, even conditional on any present detector microstate. A conditional information bound quantifies the correlations needed to defeat this separation, and equal-entropy counterpreparations show why the total entropy deficit alone is insufficient.

The claim is a statistical-mechanical model result. It separates the cost of obtaining independent evidence of readiness from the reliability of an inference given readiness.

See the [derivation](proof.md), [work record](log.md) and [verification output](checks.txt). Run `python3 -IB verify.py` in this directory to repeat the checks.

[Present records of the Past Hypothesis](https://link.springer.com/article/10.1007/s11229-024-04643-7), [memory systems and the second law](https://pmc.ncbi.nlm.nih.gov/articles/PMC10888154/) and [Mlodinow and Brun](https://arxiv.org/abs/1310.1095) for the motivation and distinct explanatory conditions.

Text and data CC BY 4.0. Code Apache-2.0.
