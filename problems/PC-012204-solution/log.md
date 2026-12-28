# PC-12204 · Research log

I checked the exponential-query obstacle in The Acrobatics of BQP and the PSPACE benchmark. The first document records the positive-probability invariant. The comparison estimate was then adapted to the transcript size and row-validity probability at this scale. The final document gives the transcript expansion and the compactness argument.

I then considered how to decide this oracle, first by approximating all of the distributions in the proof. Averaging over a single valid row led to a simpler approach. Only the probability over unbiased future bits has to be estimated. I checked the depth dependence in two bounded-independence bounds and used the sharper one to reduce the reader width.

[Research records](trace/activity.jsonl) · [Scope and omissions](trace/manifest.json)

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
