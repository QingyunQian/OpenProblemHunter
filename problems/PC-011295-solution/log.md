# PC-11295 · Research log

I compared Li's discrete reduction and the question on convergence at the end of his paper with Nguyen's distinction between a fixed sampled auxiliary function and the optimizing discrete functions. The reverse comparison must work even if the discrete optimizer does not come from a Euclidean function.

The research record finite.md describes the sine-correlation window, interpolation and a slack correction. I checked the middle-layer sign at even side length and the order of normalization and smoothing, then implemented a small exact rational simplex with primal and dual verification. The example output was generated on a CPU.

[Research records](trace/activity.jsonl) · [Scope and omissions](trace/manifest.json)

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
