# PC-11295 · Research log

I compared Li's discrete reduction and the question on convergence at the end of his paper with Nguyen's distinction between a fixed sampled auxiliary function and the optimizing discrete functions. The reverse comparison must work even if the discrete optimizer does not come from a Euclidean function.

The research record finite.md describes the sine-correlation window, interpolation and a slack correction. I checked the middle-layer sign at even side length and the order of normalization and smoothing, then implemented a small exact rational simplex with primal and dual verification. The example output was generated on a CPU.

I subsequently sought a dimension-uniform running time. Modulating a trial controls its entire Fourier transform by twice the optimal integral. I checked the spatial loss on a single projection, then used separate radial measures and added a central atom between two compact convolutions. I checked the bit costs of separating moment vectors and converting weak optimization error to value error, and tested the cut routine with known sign patterns and principal minors. I used SymPy 1.14.0 with successively refined root intervals after the initial interface test. The first proof and its grid examples remain separate.

[Research records](trace/activity.jsonl) · [Scope and omissions](trace/manifest.json)

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
