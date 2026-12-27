# Sources and verification

* [Snowmass White Paper](https://arxiv.org/abs/2201.03096) and [PC-006456](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6456) motivate simultaneous locality and dynamics below the AdS radius.
* [Sanches and Weinberg](https://arxiv.org/abs/1703.07780) relate reconstructible regions to causal and conformal geometry. The use of separation of representative regions has that antecedent.
* [Entanglement renormalization, quantum error correction, and bulk causality](https://arxiv.org/abs/1701.00050) relates scale separation and operator propagation. [Continuous symmetries and approximate quantum error correction](https://arxiv.org/abs/1902.07714) studies covariance and erasure precision.

The present claim combines an optimized cap distance, finite-error commutator estimate and a logarithmic lower bound on the logical spectral width needed for a detectable later bulk signal. It assumes vacuum AdS cap access and makes no claim that a microscopic scheme satisfies the hypotheses.

## Verification

The standard-library script checks optimizing cap choices, candidate directions and bounded-bandwidth extrapolation examples. It uses floating point for consistency tests only. The theorem is analytic.

OpenAI Codex (GPT-6) assisted with research, derivation, writing and verification design.

Ran `python3 verify.py` on one CPU core. All 400 hemisphere pairs and 132 two-level extrapolation and remainder checks passed. The geometry test covers spatial dimensions 2, 3, 4 and 7.
