# Work record

The goal was to separate the information in a reference determinant from that in the ansatz. Local Taylor surrogates suggested bounding the centered gradient directly. Taking absolute values only after the independent symmetric moment cancellations gives the factorial bound. To test its sharpness we used independent sums of angles within groups. At fixed weighted radius the variance then contains a factor of order $k^{-k}$, while the smallest nonzero derivative order increases with $k$.

The [checkpoint](trace/start.txt) at 09:33:08 UTC on 20 December 2026 precedes the implementation. [Remote checks](check_output.txt) at 09:36:17 UTC tested the order of the controlled gates, the energy formulas, mixed-moment evaluation, and the standard-deviation enclosure. The [development records](trace/development.jsonl) contain selected code, verification and proof-writing commands and captured output where available. Host identifiers are masked, unrelated activity is omitted, and separate per-command wall times are available only in the recorded outputs. This narrative is retrospective.

## Comparison with related work

* [Yang et al.](https://arxiv.org/abs/2609.22729) study chemically initialized molecular UCCSD landscapes numerically. Our models allow number-preserving rotations and controlled gates and use synthetic electronic integrals.
* [Mhiri et al.](https://arxiv.org/abs/2502.07889) study warm-start guarantees including Hartree–Fock patches. We ask for a two-sided variance test and the derivative order required in the worst case.
* [Lerch et al.](https://arxiv.org/abs/2411.19896) and [Meyer et al.](https://arxiv.org/abs/2507.06344) provide context for Taylor surrogates and gradient scaling. We treat local Taylor approximation as prior methodology. The new comparison uses a centered mixed-derivative criterion together with matching center-information obstructions and a width threshold in electronic examples.

OpenAI Codex assisted with the search, derivations, implementation, testing and writing. Computations used a remote Linux CPU.
