# PC-90412 research log

The [event file](events.jsonl) contains UTC modification times of the research artifacts, selected solver outputs and the first complete verifier output. This is an artifact-based development record. It omits private infrastructure, unrelated work, source document text and chat history. Times describe file writes. Several runs overlapped.

## Development on 19 December 2026 UTC

- Around 18:15 we checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3635), the [dimension-26 exclusion](https://aixiv.online/pdf/2612.03139) and [Xiang v2](https://aixiv.online/pdf/2612.07093). The low-degree feasibility results motivated keeping integer charge dimensions and the ranks of erasure complements.
- By 18:22 an exploratory cubic model for a dimension-13 parity sector had been tried. Unstable numerical outcomes and a failure to exclude that sector made it unsuitable for a proof. No claim here uses it.
- Around 18:28–18:30 the charge model was tested with and without the positive matrices involving the erasure complement. In the 1122444 case with ranks 33333334 the shorter test passed, while a version with punctures reported infeasibility. A cutting-plane attempt also produced significant negative eigenvalues. These observations guided the choice of matrix blocks.
- Around 18:31–18:33 the three signature searches generated candidate dual vectors. Factoring their positive matrices, rounding to integers and bounding the whole residual by its coefficient 1-norm gave 33 strict contradictions. Search output lines labeled solved refer only to relaxations.
- The direct rank proof was written up by 18:42. The key step was to divide each two-site block product by both local probabilities. This puts two complementary erasure equations on exactly the same remaining space with a shared operator. Singularity of both differences then determines the two spectra. In the impure case the common bias allows small-support involutions and order four to be treated by elementary dimensions.
- Around 18:43–18:45 additional tests on the three remaining profiles yielded no exclusion certificate. The 1122444 case reached the iteration limit. The other two passed those numerical tests. The artifact records include those trial outcomes and three cat-state controls. The released checker uses only the certified constraints.
- Before submission we repeated the full replay on the formatted release files. The [release output](../verified.txt) is separate from the earlier recorded run. Neither replay establishes existence for any remaining profile.

Codex assisted the mathematical investigation, implementation and writing. The analytic claims require expert review. The integer checker verifies the separating functionals given the stated model.
