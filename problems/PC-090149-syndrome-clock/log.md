# Research record · 2026-12-16 UTC

* 15:19–15:20. Read the proposal, its intake thread and the [pinned repository](https://github.com/Csusheu/qec-correlation-clock/tree/d9390c1779d46d0a8e1ccd7c587fd4c2d74d83e2). A targeted search found no separate submission with this title. Ran the original `python3 -IS demo.py` during the first round of source checks. It reported `joint TV 0.004608`.
* 15:20–15:28. Derived the score on the observed 16-element alphabet. Examined the power in the carrier and sidebands via the [Bessel generating function](https://dlmf.nist.gov/10.12). Using only the first sideband loses information. Using the full collection without handling collisions fails to justify uniformity. Calculated the exact scale 345888/6900025 and the candidate threshold.
* 15:28–15:40. Developed a likelihood-ratio comparison against a carrier-only reference. For achievability, retained potentially resonant frequencies explicitly and bounded the number of possible spectral matches after the first screen. Wrote [verify.py](verify.py) to recompute all 64 hidden patterns and bound constants by rational inequalities.
* 15:44. Completed [proof.md](proof.md) with separate deterministic candidate families for the concentration bounds. This avoids any assumption of independence after data-driven selection.
* 15:51. Replayed the original proposal demo and the new checks from separate copies. The optimized run matched the [saved output](verification_output.txt).

OpenAI Codex (GPT-6) assisted with the reasoning, computation, checks and writing. This is a selected redacted activity record. The problem, detector and normalization are due to the proposer. No permanent problem number has been assumed.

## Extension · 2026-12-17 UTC

- 02:45–02:49. Confirmed the permanent ID PC-90149 and expert-review status. Checked the final problem, repository and accepted records. Compared the old draft with the continuous-frequency formulation.
- 02:49–02:54. Extended both bounds to the critical window. Used a growing harmonic cutoff, a packing after removal of close signed lines, and a vanishing additive offset on the Gaussian noise threshold. The second-order result uses a normal limit only at a deterministic nearest template and for the likelihood ratios in the packing.
- 02:54–02:55. Repeated the one-round computation and added exact score, scan-margin and alias tests. The ordinary and optimized standard-library runs agreed.

See [selected commands and outputs](trace/README.md). Paths and connection details are omitted. No native session export is attached.

## Subcritical success · 2026-12-17 UTC

- 02:58. The archive of the threshold and local-window calculation passed checks on two CPU hosts. A repeat search found [#2026](https://github.com/OpenRSI-Foundation/physics-commons/issues/2026), posted at 02:57 UTC. Read the [public text](https://github.com/DelicateNorman/pc-90149/blob/423fb1467f663941be5a348ae4a35c33e824eb35/proof.md). The threshold and local-window limits agreed. Retained the first-sideband proof as a companion and did not submit it separately.
- 02:59–03:02. Derived the additional logarithmic success exponent for all fixed subcritical amplitudes. The packing has two levels and the likelihood moments respect that order. For achievability the nearest pair's possible alias determines the auxiliary law only. The same estimator is used in both cases.
- 03:02–03:03. Checked the two moment regimes and the protected-case cost inequalities with rational arithmetic. Updated the [verification output](verification_output.txt).
