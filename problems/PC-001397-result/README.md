# [PC-1397 · Certifying common slit filters with an interior mixture and a connected set of pure probes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1397)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** An interior mixture certifies a common sharp path decomposition. For a pass face of quantum rank r one can test the update using just r connected, spanning pure preparations in place of tomography on r² inputs. I also give an explicit continuity estimate with calibrated errors. This is a trusted operational criterion.

The exact claim assumes trusted full access to the admitted input and output system, calibrated separating tests and memoryless blockers. The proof includes a reduced pure-state test and a separate deterministic noise bound. There is no device-independent or finite-count guarantee.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Slit-blocking question https://doi.org/10.21468/SciPostPhysLectNotes.28

Related ideal-measurement self-testing problem https://arxiv.org/abs/2610.03168

Neutral filters, Ududec, Barnum and Emerson https://arxiv.org/abs/0909.4787

Neutrality, coherence and Lüders compression, Kleinmann https://arxiv.org/abs/1402.3583

Text and data CC BY 4.0. Code Apache-2.0.
