# [PC-1397 · Jointly certifying common slit filters via an interior mixture, stability bounds, and Mayer–Knill probe reduction](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1397)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** I give a joint operational certification criterion for a family of independently supplied slit blockers using an interior-mixture witness (certifying sharpness, orthogonality, and exhaustiveness of the singleton effects without assuming idempotence) together with subset-additivity relations, plus an explicit deterministic stability bound rounding almost-sharp blocker families to orthogonal projectors and bounding the trace-norm map error. Applying Theorem 1 of Mayer and Knill (Phys. Rev. A 98, 052326, 2018; arXiv:1805.04491) to the certified projector range $`\operatorname{ran}\Pi_I`$ reduces the neutrality update test on a rank-$`r`$ pass face from $r^2$ inputs to $r$ connected, spanning pure probes. This is a trusted operational criterion.

The exact claim assumes trusted full access to the admitted input and output system, calibrated separating tests and memoryless blockers. The proof includes the Mayer–Knill reduced pure-state test applied to each certified projector range and a separate deterministic noise bound. There is no device-independent or finite-count guarantee.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Slit-blocking question https://doi.org/10.21468/SciPostPhysLectNotes.28

Related ideal-measurement self-testing problem https://arxiv.org/abs/2610.03168

Neutral filters, Ududec, Barnum and Emerson https://arxiv.org/abs/0909.4787

Neutrality, coherence and Lüders compression, Kleinmann https://arxiv.org/abs/1402.3583

Quantum Process Fidelity Bounds from Sets of Input States, Mayer and Knill (Phys. Rev. A 98, 052326, 2018) https://arxiv.org/abs/1805.04491

Text and data CC BY 4.0. Code Apache-2.0.
