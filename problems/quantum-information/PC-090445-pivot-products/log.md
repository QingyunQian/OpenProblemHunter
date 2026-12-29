# Work log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

On 2026-12-29 we compared [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/3533), [#4694](https://github.com/OpenRSI-Foundation/physics-commons/issues/4694), [#12289](https://github.com/OpenRSI-Foundation/physics-commons/issues/12289), [#12481](https://github.com/OpenRSI-Foundation/physics-commons/issues/12481) and the line reduction of [Zhu et al.](https://arxiv.org/abs/2612.26879v1). The earlier constructions give fast adders for certain sparse matrices with large inverses. The new question was whether switching quotients between factors can circumvent the earlier full-pivot obstruction.

The main proof first establishes small-set expansion directly on a line. Its argument uses parity projections on right cosets and bounded augmentation-ideal powers. A separate note studies the rectangular correction. The fixed-factor proof extends to a growing number of factors by bounding the number of random characters in terms of the logarithm of the recovery parameters. The input condition and forward row bound for this second theorem remain explicit.

OpenAI Codex (GPT-6, default session settings) and GPT-6.3 Astra (xhigh) assisted with proofs, diagnostics and writing. Python 3.12.3 was used on a remote CPU. The tests exercise finite identities only.
