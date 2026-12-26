# PC-3619 revision history

For a lossy scalar change the two-state inequality follows from [Zanotto, Morichetti and Melloni, Laser & Photonics Reviews 9, 666 (2015), Eq. (2)](https://arxiv.org/abs/1810.03451) and [Nadarloo and Ahangaran, The Tuning Budget of Light, Eq. (5) and Theorem 1](https://arxiv.org/abs/2612.01536). Frequency averaging and the approximate three-noise-unit times extinction floor are consequences of those bounds. The earlier [refractometry paper](https://arxiv.org/abs/0912.1688) also gives extinction scaling.

The contribution is the separated sensing-volume estimate. The pole test is conditional on known parameters. [Earlier record](https://github.com/QingyunQian/OpenProblemHunter/blob/78d4844c193dd828055799b797c8e567e15d24d2/problems/PC-003619-result/log.md) includes the superseded attribution.

## Revision following [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/7055#issuecomment-8070414978)

The separated-volume result is primary. The common lossy two-state estimate, its spectral average and its index consequence are attributed to prior work. Added the stronger coefficient and a separate power-budget refinement for the remote design.

The bound is necessary and need not be attained. The two versions have different support hypotheses. They do not give a positive universal floor for arbitrary lossless touching interfaces or completely unrestricted shape motions. Noise is specified on the final normalized measurement.

[Revision notes and checks](trace/revision-7055.jsonl). Earlier entries reflect the versions at the time of writing. See the current proof for the revised conclusions.
