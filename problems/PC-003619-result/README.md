# PC-3619 · A separated-volume detection floor for a lossy optical design and a possibly lossless sensor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Fundamental lower bounds and quasinormal-mode theory for resonant photonic sensor limits of detection](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3619)

**Partial result**. A pattern-independent detection floor when the possibly lossless sensing volume is separated from a lossy design volume. The conditional pole calculation supports a fixed optical readout. Specific Maxwell mode data and unrestricted contact perturbations remain outside the result.

For disjoint regions with positive separation, a background solution and a transfer Green operator bound the two fields in the sensing volume uniformly over allowed patterns. This yields a threshold without dividing by loss in the sensing volume. The proof includes a refinement using untransmitted port power. For a lossy scalar change the two-state inequality follows from [Zanotto, Morichetti and Melloni, Laser & Photonics Reviews 9, 666 (2015), Eq. (2)](https://arxiv.org/abs/1810.03451) and [Nadarloo and Ahangaran, The Tuning Budget of Light, Eq. (5) and Theorem 1](https://arxiv.org/abs/2612.01536). Frequency averaging and the approximate three-noise-unit times extinction floor are consequences of those bounds. The earlier [refractometry paper](https://arxiv.org/abs/0912.1688) also gives extinction scaling. The stronger small-change floor in the weakly absorbing, co-located scalar case is about $`7.79\sigma k`$.

The bound is necessary and need not be attained. The two versions have different support hypotheses. They do not give a positive universal floor for arbitrary lossless touching interfaces or completely unrestricted shape motions. Noise is specified on the final normalized measurement.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
