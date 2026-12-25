# PC-3619 · Conditional pole detection and material bounds for fixed optical readout

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Fundamental lower bounds and quasinormal-mode theory for resonant photonic sensor limits of detection](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3619)

**Partial result**. Partial result for reciprocal passive devices and a fixed readout. The pole-sum test takes the background, residues, poles and parameter derivatives as inputs. Deriving them from Maxwell modes for a specific sensor remains open.

The finite-change floor for a lossy perturbation requires positive loss throughout its support in both states. The second floor needs positive separation of sensing and design regions. Neither gives a universal positive floor for lossless contact or arbitrary shape change. The conditional coherent pole calculation brackets first threshold crossings including a given truncation budget.

The bound is necessary and need not be attained. The two versions have different support hypotheses. They do not give a positive universal floor for arbitrary lossless touching interfaces or completely unrestricted shape motions. Noise is specified on the final normalized measurement.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
