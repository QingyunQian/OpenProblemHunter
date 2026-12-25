# PC-4485 · Parity-resolved overlaps in a block-diagonal two-sheet quench model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Glassy dynamics in geometrically frustrated multi-layer Bose condensates inside concentric multimode cavities](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4485)

**Partial result**. Partial application of spherical dynamics to two sheets. Even and odd sectors share only the saturation norm. The model has no local intersheet frustration and does not establish whether the frustrated layered system is glassy.

The standard edge aging law $`(2\sqrt r/(1+r))^\eta`$ and eventual locking at fixed size are prior results. Here a signed sheet-swap overlap separates the two parity contributions and diagnoses cancellation. A fixed gap changes the selection time from a size power to a logarithm. Different one-sheet eigenbases do not create intersheet frustration in this block-diagonal model.

A deterministic post-quench amplitude theory with random initial fluctuations. It does not derive the actual mode spectrum, saturation tensor or noise of a given apparatus. The result shows why slow overlap decay by itself cannot establish a many-valley glass.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
