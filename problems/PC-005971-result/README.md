# PC-5971 · A bulk third-harmonic threshold across a single inversion with matched dispersions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Distinctive signatures of bulk band inversion in bulk-dominated high-harmonic generation from 3D topological insulators](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5971)

**Full solution**. Positive branch for a specified class of four-band trigonal insulators, in an optically thin uniform-field protocol. The observable is the third Fourier amplitude of the current along the trigonal axis.

In units of the hopping energy times charge times layer spacing over reduced Planck's constant per cell, the bulk amplitude exceeds $`0.06a`$ on the inverted side and is below $`0.01a`$ on the trivial side. Here $`a`$ is a specified in-plane momentum fraction. The entire two dispersions, gap, masses and axial edge oscillator strength match. A thickness error bound includes metallic boundary levels.

This is a sufficient model class, not a universal signature or a fit to a particular compound. The drive is fast on the scale of the active bands. Other bands, propagation, absorption and relaxation are excluded. The restrictions on the orbital texture away from the edge matter.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
