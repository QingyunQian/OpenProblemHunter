# PC-6813 · A dose-dependent connectivity bound for wrapped phase plateaux in overlapping electron scans

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Low-dose phase-wrapping plateaux in overlapping-probe electron ptychography](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6813)

**Full solution**. Four by four weak-phase object, two-lobe overlapping diffraction scan, calibrated visibility, intensity projection and a joint Poisson fit on the same data. Geometric overlap and bridging fluence are varied separately.

Both procedures approach $`\pi\sqrt5/4`$ radians in anchored all-pixel RMS at vanishing dose. A product of edge hit probabilities bounds the onset, while visibility changes the information even with unchanged connectivity. At 16 electrons per pixel and uniform edge fluence, reducing the adjacent probe amplitude overlap from 0.50 to about 0.218 raises the projected RMS from about 1.08 to 1.64 radians. Circular recovery falls with dose while RMS saturates.

The plateau height depends on the phase reference, missing-data convention and averaging. No universal dose threshold for arbitrary scanning geometries or reconstruction packages is asserted.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
