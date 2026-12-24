# PC-6808 · Exact fixed-pose Helstrom benchmark for low-dose classification of unregistered phase gratings

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Efficient quantum state discrimination of TEM phase objects with unknown position and orientation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6808)

**Full solution**. An explicit finite weak-phase library, unknown translation and orientation drawn once per specimen, same uniform single-pass probe for the three readouts.

For $`m`$ electrons the image-plane error is one half and the separate Fourier-plane error is $`\cos^{2m}(\delta)/2`$. I give the exact joint quantum minimum and a finite-dimensional receiver for it. Diffraction is optimal for one electron but there is an exponent gain for the collective measurement.

A periodic pixel field, integer translations, right-angle rotations and ideal detection are assumed. Separate far-field counting needs no memory. The quantum benchmark permits coherent storage and joint measurement, with one specimen encounter per electron.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
