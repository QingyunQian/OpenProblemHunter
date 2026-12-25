# PC-6026 · A transducer-invariant determination of complex acoustic Hall viscosity from four transmission matrices

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Frequency dependence of the acoustic phonon Hall viscosity of α-RuCl₃](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6026)

**Partial result**. An exact inversion and a sensitivity test for the proposed broadband determination. They separate anisotropy and attenuation without requiring circular eigenmodes. The actual material exponent requires new data.

Two path lengths at each field sign determine the complex Hall coefficient up to orientation by a similarity invariant, even with unknown frequency-dependent transducer matrices. I give a deterministic precision requirement for a slope test and a causal interpolation obstruction to identifying the exponent from a few points.

The numerical example validates inversion on synthetic lossy anisotropic data. It is not a fit to the crystal. Identical transducer factors across lengths and across field signs are required at each frequency. Additional odd-in-field nonlocal terms would be included in the inferred effective viscosity.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
