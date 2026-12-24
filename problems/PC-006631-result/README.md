# PC-6631 · Rotational recoil of a wavelength-scale dielectric dumbbell in a standing wave

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Systematic quantum theory of optical torques and light scattering for microscale rotors beyond the dipole approximation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6631)

**Full solution**. Quantum torque and decoherence in the weak-contrast, slow-rotation regime, retaining all spatial phase orders of a finite nonspherical body.

For two linked dielectric lobes half a wavelength apart, I obtain a nonzero optical angular stiffness at first order in susceptibility and give the leading rotational variance growth and a right-angle coherence decay rate at second order by convergent solid-angle quadratures.

Lossless, dilute dielectric contrast, clamped center of mass, elastic Markov scattering and prescribed standing wave. The answer is asymptotic in contrast at fixed size. It omits higher-order conservative shifts and does not use first Born amplitudes near internal resonances.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
