# PC-6631 · Born rotational recoil for a two-sphere dielectric dumbbell and an anisotropic point control

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Systematic quantum theory of optical torques and light scattering for microscale rotors beyond the dipole approximation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6631)

**Partial result**. Partial weak-scattering example for a particular dumbbell. A finite-contrast multipole calculation and derivation of its effective anisotropic point tensor from the two-sphere boundary problem remain open.

For weak dielectric contrast and lobe separation half a wavelength, the first-order optical stiffness and second-order angular recoil follow from the two-ball form factor. The scalar Born point limit has zero rotational recoil. A separate tensor dipole control recovers nonzero rotational recoil when the anisotropic polarizability is supplied.

Lossless, dilute dielectric contrast, clamped center of mass, elastic Markov scattering and prescribed standing wave. The answer is asymptotic in contrast at fixed size. It omits higher-order conservative shifts and does not use first Born amplitudes near internal resonances.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
