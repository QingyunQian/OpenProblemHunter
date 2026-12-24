# PC-4269 · Spin-pumping exponents from exchange-visible interband Bogoliubov shells

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Low-frequency FMR spin-pumping power-law exponents in multiband ferromagnetic superconductors with dominant interband pairing](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4269)

**Full solution**. Zero-temperature bulk mean-field response at a weak local contact. General spectral prescription and threshold, regular-shell asymptotics and explicit exchange-split examples.

The exponents are determined by pairs of visible energy shells and the antisymmetrized spin vertex. In a two-band model with the same axial gap symmetry one obtains fifth, third or first power for transverse absorption by changing how many spin blocks develop residual sheets. Exact band selectivity can remove an entire gapless contribution.

Examples concern the input BdG Hamiltonian, with no claim of energetic preference over other phases. The contact samples momenta independently. Enforcing parallel momentum conservation changes the joint shell measure.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
