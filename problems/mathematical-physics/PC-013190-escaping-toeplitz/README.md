# PC-13190 · Escaping Toeplitz states defeat setwise semitoric recovery

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013190/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The answer under the stated hypotheses is **no**. On the prequantized sphere times the Bargmann plane, opposite principal energies yield inequivalent systems. A polynomial Toeplitz symbol gives discrete joint spectra within $O(\hbar^3)$ in the comparison of PC-13190. The construction uses the noncompact Berezin–Toeplitz option. It makes no negative claim for a class requiring uniform ellipticity at infinity in every quantization.

Run `python3 -B verify.py` with SymPy to check the exact symbol, escaping branch and sample meshes.

## Sources and scope

- [Vũ Ngọc, Quantum footprints of Liouville integrable systems](https://arxiv.org/abs/2009.09207) discusses regular asymptotic lattices.
- [Le Floch and Vũ Ngọc, The inverse spectral problem for quantum semitoric systems](https://arxiv.org/pdf/2104.06704), Definitions 3.2 and 3.6, case M3, Appendix A.2 and Proposition 7.8. We use the noncompact product Toeplitz calculus described there. The proposition uses boundedness or ellipticity for joint functional calculus. The problem requires ellipticity at infinity only for pseudodifferential operators.

Text and data CC BY 4.0. Code Apache-2.0.
