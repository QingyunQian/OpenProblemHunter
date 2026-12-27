# PC-91027 · Strict all-size exclusion of antipodal arrays in the singlet problem

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91027) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

Every union of 2k arbitrary antipodal pairs has strictly more singlet weight than the repeated tetrahedron for every k >= 3, including nonisotropic arrays with all directions distinct.

Axis Jensen averaging gives a single competitor-independent beta integral. A rational series certificate handles 3 through 99, followed by an explicit all-size ratio comparison.

## Reproduction

Run `python3 verify.py` with SymPy. [Rational comparison output](trace/check.txt) lists shifted polynomial coefficients and selected truncation degrees.

Partial. Zero total spin expectation does not require antipodal pairing. The Haar integrand can have phase in the general case.

## Sources

[Zhang and Cui, proposal #9169](https://github.com/OpenRSI-Foundation/physics-commons/issues/9169), [their proof](https://github.com/DelicateNorman/least-singlet/blob/926fba0448e1b3592bbf7d2635a16ee671d704ca/proof.md), [Livine and Speziale](https://arxiv.org/abs/0705.0674).
