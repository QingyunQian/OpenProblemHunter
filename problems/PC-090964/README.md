# PC-90964 · Survival phase recovery for BV matter and uniqueness against a symmetric profile

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90964) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

Equal probability data determine the entire complex survival amplitude $U_{11}$ for every profile in the question. If **either** profile is symmetric about the midpoint, the two profiles agree a.e., with no symmetry assumption on the other one. With at most one nonreal zero of $U_{21}$ counted with multiplicity, uniqueness holds up to reversal.

These conclusions apply beyond finite layers. I bound the number of lower-half-plane zeros of the survival amplitude by one using a real two-parameter winding count. The value and first derivative at zero then fix the missing factor. For symmetric matter a separate count proves that every transition zero is real. A Volterra uniqueness argument finishes the inversion when the transition zeros are determined up to conjugation. The assignment of multiple nonreal transition zeros in the general asymmetric case is unresolved.

## Reproduction

Run `python3 verify.py` from this directory and compare with [the output](trace/check.txt). Only Python 3 and its standard library are needed.

This is an exact-data theorem. The rational checks test the constants in the proof. Layer experiments do not provide stability or a proof for infinite profiles.

## Sources

- [Zhang and Cui, proposal and finite-layer theorem](https://github.com/OpenRSI-Foundation/physics-commons/issues/8628) and [their proof](https://github.com/DelicateNorman/two-flavor-profiles/blob/7712f072ae1785c58886f95e32b0c264b1db5487/proof.tex).
- [Ohlsson and Winter, numerical symmetric reconstruction](https://arxiv.org/abs/hep-ph/0105293).
- [Akhmedov, Tórtola and Valle, flavor reversal and mass-eigenstate inputs](https://arxiv.org/abs/hep-ph/0502154).
